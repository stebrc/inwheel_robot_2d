classdef ObstacleField2D < handle
    % ObstacleField2D Manages static and repetitively moving circular obstacles
    % in 2D (e.g., fixed obstacles and factory AGV/forklift-like agents).
    %
    % Each obstacle i is configured by a struct with fields:
    %   center           (2x1) initial center [x_c; y_c] [m]
    %   radius           (1x1) circle radius [m] (> 0)
    %   speed            (1x1) constant speed magnitude [m/s] (>= 0; 0 = static)
    %   direction        (2x1) fixed line-of-motion vector (normalized internally)
    %   travel_half_span (1x1) distance from the initial center before reversing
    %                          direction along the fixed line [m] (> 0)
    %   initial_sign     (1x1) +1 or -1 initial motion sign along direction
    %                          (optional, default +1)
    %
    % Motion law (strictly internal to this class):
    %   For obstacle i, let u_i = direction_i / ||direction_i||, let s_i [m] be
    %   the signed offset from the initial center along u_i, and let sigma_i in
    %   {+1, -1} be the current motion sign. The obstacle moves with piecewise-
    %   constant velocity:
    %
    %       c_i(t) = c_i,0 + s_i(t) u_i
    %       ds_i/dt = sigma_i * speed_i,   ||v_i|| = speed_i
    %
    %   Whenever s_i would cross +travel_half_span or -travel_half_span, the
    %   overshoot is reflected back into the interval and sigma_i flips sign.
    %   This produces exact constant-speed back-and-forth motion along the
    %   fixed line; static obstacles (speed = 0) remain at their initial center.
    %
    % The guidance/planner receives ONLY getSnapshot(), which exposes the
    % instantaneous centers (2xM) and radii (1xM) and deliberately omits
    % velocity, direction, and travel_half_span so the reactive guidance law is
    % completely agnostic to the obstacle motion model.
    %
    % References:
    %   Khatib, O. (1986). Real-Time Obstacle Avoidance for Manipulators and
    %       Mobile Robots. The International Journal of Robotics Research,
    %       5(1), 90-98.
    %   Borenstein, J., & Koren, Y. (1991). The Vector Field Histogram--Fast
    %       Obstacle Avoidance for Mobile Robots. IEEE Transactions on Robotics
    %       and Automation, 7(3), 278-288.

    properties (SetAccess = private)
        enabled (1,1) logical = true                                  % Active obstacle toggle
        robotRadius (1,1) double {mustBeFinite, mustBeNonnegative} = 0.35  % Robot radius [m]
        safetyMargin (1,1) double {mustBeFinite, mustBeNonnegative} = 0.45 % Safety margin [m]
        influenceDist (1,1) double {mustBeFinite, mustBePositive} = 2.5    % Influence distance [m]
        kRep (1,1) double {mustBeFinite, mustBeNonnegative} = 1.5     % Repulsive/detour gain [-]
        debug (1,1) logical = false                                   % Debug logging flag
    end

    properties (Access = private)
        initialCenters (2,:) double {mustBeFinite} = zeros(2, 0)       % Initial centers [m]
        currentCenters (2,:) double {mustBeFinite} = zeros(2, 0)       % Current centers [m]
        radii (1,:) double {mustBeFinite, mustBeNonnegative} = zeros(1, 0) % Radii [m]
        speeds (1,:) double {mustBeFinite, mustBeNonnegative} = zeros(1, 0) % Speed magnitudes [m/s]
        unitDirections (2,:) double {mustBeFinite} = zeros(2, 0)       % Unit line directions [-]
        travelHalfSpans (1,:) double {mustBeFinite, mustBeNonnegative} = zeros(1, 0) % Travel half-span [m]
        initialSigns (1,:) double {mustBeFinite} = zeros(1, 0)         % Initial motion signs [-]
        motionSigns (1,:) double {mustBeFinite} = zeros(1, 0)          % Current motion signs [-]
        signedOffsets (1,:) double {mustBeFinite} = zeros(1, 0)        % Signed offset s_i along line [m]
    end

    methods
        function obj = ObstacleField2D(config)
            % ObstacleField2D Constructor.
            % Required config fields: enabled, robot_radius, safety_margin,
            % influence_dist, k_rep, list. Optional: debug.
            arguments
                config (1,1) struct
            end

            requiredFields = {'enabled', 'robot_radius', 'safety_margin', ...
                'influence_dist', 'k_rep', 'list'};
            for i = 1:numel(requiredFields)
                if ~isfield(config, requiredFields{i})
                    error('RobotProject:Obstacles:MissingConfig', ...
                        'Config struct is missing required field: %s', requiredFields{i});
                end
            end

            if ~(isscalar(config.enabled) && ...
                    (islogical(config.enabled) || isnumeric(config.enabled)) && ...
                    ismember(double(config.enabled), [0.0, 1.0]))
                error('RobotProject:Obstacles:InvalidParameter', ...
                    'enabled must be a logical scalar (or 0/1).');
            end
            obj.enabled = logical(config.enabled);

            obj.robotRadius = ObstacleField2D.validateNonnegativeScalar( ...
                config.robot_radius, 'robot_radius');
            obj.safetyMargin = ObstacleField2D.validateNonnegativeScalar( ...
                config.safety_margin, 'safety_margin');
            obj.influenceDist = ObstacleField2D.validatePositiveScalar( ...
                config.influence_dist, 'influence_dist');
            obj.kRep = ObstacleField2D.validateNonnegativeScalar( ...
                config.k_rep, 'k_rep');

            if isfield(config, 'debug')
                obj.debug = logical(config.debug);
            end

            list = config.list;
            if ~isstruct(list)
                error('RobotProject:Obstacles:InvalidList', ...
                    'config.obstacles.list must be a struct array.');
            end

            if ~obj.enabled
                if obj.debug
                    fprintf('[ObstacleField2D] Disabled by configuration (no active obstacles).\n');
                end
                return;
            end

            M = numel(list);
            if M == 0
                if obj.debug
                    fprintf('[ObstacleField2D] Initialized with 0 active obstacles.\n');
                end
                return;
            end

            requiredObstacleFields = {'center', 'radius', 'speed', ...
                'direction', 'travel_half_span'};
            for i = 1:M
                for f = 1:numel(requiredObstacleFields)
                    if ~isfield(list(i), requiredObstacleFields{f})
                        error('RobotProject:Obstacles:InvalidList', ...
                            'Obstacle %d is missing required field: %s', ...
                            i, requiredObstacleFields{f});
                    end
                end
            end

            initialCenters = zeros(2, M);
            radii = zeros(1, M);
            speeds = zeros(1, M);
            unitDirections = zeros(2, M);
            travelHalfSpans = zeros(1, M);
            initialSigns = ones(1, M);

            for i = 1:M
                obs = list(i);

                center = obs.center;
                if ~(isnumeric(center) && isreal(center) && ...
                        isequal(size(center), [2, 1]) && all(isfinite(center)))
                    error('RobotProject:Obstacles:InvalidCenter', ...
                        'Obstacle %d center must be a finite real 2x1 column vector [m].', i);
                end
                initialCenters(:, i) = double(center);

                radius = obs.radius;
                if ~(isnumeric(radius) && isreal(radius) && isscalar(radius) && ...
                        isfinite(radius) && radius > 0)
                    error('RobotProject:Obstacles:InvalidRadius', ...
                        'Obstacle %d radius must be a finite positive real scalar [m].', i);
                end
                radii(i) = double(radius);

                speed = obs.speed;
                if ~(isnumeric(speed) && isreal(speed) && isscalar(speed) && ...
                        isfinite(speed) && speed >= 0)
                    error('RobotProject:Obstacles:InvalidSpeed', ...
                        'Obstacle %d speed must be a finite non-negative real scalar [m/s].', i);
                end
                speeds(i) = double(speed);

                direction = obs.direction;
                if ~(isnumeric(direction) && isreal(direction) && ...
                        isequal(size(direction), [2, 1]) && all(isfinite(direction)))
                    error('RobotProject:Obstacles:InvalidDirection', ...
                        'Obstacle %d direction must be a finite real 2x1 column vector.', i);
                end
                dirNorm = hypot(direction(1), direction(2));
                if dirNorm <= 1e-12
                    error('RobotProject:Obstacles:InvalidDirection', ...
                        'Obstacle %d direction vector must have strictly positive norm.', i);
                end
                unitDirections(:, i) = double(direction) / dirNorm;

                halfSpan = obs.travel_half_span;
                if ~(isnumeric(halfSpan) && isreal(halfSpan) && isscalar(halfSpan) && ...
                        isfinite(halfSpan) && halfSpan > 0)
                    error('RobotProject:Obstacles:InvalidTravelSpan', ...
                        'Obstacle %d travel_half_span must be a finite positive real scalar [m].', i);
                end
                travelHalfSpans(i) = double(halfSpan);

                if isfield(obs, 'initial_sign')
                    initSign = obs.initial_sign;
                    if ~(isnumeric(initSign) && isreal(initSign) && isscalar(initSign) && ...
                            isfinite(initSign) && (initSign == 1.0 || initSign == -1.0))
                        error('RobotProject:Obstacles:InvalidSign', ...
                            'Obstacle %d initial_sign must be +1 or -1.', i);
                    end
                    initialSigns(i) = double(initSign);
                end
            end

            obj.initialCenters = initialCenters;
            obj.currentCenters = initialCenters;
            obj.radii = radii;
            obj.speeds = speeds;
            obj.unitDirections = unitDirections;
            obj.travelHalfSpans = travelHalfSpans;
            obj.initialSigns = initialSigns;
            obj.motionSigns = initialSigns;
            obj.signedOffsets = zeros(1, M);

            if obj.debug
                fprintf(['[ObstacleField2D] Initialized: M=%d obstacles, ', ...
                    'robot_radius=%.2f m, safety_margin=%.2f m, influence=%.2f m, k_rep=%.2f\n'], ...
                    M, obj.robotRadius, obj.safetyMargin, obj.influenceDist, obj.kRep);
            end
        end

        function advance(obj, dt)
            % advance Advances every obstacle by dt [s] using the internal motion law.
            arguments
                obj
                dt (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
            end

            if isempty(obj.radii)
                return;
            end

            step = obj.speeds * dt;
            s = obj.signedOffsets + obj.motionSigns .* step;
            L = obj.travelHalfSpans;

            if any(step > 0)
                maxIter = max(1, ceil(max(step ./ (2.0 * L))) + 2);
                for iter = 1:maxIter
                    overPos = s > L;
                    overNeg = s < -L;
                    if ~any(overPos | overNeg)
                        break;
                    end
                    s(overPos) = 2.0 * L(overPos) - s(overPos);
                    obj.motionSigns(overPos) = -obj.motionSigns(overPos);
                    s(overNeg) = -2.0 * L(overNeg) - s(overNeg);
                    obj.motionSigns(overNeg) = -obj.motionSigns(overNeg);
                end
            end

            obj.signedOffsets = s;
            obj.currentCenters = obj.initialCenters + obj.unitDirections .* s;
        end

        function snap = getSnapshot(obj)
            % getSnapshot Returns ONLY instantaneous centers (2xM) and radii (1xM).
            % No velocity, direction, or travel_half_span fields are exposed.
            arguments
                obj
            end
            snap = struct( ...
                'centers', obj.currentCenters, ...
                'radii', obj.radii);
        end

        function [isCollision, minClearance] = checkCollision(obj, p, robot_radius)
            % checkCollision Returns logical collision flag and minimum clearance [m].
            % Clearance is min_i(||p - c_i|| - r_i - robot_radius) over obstacles.
            arguments
                obj
                p (2,1) double {mustBeReal, mustBeFinite}
                robot_radius (1,1) double {mustBeReal, mustBeFinite, mustBeNonnegative} = 0.0
            end

            if isempty(obj.radii)
                isCollision = false;
                minClearance = Inf;
                return;
            end

            distances = hypot(p(1) - obj.currentCenters(1, :), ...
                p(2) - obj.currentCenters(2, :));
            clearances = distances - obj.radii - robot_radius;
            minClearance = min(clearances);
            isCollision = logical(minClearance < 0.0);
        end

        function segments = getTravelSegments(obj)
            % getTravelSegments Returns full travel-line endpoints for plotting.
            % startPoints and endPoints are 2xM matrices [m]; isMoving is 1xM
            % logical distinguishing dynamic obstacles (speed > 0) from static.
            arguments
                obj
            end
            if isempty(obj.radii)
                segments = struct( ...
                    'startPoints', zeros(2, 0), ...
                    'endPoints', zeros(2, 0), ...
                    'isMoving', false(1, 0));
            else
                offsets = obj.unitDirections .* obj.travelHalfSpans;
                segments = struct( ...
                    'startPoints', obj.initialCenters - offsets, ...
                    'endPoints', obj.initialCenters + offsets, ...
                    'isMoving', obj.speeds > 0);
            end
        end

        function reset(obj)
            % reset Restores obstacles to their initial centers and motion signs.
            arguments
                obj
            end
            obj.signedOffsets = zeros(1, numel(obj.radii));
            obj.motionSigns = obj.initialSigns;
            obj.currentCenters = obj.initialCenters;
        end
    end

    methods (Static, Access = private)
        function val = validateNonnegativeScalar(raw, name)
            if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && ...
                    isfinite(raw) && raw >= 0)
                error('RobotProject:Obstacles:InvalidParameter', ...
                    'Parameter %s must be a finite non-negative real scalar.', name);
            end
            val = double(raw);
        end

        function val = validatePositiveScalar(raw, name)
            if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && ...
                    isfinite(raw) && raw > 0)
                error('RobotProject:Obstacles:InvalidParameter', ...
                    'Parameter %s must be a finite positive real scalar.', name);
            end
            val = double(raw);
        end
    end
end
