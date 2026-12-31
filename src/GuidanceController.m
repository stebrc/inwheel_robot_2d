classdef GuidanceController < handle
    % GuidanceController Look-ahead / Line-of-Sight (LOS) path-following guidance.
    %
    % Maps the robot state and a spline or polyline route to [T_cmd; theta_cmd].
    %
    %   1. Project the robot position onto the route.
    %   2. Look-ahead target at s_la = min(s_closest + L_d, s_total).
    %   3. LOS / pure-pursuit heading command:
    %        theta_cmd = atan2(y_la - y, x_la - x)  [rad]
    %   4. Curvature-aware thrust with goal ramp-down inside r_goal:
    %        kappa_eff = max(|kappa(s_closest)|, |kappa(s_la)|)
    %        T_cmd = T_nom * (1 / (1 + k_kappa * kappa_eff)) * f_ey * f_goal
    %      where f_goal tapers linearly from 1 at d_goal = r_goal to 0 at
    %      d_goal = 0 once near the end of the path.
    %   5. Law-agnostic reactive obstacle avoidance (when an obstacle snapshot
    %      with centers (2xM) and radii (1xM) is supplied):
    %        R_eff,i = r_i + robot_radius + safety_margin
    %        d_clear,i = ||p_hat - c_i|| - R_eff,i
    %        n_i = (p_hat - c_i) / ||p_hat - c_i||
    %      Velocity obstacles (VO) search headings and speeds using the
    %      closest approach over a finite horizon. Artificial potential fields
    %      (APF) add a smooth repulsive + tangential detour to the LOS unit
    %      vector. The radial repulsion uses a quartic C1 smoothstep that concentrates
    %      authority near R_eff while vanishing at influence_dist, and its
    %      radial component is attenuated for obstacles behind the LOS. The
    %      tangent side is locked on first detection to prevent oscillation on
    %      head-on approaches. Optional law-agnostic closing-speed boosting
    %      finite-differences consecutive snapshot centers over dt to increase
    %      avoidance weight for rapidly approaching obstacles without any
    %      knowledge of their motion law. Thrust is strongly tapered inside a
    %      tight clearance emergency band and multiplied by max(0, cos(e_psi))
    %      inside a pivot-before-drive band. Diagnostics expose the exact
    %      internal vectors u_los, f_rep_total, f_tan_total, u_blend, plus
    %      activeMask and d_clear for every obstacle, enabling faithful live
    %      guidance visualization and unit verification.
    %
    % References:
    %   Fossen, T. I. (2011). Handbook of Marine Craft Hydrodynamics and
    %       Motion Control. Wiley.
    %   Fossen, T. I. (2021). Handbook of Marine Craft Hydrodynamics and
    %       Motion Control (2nd ed.). Wiley.
    %   Coulter, R. C. (1992). Implementation of the Pure Pursuit Path
    %       Tracking Algorithm. CMU-RI-TR-92-01, Carnegie Mellon University.
    %   Siegwart, R., Nourbakhsh, I. R., & Scaramuzza, D. (2011).
    %       Introduction to Autonomous Mobile Robots (2nd ed.). MIT Press.
    %   Khatib, O. (1986). Real-Time Obstacle Avoidance for Manipulators and
    %       Mobile Robots. The International Journal of Robotics Research,
    %       5(1), 90-98.
    %   Borenstein, J., & Koren, Y. (1991). The Vector Field Histogram--Fast
    %       Obstacle Avoidance for Mobile Robots. IEEE Transactions on Robotics
    %       and Automation, 7(3), 278-288.

    properties (Access = public)
        L_d (1,1) double {mustBeFinite, mustBePositive} = 1.2          % Look-ahead distance [m]
        T_nom (1,1) double {mustBeFinite, mustBeNonnegative} = 18.0    % Nominal cruise thrust [N]
        r_goal (1,1) double {mustBeFinite, mustBePositive} = 0.50      % Goal tolerance / slowdown radius [m]
        k_kappa (1,1) double {mustBeFinite, mustBeNonnegative} = 1.5   % Curvature slowdown gain [m]
        k_ey (1,1) double {mustBeFinite, mustBeNonnegative} = 0.25     % Cross-track thrust scaling gain [1/m]
        useCrossTrackScaling (1,1) logical = false                     % Optional cross-track thrust taper
        robot_radius (1,1) double {mustBeFinite, mustBeNonnegative} = 0.35  % Robot radius [m]
        safety_margin (1,1) double {mustBeFinite, mustBeNonnegative} = 0.60 % Safety margin [m]
        influence_dist (1,1) double {mustBeFinite, mustBePositive} = 3.5    % Avoidance influence distance [m]
        k_rep (1,1) double {mustBeFinite, mustBeNonnegative} = 2.5     % Repulsive/detour gain [-]
        emergency_clearance (1,1) double {mustBeFinite, mustBeNonnegative} = 0.50 % Strong deceleration clearance [m]
        pivot_clearance (1,1) double {mustBeFinite, mustBeNonnegative} = 0.30     % Pivot-before-drive clearance [m]
        closing_speed_gain (1,1) double {mustBeFinite, mustBeNonnegative} = 1.0   % Closing-speed weight boost [s/m]
        max_closing_boost (1,1) double {mustBeFinite, mustBeGreaterThanOrEqual(max_closing_boost,1.0)} = 3.0 % Closing boost cap [-]
        radial_behind_factor (1,1) double {mustBeFinite, mustBeGreaterThanOrEqual(radial_behind_factor,0.0), mustBeLessThanOrEqual(radial_behind_factor,1.0)} = 0.20 % Behind-LOS radial attenuation [-]
        debug (1,1) logical = false                                    % Debug logging flag
    end

    properties (SetAccess = private)
        method (1,1) string {mustBeMember(method, ["apf", "vo"])} = "apf"
        v_cruise (1,1) double {mustBeFinite, mustBePositive} = 4.0
        vo_time_horizon (1,1) double {mustBeFinite, mustBePositive} = 5.0
        vo_num_angles (1,1) double {mustBeFinite, mustBeInteger, mustBePositive} = 37
        vo_speed_scales (1,:) double {mustBeFinite, mustBeNonempty, ...
            mustBeGreaterThanOrEqual(vo_speed_scales, 0), ...
            mustBeLessThanOrEqual(vo_speed_scales, 1)} = [0.0, 0.35, 0.65, 1.0]
        vo_w_heading (1,1) double {mustBeFinite, mustBeNonnegative} = 1.0
        vo_w_speed (1,1) double {mustBeFinite, mustBeNonnegative} = 0.15
        vo_planner_buffer (1,1) double {mustBeFinite, mustBeNonnegative} = 0.30
        vo_dt_fd (1,1) double {mustBeFinite, mustBeNonnegative} = 0.0 % Zero disables the fallback
    end

    properties (Access = private)
        previousVoDirection (2,:) double {mustBeFinite} = zeros(2, 0)
        lastArcLength (1,1) double {mustBeFinite, mustBeNonnegative} = 0.0
        hasStarted (1,1) logical = false
        avoidSides (1,:) double = zeros(1, 0)                          % Locked detour side per obstacle
        prevCenters (2,:) double {mustBeFinite} = zeros(2, 0)          % Previous snapshot centers for finite difference [m]
        hasPrevCenters (1,1) logical = false                           % True once a snapshot has been seen
    end

    methods
        function obj = GuidanceController(config, obstacle_config)
            % GuidanceController Constructor.
            % Required fields: L_d [m], T_nom [N], r_goal [m].
            % Optional fields: k_kappa, k_ey, useCrossTrackScaling, debug.
            % Optional second argument obstacle_config supplies robot_radius,
            % safety_margin, influence_dist, and k_rep (e.g., config.obstacles),
            % plus optional APF tuning or method='vo' and VO tuning fields.
            % Optional config.v_cruise sets the VO nominal straight-line speed [m/s].
            arguments
                config (1,1) struct = struct('L_d', 1.2, 'T_nom', 18.0, 'r_goal', 0.50)
                obstacle_config (1,1) struct = struct()
            end

            requiredFields = {'L_d', 'T_nom', 'r_goal'};
            for i = 1:numel(requiredFields)
                if ~isfield(config, requiredFields{i})
                    error('PIDProject:Guidance:MissingConfig', ...
                        'Config struct is missing required field: %s', requiredFields{i});
                end
            end

            L_d = config.L_d;
            if ~(isnumeric(L_d) && isreal(L_d) && isscalar(L_d) && isfinite(L_d) && L_d > 0)
                error('PIDProject:Guidance:InvalidLookahead', ...
                    'Look-ahead distance L_d must be a finite positive real scalar [m].');
            end
            obj.L_d = double(L_d);

            obj.T_nom = GuidanceController.validateNonnegativeScalar(config.T_nom, 'T_nom');
            obj.r_goal = GuidanceController.validatePositiveScalar(config.r_goal, 'r_goal');

            if isfield(config, 'k_kappa')
                obj.k_kappa = GuidanceController.validateNonnegativeScalar(config.k_kappa, 'k_kappa');
            end
            if isfield(config, 'k_ey')
                obj.k_ey = GuidanceController.validateNonnegativeScalar(config.k_ey, 'k_ey');
            end
            if isfield(config, 'useCrossTrackScaling')
                obj.useCrossTrackScaling = logical(config.useCrossTrackScaling);
            end
            if isfield(config, 'debug')
                obj.debug = logical(config.debug);
            end

            if isfield(config, 'v_cruise')
                obj.v_cruise = GuidanceController.validatePositiveScalar(config.v_cruise, 'v_cruise');
            end
            if isfield(obstacle_config, 'method')
                rawMethod = obstacle_config.method;
                if ~((ischar(rawMethod) && isrow(rawMethod)) || ...
                        (isstring(rawMethod) && isscalar(rawMethod) && ~ismissing(rawMethod))) || ...
                        ~any(strcmp(rawMethod, {'apf', 'vo'}))
                    error('PIDProject:Guidance:InvalidObstacleMethod', ...
                        'Obstacle avoidance method must be ''apf'' or ''vo''.');
                end
                obj.method = string(rawMethod);
            end

            if ~isempty(fieldnames(obstacle_config))
                requiredObsFields = {'robot_radius', 'safety_margin', ...
                    'influence_dist', 'k_rep'};
                for i = 1:numel(requiredObsFields)
                    name = requiredObsFields{i};
                    if isfield(obstacle_config, name)
                        if strcmp(name, 'influence_dist')
                            obj.(name) = GuidanceController.validatePositiveScalar(obstacle_config.(name), name);
                        else
                            obj.(name) = GuidanceController.validateNonnegativeScalar(obstacle_config.(name), name);
                        end
                    elseif obj.method == "apf"
                        error('PIDProject:Guidance:MissingObstacleConfig', ...
                            'Obstacle config struct is missing required field: %s', name);
                    end
                end
                if isfield(obstacle_config, 'emergency_clearance')
                    obj.emergency_clearance = GuidanceController.validateNonnegativeScalar( ...
                        obstacle_config.emergency_clearance, 'emergency_clearance');
                end
                if isfield(obstacle_config, 'pivot_clearance')
                    obj.pivot_clearance = GuidanceController.validateNonnegativeScalar( ...
                        obstacle_config.pivot_clearance, 'pivot_clearance');
                end
                if isfield(obstacle_config, 'closing_speed_gain')
                    obj.closing_speed_gain = GuidanceController.validateNonnegativeScalar( ...
                        obstacle_config.closing_speed_gain, 'closing_speed_gain');
                end
                if isfield(obstacle_config, 'max_closing_boost')
                    rawBoost = obstacle_config.max_closing_boost;
                    if ~(isnumeric(rawBoost) && isreal(rawBoost) && ...
                            isscalar(rawBoost) && isfinite(rawBoost) && ...
                            rawBoost >= 1.0)
                        error('PIDProject:Guidance:InvalidValue', ...
                            'Parameter max_closing_boost must be a finite real scalar >= 1.');
                    end
                    obj.max_closing_boost = double(rawBoost);
                end
                if isfield(obstacle_config, 'radial_behind_factor')
                    rawBehind = obstacle_config.radial_behind_factor;
                    if ~(isnumeric(rawBehind) && isreal(rawBehind) && ...
                            isscalar(rawBehind) && isfinite(rawBehind) && ...
                            rawBehind >= 0.0 && rawBehind <= 1.0)
                        error('PIDProject:Guidance:InvalidValue', ...
                            'Parameter radial_behind_factor must be a finite real scalar in [0, 1].');
                    end
                    obj.radial_behind_factor = double(rawBehind);
                end
            end

            obj.configureVelocityObstacles(obstacle_config);

            if obj.debug
                fprintf('[GuidanceController] Initialized: L_d=%.2f m, T_nom=%.2f N, r_goal=%.2f m, k_kappa=%.2f\n', ...
                    obj.L_d, obj.T_nom, obj.r_goal, obj.k_kappa);
            end
        end

        function [cmd, goalReached, diag] = compute(obj, state, path, obstacleSnapshot, dt)
            % compute Generates [T_cmd; theta_cmd], goalReached flag, and diagnostics.
            % Optional obstacleSnapshot struct fields:
            %   centers (2xM) instantaneous obstacle centers [m]
            %   radii   (1xM) instantaneous obstacle radii [m]
            % Optional dt (positive scalar [s]) enables a law-agnostic
            % finite-difference estimate of obstacle velocity from consecutive
            % snapshots for APF closing-speed boosting or VO prediction.
            % VO uses vo_dt_fd when dt is omitted and a fallback is configured.
            arguments
                obj
                state (6,1) double {mustBeFinite}
                path (1,1)
                obstacleSnapshot (1,1) struct = struct()
                dt (1,1) double {mustBeReal} = NaN
            end

            isPolyline = isa(path, 'PolylinePath2D');
            if ~isPolyline && ~isa(path, 'SplinePath2D')
                error('PIDProject:Guidance:InvalidPath', 'Path must be a PolylinePath2D or SplinePath2D.');
            end

            hasDt = ~isnan(dt);
            if hasDt && (~isfinite(dt) || dt <= 0)
                error('PIDProject:Guidance:InvalidTimeStep', ...
                    'Optional dt must be a finite positive real scalar [s].');
            end

            if ~hasDt && obj.method == "vo" && obj.vo_dt_fd > 0
                dt = obj.vo_dt_fd;
                hasDt = true;
            end

            [obsCenters, obsRadii] = obj.parseObstacleSnapshot(obstacleSnapshot);
            M = numel(obsRadii);
            obsVelocities = zeros(2, M);
            if M > 0
                if hasDt && obj.hasPrevCenters && size(obj.prevCenters, 2) == M
                    obsVelocities = (obsCenters - obj.prevCenters) / double(dt);
                end
                obj.prevCenters = obsCenters;
                obj.hasPrevCenters = true;
            else
                obj.prevCenters = zeros(2, 0);
                obj.hasPrevCenters = false;
            end

            pos = state(1:2);
            if obj.hasStarted && ~isPolyline
                sHint = obj.lastArcLength;
            else
                sHint = NaN;
            end

            % Project current position onto the active route
            [pClosest, sClosest, eY] = path.projectClosestPoint(pos, sHint);
            [~, ~, thetaP, kappaClosest] = path.evaluate(sClosest);

            % Update tracking hint
            obj.lastArcLength = sClosest;
            obj.hasStarted = true;

            % Look-ahead target point along path
            [pLa, sLa, thetaLa, kappaLa] = path.getLookaheadPoint(sClosest, obj.L_d);

            % LOS / look-ahead bearing command (fallback to tangent if coincident)
            vecToLa = pLa - pos;
            if hypot(vecToLa(1), vecToLa(2)) > 1e-9
                thetaCmd = atan2(vecToLa(2), vecToLa(1));
            else
                thetaCmd = thetaLa;
            end
            thetaNom = thetaCmd;
            uLos = [cos(thetaNom); sin(thetaNom)];

            % Distance to final waypoint and remaining arc length
            pGoal = path.evaluate(path.totalLength);
            dGoal = hypot(pGoal(1) - pos(1), pGoal(2) - pos(2));
            sRem = path.totalLength - sClosest;
            nearEnd = (sRem <= max(2.0 * obj.r_goal, obj.L_d));

            % Curvature-based thrust slowdown (anticipates upcoming turn)
            kappaEff = max(abs(kappaClosest), abs(kappaLa));
            curvScale = 1.0 / (1.0 + obj.k_kappa * kappaEff);

            % Optional cross-track error slowdown
            if obj.useCrossTrackScaling
                eyScale = 1.0 / (1.0 + obj.k_ey * abs(eY));
            else
                eyScale = 1.0;
            end

            % Smooth linear thrust ramp-down inside r_goal near path end
            if nearEnd && (dGoal < obj.r_goal)
                goalScale = max(0.0, dGoal / obj.r_goal);
            else
                goalScale = 1.0;
            end

            TCmd = obj.T_nom * curvScale * eyScale * goalScale;
            goalReached = (dGoal <= obj.r_goal) && nearEnd;

            % Law-agnostic reactive obstacle avoidance using instantaneous geometry
            obstacleActive = false;
            obstacleMinClearance = Inf;
            obstacleThrustScale = 1.0;
            obstacleHeadingOffset = 0.0;
            fRepTotal = zeros(2, 1);
            fTanTotal = zeros(2, 1);
            activeMask = false(1, M);
            dClearVec = zeros(1, M);

            if M > 0 && obj.method == "vo"
                rEff = obsRadii + obj.robot_radius + obj.safety_margin;
                [thetaCmd, obstacleThrustScale, fRepTotal, activeMask, dClearVec] = ...
                    obj.solveVelocityObstacles(state, thetaNom, uLos, ...
                    obsCenters, obsVelocities, rEff);
                obstacleActive = any(activeMask);
                if obstacleActive
                    obstacleMinClearance = min(dClearVec(activeMask));
                end
                fTanTotal = [cos(thetaCmd); sin(thetaCmd)] - uLos;
                TCmd = TCmd * obstacleThrustScale;
                obstacleHeadingOffset = atan2(sin(thetaCmd - thetaNom), ...
                    cos(thetaCmd - thetaNom));
            elseif M > 0
                if numel(obj.avoidSides) < M
                    obj.avoidSides = [obj.avoidSides, zeros(1, M - numel(obj.avoidSides))];
                elseif numel(obj.avoidSides) > M
                    obj.avoidSides = obj.avoidSides(1:M);
                end

                vDes = uLos;
                maxWeight = 0.0;
                for i = 1:M
                    c_i = obsCenters(:, i);
                    offset = pos - c_i;
                    dist = hypot(offset(1), offset(2));
                    rEff = obsRadii(i) + obj.robot_radius + obj.safety_margin;

                    if dist <= 1e-9
                        n_i = -uLos;
                        dist = 0.0;
                    else
                        n_i = offset / dist;
                    end
                    dClear = dist - rEff;
                    dClearVec(i) = dClear;

                    if dClear < obj.influence_dist
                        progress = (obj.influence_dist - dClear) / obj.influence_dist;
                        progress = min(max(progress, 0.0), 1.0);
                        % Quartic C1 smoothstep: mild far-field influence,
                        % steep authority concentration near R_eff.
                        weight = progress^4 * (5.0 - 4.0 * progress);

                        % Law-agnostic closing-speed boost from finite-
                        % difference obstacle velocity along the outward
                        % normal (positive when obstacle approaches robot).
                        closingSpeed = max(0.0, dot(obsVelocities(:, i), n_i));
                        closingBoost = min(obj.max_closing_boost, ...
                            1.0 + obj.closing_speed_gain * closingSpeed);
                        weight = weight * closingBoost;

                        activeMask(i) = true;
                        obstacleActive = true;
                        obstacleMinClearance = min(obstacleMinClearance, dClear);
                        maxWeight = max(maxWeight, weight);

                        perp = [-n_i(2); n_i(1)];
                        proj = dot(perp, uLos);
                        if obj.avoidSides(i) == 0
                            if abs(proj) > 1e-3
                                side = sign(proj);
                            else
                                side = 1.0;
                            end
                            obj.avoidSides(i) = side;
                        else
                            side = obj.avoidSides(i);
                        end
                        tangent = side * perp;

                        % Fade tangential detour once the obstacle is behind the
                        % LOS direction so the robot smoothly rejoins the path.
                        frontFactor = 0.5 * (1.0 - dot(n_i, uLos));
                        frontFactor = min(max(frontFactor, 0.0), 1.0);
                        breachFrac = min(max(-dClear / max(rEff, 0.1), 0.0), 1.0);
                        radialGain = (0.25 + 0.25 * breachFrac) * ...
                            (obj.radial_behind_factor + ...
                            (1.0 - obj.radial_behind_factor) * frontFactor);

                        fRepTotal = fRepTotal + ...
                            obj.k_rep * weight * radialGain * n_i;
                        fTanTotal = fTanTotal + ...
                            obj.k_rep * weight * frontFactor * tangent;
                    else
                        obj.avoidSides(i) = 0.0;
                    end
                end

                if obstacleActive && obj.k_rep > 0
                    vDes = uLos + fRepTotal + fTanTotal;
                    if hypot(vDes(1), vDes(2)) > 1e-9
                        thetaCmd = atan2(vDes(2), vDes(1));
                    end
                    baseScale = max(0.0, 1.0 - 0.35 * min(maxWeight, 1.0));
                    emergencyScale = 1.0;
                    if obstacleMinClearance < obj.emergency_clearance
                        tightFrac = min(max( ...
                            (obj.emergency_clearance - obstacleMinClearance) / ...
                            max(obj.emergency_clearance, 1e-9), 0.0), 1.0);
                        emergencyScale = max(0.05, 1.0 - 0.95 * tightFrac);
                    end
                    if obstacleMinClearance < obj.pivot_clearance
                        ePsi = atan2(sin(thetaCmd - state(3)), ...
                            cos(thetaCmd - state(3)));
                        emergencyScale = emergencyScale * max(0.0, cos(ePsi));
                    end
                    obstacleThrustScale = baseScale * emergencyScale;
                    TCmd = TCmd * obstacleThrustScale;
                    obstacleHeadingOffset = atan2(sin(thetaCmd - thetaNom), ...
                        cos(thetaCmd - thetaNom));
                end
            else
                obj.previousVoDirection = zeros(2, 0);
            end
            if isPolyline
                positionError = norm(pos - path.endPose(1:2));
                alignGoal = positionError <= path.goalPosTol;
                yawError = ThrustThetaController.wrapAngleToPi(state(3) - path.endPose(3));
                goalReached = alignGoal && abs(yawError) <= path.goalYawTol;
                if alignGoal
                    TCmd = 0.0;
                    thetaCmd = path.endPose(3);
                    uLos = [cos(thetaCmd); sin(thetaCmd)];
                    fRepTotal = zeros(2, 1);
                    fTanTotal = zeros(2, 1);
                    obstacleHeadingOffset = 0.0;
                else
                    TCmd = TCmd * max(0, cos(thetaCmd - state(3)));
                    if nearEnd && dGoal < 2.5
                        % Slow before entering the pose tolerance so the chassis
                        % does not coast through it during the zero-thrust pivot.
                        targetSpeed = min(0.9, max(0.12, dGoal - 0.75 * path.goalPosTol));
                        TCmd = min(TCmd, 18.0 * (targetSpeed - state(4)));
                        if dGoal <= path.goalPosTol && norm(pGoal - path.endPose(1:2)) > 1e-9
                            % A snapped goal is temporary. Wait for a clear route
                            % to the requested pose rather than declaring arrival.
                            TCmd = min(0.0, -18.0 * state(4));
                        end
                    end
                end
                dGoal = positionError;
            end
            uBlend = [cos(thetaCmd); sin(thetaCmd)];

            cmd = [TCmd; thetaCmd];
            diag = struct( ...
                'p_closest', pClosest, ...
                's_closest', sClosest, ...
                'e_y', eY, ...
                'p_la', pLa, ...
                's_la', sLa, ...
                'theta_p', thetaP, ...
                'kappa', kappaClosest, ...
                'kappa_la', kappaLa, ...
                'd_goal', dGoal, ...
                'curv_scale', curvScale, ...
                'goal_scale', goalScale, ...
                'obstacle_active', obstacleActive, ...
                'obstacle_min_clearance', obstacleMinClearance, ...
                'obstacle_thrust_scale', obstacleThrustScale, ...
                'obstacle_heading_offset', obstacleHeadingOffset, ...
                'u_los', uLos, ...
                'f_rep_total', fRepTotal, ...
                'f_tan_total', fTanTotal, ...
                'u_blend', uBlend, ...
                'activeMask', activeMask, ...
                'd_clear', dClearVec);

            if obj.debug
                fprintf('[GuidanceController] s=%.2f/%.2f m, e_y=%.3f m, T=%.2f N, theta=%.1f deg, goal=%d\n', ...
                    sClosest, path.totalLength, eY, TCmd, rad2deg(thetaCmd), goalReached);
                if obstacleActive
                    fprintf('[GuidanceController] Obstacle avoidance active: min inflated clearance=%.3f m, thrust scale=%.2f\n', ...
                        obstacleMinClearance, obstacleThrustScale);
                end
            end
        end

        function reset(obj)
            % reset Resets internal arc-length projection hint and avoidance memory.
            arguments
                obj
            end
            obj.lastArcLength = 0.0;
            obj.hasStarted = false;
            obj.avoidSides = zeros(1, 0);
            obj.prevCenters = zeros(2, 0);
            obj.hasPrevCenters = false;
            obj.previousVoDirection = zeros(2, 0);
        end
    end

    methods (Access = private)
        function configureVelocityObstacles(obj, config)
            positiveFields = {'vo_time_horizon', 'vo_dt_fd'};
            for k = 1:numel(positiveFields)
                name = positiveFields{k};
                if isfield(config, name)
                    obj.(name) = GuidanceController.validatePositiveScalar(config.(name), name);
                end
            end
            if isfield(config, 'vo_num_angles')
                count = GuidanceController.validatePositiveScalar(config.vo_num_angles, 'vo_num_angles');
                if count ~= fix(count)
                    error('PIDProject:Guidance:InvalidValue', ...
                        'Parameter vo_num_angles must be a positive integer.');
                end
                obj.vo_num_angles = count;
            end
            if isfield(config, 'vo_speed_scales')
                scales = config.vo_speed_scales;
                if ~(isa(scales, 'double') && isreal(scales) && isrow(scales) && ...
                        ~isempty(scales) && all(isfinite(scales) & scales >= 0 & scales <= 1))
                    error('PIDProject:Guidance:InvalidValue', ...
                        'Parameter vo_speed_scales must be a nonempty double row vector in [0, 1].');
                end
                obj.vo_speed_scales = scales;
            end
            if isfield(config, 'vo_w_heading')
                obj.vo_w_heading = GuidanceController.validateNonnegativeScalar( ...
                    config.vo_w_heading, 'vo_w_heading');
            end
            if isfield(config, 'vo_w_speed')
                obj.vo_w_speed = GuidanceController.validateNonnegativeScalar( ...
                    config.vo_w_speed, 'vo_w_speed');
            end
            if isfield(config, 'vo_planner_buffer')
                obj.vo_planner_buffer = GuidanceController.validateNonnegativeScalar( ...
                    config.vo_planner_buffer, 'vo_planner_buffer');
            end
        end

        function [theta, thrustScale, escape, activeMask, clearance] = ...
                solveVelocityObstacles(obj, state, thetaNom, uLos, centers, velocities, radii)
            cruise = obj.v_cruise;
            relativePositions = centers - state(1:2);
            clearance = vecnorm(relativePositions, 2, 1) - radii;
            planningRadii = radii + obj.vo_planner_buffer;
            planningClearance = clearance - obj.vo_planner_buffer;

            % Include LOS even with an even angular count or a singleton grid.
            offsets = 0;
            if obj.vo_num_angles > 1
                grid = linspace(-pi, pi, obj.vo_num_angles);
                offsets = [0, grid(grid ~= 0)];
            end
            [headings, scales] = ndgrid(thetaNom + offsets, ...
                sort(obj.vo_speed_scales, 'descend'));
            headings = headings(:).';
            scales = scales(:).';
            directions = [cos(headings); sin(headings)];
            speeds = cruise * scales;
            candidates = directions .* speeds;
            nominal = cruise * uLos;

            % Check the same disk at the carried speed when yielding. Also
            % account for the distance traveled while the chassis starts turning.
            surge = state(4);
            coasting = speeds < surge;
            coastingVelocities = surge * directions(:, coasting);
            responseTime = min(0.50, obj.vo_time_horizon);
            forwardVelocity = surge * [cos(state(3)); sin(state(3))];
            delayedPositions = relativePositions + responseTime * (velocities - forwardVelocity);
            delayedClearance = vecnorm(delayedPositions, 2, 1) - planningRadii;

            safe = true(size(scales));
            nominalBlocked = false(size(radii));
            nominalClearance = Inf(size(radii));
            for i = 1:numel(radii)
                relativeVelocities = [nominal, candidates] - velocities(:, i);
                [blocked, closestClearance] = GuidanceController.velocityCollisions( ...
                    relativePositions(:, i), relativeVelocities, ...
                    planningRadii(i), planningClearance(i), obj.vo_time_horizon);
                nominalBlocked(i) = blocked(1);
                nominalClearance(i) = closestClearance(1);
                safe = safe & ~blocked(2:end);
                if any(coasting)
                    blockedCoasting = GuidanceController.velocityCollisions( ...
                        relativePositions(:, i), coastingVelocities - velocities(:, i), ...
                        planningRadii(i), planningClearance(i), obj.vo_time_horizon);
                    safe(coasting) = safe(coasting) & ~blockedCoasting;
                end
                blockedAfterTurn = GuidanceController.velocityCollisions( ...
                    delayedPositions(:, i), relativeVelocities(:, 2:end), ...
                    planningRadii(i), delayedClearance(i), obj.vo_time_horizon - responseTime);
                safe = safe & ~blockedAfterTurn;
            end

            activeMask = nominalBlocked | clearance < obj.influence_dist;
            escape = zeros(2, 1);
            if any(nominalBlocked)
                nominalClearance(~nominalBlocked) = Inf;
                [~, threat] = min(nominalClearance);
                escape = -relativePositions(:, threat);
                if norm(escape) > 0
                    escape = escape / norm(escape);
                else
                    escape = -uLos;
                end
            end

            theta = thetaNom;
            thrustScale = 0.0;
            if any(safe)
                costs = obj.vo_w_heading * sum((candidates - nominal).^2, 1) + ...
                    obj.vo_w_speed * (cruise * (1.0 - scales)).^2;
                if any(nominalBlocked) && ~isempty(obj.previousVoDirection)
                    moving = scales > 0;
                    costs(moving) = costs(moving) + 0.25 * cruise^2 * ...
                        sum((directions(:, moving) - obj.previousVoDirection).^2, 1);
                end
                costs(~safe) = Inf;
                [~, best] = min(costs);
                thrustScale = scales(best);
                if thrustScale > 0
                    theta = atan2(candidates(2, best), candidates(1, best));
                elseif ~isempty(obj.previousVoDirection)
                    theta = atan2(obj.previousVoDirection(2), obj.previousVoDirection(1));
                end
            elseif any(escape)
                % With no safe command, cut drive thrust and pivot away.
                theta = atan2(escape(2), escape(1));
            end

            if any(activeMask)
                thrustScale = thrustScale * max(0.0, cos(theta - state(3)));
            end
            obj.previousVoDirection = [cos(theta); sin(theta)];
        end

        function [centers, radii] = parseObstacleSnapshot(~, snapshot)
            centers = zeros(2, 0);
            radii = zeros(1, 0);
            if isempty(fieldnames(snapshot))
                return;
            end
            if ~isfield(snapshot, 'centers') || ~isfield(snapshot, 'radii')
                error('PIDProject:Guidance:InvalidObstacleSnapshot', ...
                    'Obstacle snapshot must contain centers (2xM) and radii (1xM) fields.');
            end
            c = snapshot.centers;
            r = snapshot.radii;
            validCenters = isnumeric(c) && isreal(c) && ndims(c) == 2 && ...
                size(c, 1) == 2 && all(isfinite(c(:)));
            validRadii = isnumeric(r) && isreal(r) && ndims(r) == 2 && ...
                size(r, 1) == 1 && all(isfinite(r(:))) && all(r(:) >= 0);
            if ~(validCenters && validRadii && size(c, 2) == numel(r))
                error('PIDProject:Guidance:InvalidObstacleSnapshot', ...
                    'Obstacle snapshot requires finite centers (2xM) and non-negative radii (1xM) with matching M.');
            end
            centers = double(c);
            radii = double(r);
        end
    end

    methods (Static, Access = private)
        function [blocked, closestClearance] = ...
                velocityCollisions(position, velocities, radius, clearance, horizon)
            % Relative displacement is position - velocities * t.
            speedSquared = sum(velocities.^2, 1);
            moving = speedSquared > 0;
            closing = position.' * velocities;
            timeClosest = zeros(size(speedSquared));
            timeClosest(moving) = min(horizon, max(0, closing(moving) ./ speedSquared(moving)));
            closestClearance = vecnorm(position - velocities .* timeClosest, 2, 1) - radius;
            if clearance <= 0
                % From a breach, accept only motion that opens the separation.
                % At the exact center any nonzero relative velocity opens it.
                blocked = closing >= 0;
                if ~any(position)
                    blocked = ~moving;
                end
            else
                blocked = closestClearance <= 0;
            end
        end

        function val = validatePositiveScalar(raw, name)
            if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && isfinite(raw) && raw > 0)
                error('PIDProject:Guidance:InvalidValue', ...
                    'Parameter %s must be a finite positive real scalar.', name);
            end
            val = double(raw);
        end

        function val = validateNonnegativeScalar(raw, name)
            if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && isfinite(raw) && raw >= 0)
                error('PIDProject:Guidance:InvalidValue', ...
                    'Parameter %s must be a finite non-negative real scalar.', name);
            end
            val = double(raw);
        end
    end
end
