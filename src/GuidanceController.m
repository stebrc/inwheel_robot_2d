classdef GuidanceController < handle
    % GuidanceController Look-ahead / Line-of-Sight (LOS) path-following guidance.
    %
    % Maps the current robot state [x; y; psi; u; v; r] and a SplinePath2D object
    % into high-level commands [T_cmd; theta_cmd] ([N]; [rad]):
    %
    %   1. Project robot position onto spline -> (p_closest, s_closest, e_y).
    %   2. Look-ahead target at s_la = min(s_closest + L_d, s_total).
    %   3. LOS / pure-pursuit heading command:
    %        theta_cmd = atan2(y_la - y, x_la - x)  [rad]
    %   4. Curvature-aware thrust with goal ramp-down inside r_goal:
    %        kappa_eff = max(|kappa(s_closest)|, |kappa(s_la)|)
    %        T_cmd = T_nom * (1 / (1 + k_kappa * kappa_eff)) * f_ey * f_goal
    %      where f_goal tapers linearly from 1 at d_goal = r_goal to 0 at
    %      d_goal = 0 once near the end of the path.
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

    properties (Access = public)
        L_d (1,1) double {mustBeFinite, mustBePositive} = 1.2          % Look-ahead distance [m]
        T_nom (1,1) double {mustBeFinite, mustBeNonnegative} = 18.0    % Nominal cruise thrust [N]
        r_goal (1,1) double {mustBeFinite, mustBePositive} = 0.50      % Goal tolerance / slowdown radius [m]
        k_kappa (1,1) double {mustBeFinite, mustBeNonnegative} = 1.5   % Curvature slowdown gain [m]
        k_ey (1,1) double {mustBeFinite, mustBeNonnegative} = 0.25     % Cross-track thrust scaling gain [1/m]
        useCrossTrackScaling (1,1) logical = false                     % Optional cross-track thrust taper
        debug (1,1) logical = false                                    % Debug logging flag
    end

    properties (Access = private)
        lastArcLength (1,1) double {mustBeFinite, mustBeNonnegative} = 0.0
        hasStarted (1,1) logical = false
    end

    methods
        function obj = GuidanceController(config)
            % GuidanceController Constructor.
            % Required fields: L_d [m], T_nom [N], r_goal [m].
            % Optional fields: k_kappa, k_ey, useCrossTrackScaling, debug.
            arguments
                config (1,1) struct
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

            if obj.debug
                fprintf('[GuidanceController] Initialized: L_d=%.2f m, T_nom=%.2f N, r_goal=%.2f m, k_kappa=%.2f\n', ...
                    obj.L_d, obj.T_nom, obj.r_goal, obj.k_kappa);
            end
        end

        function [cmd, goalReached, diag] = compute(obj, state, path)
            % compute Generates [T_cmd; theta_cmd], goalReached flag, and diagnostics.
            arguments
                obj
                state (6,1) double {mustBeFinite}
                path (1,1) SplinePath2D
            end

            pos = state(1:2);
            if obj.hasStarted
                sHint = obj.lastArcLength;
            else
                sHint = NaN;
            end

            % Project current position onto spline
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
                'goal_scale', goalScale);

            if obj.debug
                fprintf('[GuidanceController] s=%.2f/%.2f m, e_y=%.3f m, T=%.2f N, theta=%.1f deg, goal=%d\n', ...
                    sClosest, path.totalLength, eY, TCmd, rad2deg(thetaCmd), goalReached);
            end
        end

        function reset(obj)
            % reset Resets internal arc-length projection hint state.
            arguments
                obj
            end
            obj.lastArcLength = 0.0;
            obj.hasStarted = false;
        end
    end

    methods (Static, Access = private)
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
