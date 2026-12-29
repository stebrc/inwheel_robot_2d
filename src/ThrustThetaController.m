classdef ThrustThetaController < handle
    % ThrustThetaController High-level (T, theta) and speed/heading PID controller.
    %
    % Maps current robot state [x; y; psi; u; v; r] and desired thrust T_cmd [N]
    % (or surge speed u_ref [m/s]) plus heading angle theta_cmd [rad] into a
    % desired planar body wrench [F_x_cmd; tau_z_cmd] ([N]; [N*m]).
    %
    % Heading error is always wrapped to [-pi, pi] using atan2(sin(e), cos(e))
    % (equivalent to wrapToPi without requiring the Mapping Toolbox), preventing
    % 358 deg rotations when crossing the +-pi discontinuity.
    %
    % Anti-windup combines symmetric integral clamping with conditional
    % integration on saturated force/torque outputs.
    %
    % Reference:
    %   Astrom, K. J., & Murray, R. M. (2008). Feedback Systems: An Introduction
    %       for Scientists and Engineers. Princeton University Press.

    properties (Access = public)
        Kp_psi (1,1) double {mustBeFinite, mustBeNonnegative} = 18.0     % Heading P gain [N*m/rad]
        Ki_psi (1,1) double {mustBeFinite, mustBeNonnegative} = 0.5      % Heading I gain [N*m/(rad*s)]
        Kd_psi (1,1) double {mustBeFinite, mustBeNonnegative} = 6.0      % Heading D gain [N*m*s/rad]
        Kp_u (1,1) double {mustBeFinite, mustBeNonnegative} = 15.0       % Speed P gain [N*s/m]
        Ki_u (1,1) double {mustBeFinite, mustBeNonnegative} = 2.0        % Speed I gain [N/m]
        Kd_u (1,1) double {mustBeFinite, mustBeNonnegative} = 0.5        % Speed D gain [N*s^2/m]
        Fx_limit (1,1) double {mustBePositive} = 80.0                    % Symmetric Fx limit [N]
        tau_limit (1,1) double {mustBePositive} = 18.0                   % Symmetric tau_z limit [N*m]
        integral_limit_psi (1,1) double {mustBePositive} = 2.0           % Heading integral clamp [rad*s]
        integral_limit_u (1,1) double {mustBePositive} = 10.0            % Speed integral clamp [m]
        enableAntiWindup (1,1) logical = true                            % Anti-windup toggle
        debug (1,1) logical = false                                      % Debug logging flag
    end

    properties (Access = private)
        integralErrorPsi (1,1) double {mustBeFinite} = 0.0
        previousErrorPsi (1,1) double {mustBeFinite} = 0.0
        isFirstStepPsi (1,1) logical = true
        integralErrorU (1,1) double {mustBeFinite} = 0.0
        previousErrorU (1,1) double {mustBeFinite} = 0.0
        isFirstStepU (1,1) logical = true
    end

    methods
        function obj = ThrustThetaController(config)
            % ThrustThetaController Constructor.
            % Required fields: Kp_psi, Ki_psi, Kd_psi.
            % Optional fields: Kp_u, Ki_u, Kd_u, Fx_limit, tau_limit,
            %                  integral_limit_psi, integral_limit_u,
            %                  enableAntiWindup, debug.
            arguments
                config (1,1) struct
            end

            requiredFields = {'Kp_psi', 'Ki_psi', 'Kd_psi'};
            for i = 1:numel(requiredFields)
                if ~isfield(config, requiredFields{i})
                    error('PIDProject:Controller:MissingConfig', ...
                        'Config struct is missing required field: %s', requiredFields{i});
                end
            end

            obj.Kp_psi = ThrustThetaController.validateGain(config.Kp_psi, 'Kp_psi');
            obj.Ki_psi = ThrustThetaController.validateGain(config.Ki_psi, 'Ki_psi');
            obj.Kd_psi = ThrustThetaController.validateGain(config.Kd_psi, 'Kd_psi');

            if isfield(config, 'Kp_u'), obj.Kp_u = ThrustThetaController.validateGain(config.Kp_u, 'Kp_u'); end
            if isfield(config, 'Ki_u'), obj.Ki_u = ThrustThetaController.validateGain(config.Ki_u, 'Ki_u'); end
            if isfield(config, 'Kd_u'), obj.Kd_u = ThrustThetaController.validateGain(config.Kd_u, 'Kd_u'); end

            if isfield(config, 'Fx_limit')
                obj.Fx_limit = ThrustThetaController.validateLimit(config.Fx_limit, 'Fx_limit');
            end
            if isfield(config, 'tau_limit')
                obj.tau_limit = ThrustThetaController.validateLimit(config.tau_limit, 'tau_limit');
            end
            if isfield(config, 'integral_limit_psi')
                obj.integral_limit_psi = ThrustThetaController.validateLimit( ...
                    config.integral_limit_psi, 'integral_limit_psi');
            end
            if isfield(config, 'integral_limit_u')
                obj.integral_limit_u = ThrustThetaController.validateLimit( ...
                    config.integral_limit_u, 'integral_limit_u');
            end
            if isfield(config, 'enableAntiWindup')
                obj.enableAntiWindup = logical(config.enableAntiWindup);
            end
            if isfield(config, 'debug')
                obj.debug = logical(config.debug);
            end

            if obj.debug
                fprintf('[ThrustThetaController] Initialized: psi PID=[%.2f, %.2f, %.2f], antiWindup=%d\n', ...
                    obj.Kp_psi, obj.Ki_psi, obj.Kd_psi, obj.enableAntiWindup);
            end
        end

        function [wrenchCmd, diag] = compute(obj, state, T_cmd, theta_cmd, dt)
            % compute Maps state and (T_cmd [N], theta_cmd [rad]) to [F_x; tau_z].
            arguments
                obj
                state (6,1) double {mustBeFinite}
                T_cmd (1,1) double {mustBeFinite}
                theta_cmd (1,1) double {mustBeFinite}
                dt (1,1) double {mustBeFinite, mustBePositive}
            end

            psi = state(3);
            ePsi = ThrustThetaController.wrapAngleToPi(theta_cmd - psi);

            % Compute wrapped heading PID yaw torque with anti-windup
            [tauCmd, tauRaw, obj.integralErrorPsi, obj.previousErrorPsi, obj.isFirstStepPsi] = ...
                obj.pidAxisStep(ePsi, dt, obj.Kp_psi, obj.Ki_psi, obj.Kd_psi, ...
                obj.integral_limit_psi, obj.tau_limit, ...
                obj.integralErrorPsi, obj.previousErrorPsi, obj.isFirstStepPsi, true);

            % Clamp commanded longitudinal thrust
            FxCmd = min(max(T_cmd, -obj.Fx_limit), obj.Fx_limit);

            wrenchCmd = [FxCmd; tauCmd];
            diag = struct('e_psi', ePsi, 'Fx_cmd', FxCmd, 'tau_raw', tauRaw, 'tau_z_cmd', tauCmd);

            if obj.debug
                fprintf('[ThrustThetaController] e_psi=%.2f deg, Fx=%.2f N, tau_z=%.2f N*m\n', ...
                    rad2deg(ePsi), FxCmd, tauCmd);
            end
        end

        function [wrenchCmd, diag] = computeFromSpeed(obj, state, u_ref, theta_cmd, dt)
            % computeFromSpeed Maps state and (u_ref [m/s], theta_cmd [rad]) to [F_x; tau_z].
            arguments
                obj
                state (6,1) double {mustBeFinite}
                u_ref (1,1) double {mustBeFinite}
                theta_cmd (1,1) double {mustBeFinite}
                dt (1,1) double {mustBeFinite, mustBePositive}
            end

            u = state(4);
            psi = state(3);
            eU = u_ref - u;
            ePsi = ThrustThetaController.wrapAngleToPi(theta_cmd - psi);

            [FxCmd, FxRaw, obj.integralErrorU, obj.previousErrorU, obj.isFirstStepU] = ...
                obj.pidAxisStep(eU, dt, obj.Kp_u, obj.Ki_u, obj.Kd_u, ...
                obj.integral_limit_u, obj.Fx_limit, ...
                obj.integralErrorU, obj.previousErrorU, obj.isFirstStepU, false);

            [tauCmd, tauRaw, obj.integralErrorPsi, obj.previousErrorPsi, obj.isFirstStepPsi] = ...
                obj.pidAxisStep(ePsi, dt, obj.Kp_psi, obj.Ki_psi, obj.Kd_psi, ...
                obj.integral_limit_psi, obj.tau_limit, ...
                obj.integralErrorPsi, obj.previousErrorPsi, obj.isFirstStepPsi, true);

            wrenchCmd = [FxCmd; tauCmd];
            diag = struct('e_u', eU, 'e_psi', ePsi, 'Fx_raw', FxRaw, ...
                'Fx_cmd', FxCmd, 'tau_raw', tauRaw, 'tau_z_cmd', tauCmd);
        end

        function reset(obj)
            % reset Resets internal integral and derivative states for both axes.
            arguments
                obj
            end
            obj.integralErrorPsi = 0.0;
            obj.previousErrorPsi = 0.0;
            obj.isFirstStepPsi = true;
            obj.integralErrorU = 0.0;
            obj.previousErrorU = 0.0;
            obj.isFirstStepU = true;
        end

        function val = getHeadingIntegral(obj)
            % getHeadingIntegral Returns accumulated heading error integral [rad*s].
            arguments
                obj
            end
            val = obj.integralErrorPsi;
        end

        function val = getSpeedIntegral(obj)
            % getSpeedIntegral Returns accumulated surge speed error integral [m].
            arguments
                obj
            end
            val = obj.integralErrorU;
        end
    end

    methods (Static)
        function wrapped = wrapAngleToPi(angle)
            % wrapAngleToPi Wraps angle [rad] to [-pi, pi] without Mapping Toolbox.
            arguments
                angle double {mustBeFinite}
            end
            wrapped = atan2(sin(angle), cos(angle));
        end
    end

    methods (Access = private)
        function [uOut, uRaw, newInt, newPrev, newFirst] = pidAxisStep( ...
                obj, err, dt, Kp, Ki, Kd, intLim, outLim, prevInt, prevErr, isFirst, wrapDerivative)
            % Single-axis PID step with optional derivative wrapping and anti-windup.
            P = Kp * err;

            candInt = prevInt + err * dt;
            if obj.enableAntiWindup
                candInt = min(max(candInt, -intLim), intLim);
            end
            I = Ki * candInt;

            if isFirst
                D = 0.0;
                newFirst = false;
            else
                dErr = err - prevErr;
                if wrapDerivative
                    dErr = ThrustThetaController.wrapAngleToPi(dErr);
                end
                D = Kd * (dErr / dt);
                newFirst = false;
            end

            uRaw = P + I + D;
            uOut = min(max(uRaw, -outLim), outLim);

            if obj.enableAntiWindup && (uOut ~= uRaw) && (sign(err) == sign(uRaw))
                newInt = prevInt;
            else
                newInt = candInt;
            end
            newPrev = err;
        end
    end

    methods (Static, Access = private)
        function val = validateGain(raw, name)
            if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && isfinite(raw) && raw >= 0)
                error('PIDProject:Controller:InvalidValue', ...
                    'Gain %s must be a finite non-negative real scalar.', name);
            end
            val = double(raw);
        end

        function val = validateLimit(raw, name)
            if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && ~isnan(raw) && raw > 0)
                error('PIDProject:Controller:InvalidValue', ...
                    'Limit %s must be a positive real scalar (Inf allowed).', name);
            end
            val = double(raw);
        end
    end
end
