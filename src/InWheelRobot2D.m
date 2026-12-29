classdef InWheelRobot2D < handle
    % InWheelRobot2D Planar 2D differential-drive robot with in-wheel motors.
    %
    % Right-handed coordinate convention (X forward, Y left, Z up, yaw CCW):
    %   State vector: state = [x; y; psi; u; v; r]
    %     x, y [m]    - Inertial position
    %     psi  [rad]  - Heading angle (positive CCW)
    %     u    [m/s]  - Body-frame surge velocity (forward)
    %     v    [m/s]  - Body-frame sway velocity (left)
    %     r    [rad/s]- Body-frame yaw rate (positive CCW)
    %
    % Equations of motion:
    %   x_dot   = u*cos(psi) - v*sin(psi)
    %   y_dot   = u*sin(psi) + v*cos(psi)
    %   psi_dot = r
    %   m * (u_dot - v*r) = (F_L + F_R) - c_u * u
    %   m * (v_dot + u*r) = -c_v * v
    %   I_z * r_dot       = (L/2) * (F_R - F_L) - c_r * r
    %
    % Integrated via classical 4th-order Runge-Kutta (RK4) for high accuracy
    % on coupled Coriolis and trigonometric kinematics.
    %
    % References:
    %   Fossen, T. I. (2011). Handbook of Marine Craft Hydrodynamics and
    %       Motion Control. Wiley.
    %   Siegwart, R., Nourbakhsh, I. R., & Scaramuzza, D. (2011).
    %       Introduction to Autonomous Mobile Robots (2nd ed.). MIT Press.

    properties (SetAccess = private)
        m (1,1) double {mustBeFinite, mustBePositive} = 15.0    % Mass [kg]
        I_z (1,1) double {mustBeFinite, mustBePositive} = 0.75  % Yaw inertia [kg*m^2]
        L (1,1) double {mustBeFinite, mustBePositive} = 0.50    % Track width [m]
        c_u (1,1) double {mustBeFinite, mustBeNonnegative} = 4.0  % Surge damping [N*s/m]
        c_v (1,1) double {mustBeFinite, mustBeNonnegative} = 375.0 % Sway damping [N*s/m]
        c_r (1,1) double {mustBeFinite, mustBeNonnegative} = 1.5  % Yaw damping [N*m*s/rad]
        debug (1,1) logical = false                             % Debug logging flag
    end

    properties (Access = public)
        state (6,1) double {mustBeFinite} = zeros(6, 1) % [x; y; psi; u; v; r]
    end

    methods
        function obj = InWheelRobot2D(config)
            % InWheelRobot2D Constructor.
            % Required fields: m, I_z, L, c_u, c_v, c_r.
            % Optional fields: x0 (6x1 initial state), debug (logical).
            arguments
                config (1,1) struct
            end

            requiredFields = {'m', 'I_z', 'L', 'c_u', 'c_v', 'c_r'};
            for i = 1:numel(requiredFields)
                if ~isfield(config, requiredFields{i})
                    error('PIDProject:Robot2D:MissingConfig', ...
                        'Config struct is missing required field: %s', requiredFields{i});
                end
            end

            obj.m = InWheelRobot2D.validatePositiveScalar(config.m, 'm');
            obj.I_z = InWheelRobot2D.validatePositiveScalar(config.I_z, 'I_z');
            obj.L = InWheelRobot2D.validatePositiveScalar(config.L, 'L');
            obj.c_u = InWheelRobot2D.validateNonnegativeScalar(config.c_u, 'c_u');
            obj.c_v = InWheelRobot2D.validateNonnegativeScalar(config.c_v, 'c_v');
            obj.c_r = InWheelRobot2D.validateNonnegativeScalar(config.c_r, 'c_r');

            if isfield(config, 'x0')
                if ~(isnumeric(config.x0) && isreal(config.x0) && ...
                        isequal(size(config.x0), [6, 1]) && all(isfinite(config.x0)))
                    error('PIDProject:Robot2D:InvalidDimension', ...
                        'Initial state x0 must be a finite real 6x1 column vector.');
                end
                obj.state = double(config.x0);
            end

            if isfield(config, 'debug')
                obj.debug = logical(config.debug);
            end

            if obj.debug
                fprintf('[InWheelRobot2D] Initialized: m=%.2f kg, I_z=%.3f kg*m^2, L=%.3f m\n', ...
                    obj.m, obj.I_z, obj.L);
            end
        end

        function xDot = dynamics(obj, state, wheelThrusts)
            % dynamics Evaluates continuous-time state derivative x_dot.
            arguments
                obj
                state double {mustBeReal, mustBeFinite}
                wheelThrusts double {mustBeReal, mustBeFinite}
            end

            if ~isequal(size(state), [6, 1])
                error('PIDProject:Robot2D:InvalidDimension', ...
                    'State vector must be a 6x1 column vector [x; y; psi; u; v; r].');
            end
            if ~isequal(size(wheelThrusts), [2, 1])
                error('PIDProject:Robot2D:InvalidDimension', ...
                    'Wheel thrusts must be a 2x1 column vector [F_L; F_R].');
            end

            psi = state(3);
            u = state(4);
            v = state(5);
            r = state(6);

            F_L = wheelThrusts(1);
            F_R = wheelThrusts(2);

            cPsi = cos(psi);
            sPsi = sin(psi);

            % Inertial kinematics
            xDotPos = u * cPsi - v * sPsi;
            yDotPos = u * sPsi + v * cPsi;
            psiDot = r;

            % Body-frame rigid-body kinetics
            F_x = F_L + F_R;
            tau_z = 0.5 * obj.L * (F_R - F_L);

            uDot = v * r + (F_x - obj.c_u * u) / obj.m;
            vDot = -u * r - (obj.c_v * v) / obj.m;
            rDot = (tau_z - obj.c_r * r) / obj.I_z;

            xDot = [xDotPos; yDotPos; psiDot; uDot; vDot; rDot];
        end

        function step(obj, wheelThrusts, dt)
            % step Advances robot state by dt [s] using classical RK4 integration.
            arguments
                obj
                wheelThrusts double {mustBeReal, mustBeFinite}
                dt (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
            end

            if ~isequal(size(wheelThrusts), [2, 1])
                error('PIDProject:Robot2D:InvalidDimension', ...
                    'Wheel thrusts must be a 2x1 column vector [F_L; F_R].');
            end

            s = obj.state;
            k1 = obj.dynamics(s, wheelThrusts);
            k2 = obj.dynamics(s + 0.5 * dt * k1, wheelThrusts);
            k3 = obj.dynamics(s + 0.5 * dt * k2, wheelThrusts);
            k4 = obj.dynamics(s + dt * k3, wheelThrusts);

            nextState = s + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4);
            if any(~isfinite(nextState))
                error('PIDProject:Robot2D:NumericalDivergence', ...
                    'State integration produced non-finite values.');
            end
            obj.state = nextState;

            if obj.debug
                fprintf('[InWheelRobot2D] F=[%.2f; %.2f] N -> x=%.3f y=%.3f psi=%.2f deg u=%.2f v=%.2f r=%.2f\n', ...
                    wheelThrusts(1), wheelThrusts(2), s(1), s(2), rad2deg(s(3)), ...
                    s(4), s(5), s(6));
            end
        end

        function reset(obj, x0)
            % reset Resets the 6x1 robot state vector.
            arguments
                obj
                x0 (6,1) double {mustBeFinite} = zeros(6, 1)
            end

            obj.state = x0;
        end

        function energy = computeKineticEnergy(obj)
            % computeKineticEnergy Computes kinetic energy components [J].
            % Returns struct with fields: translational, rotational, total.
            arguments
                obj
            end

            u = obj.state(4);
            v = obj.state(5);
            r = obj.state(6);

            translational = 0.5 * obj.m * (u^2 + v^2);
            rotational = 0.5 * obj.I_z * r^2;
            energy = struct( ...
                'translational', translational, ...
                'rotational', rotational, ...
                'total', translational + rotational);
        end
    end

    methods (Static, Access = private)
        function val = validatePositiveScalar(raw, name)
            if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && isfinite(raw) && raw > 0)
                error('PIDProject:Robot2D:InvalidParameter', ...
                    'Parameter %s must be a finite positive real scalar.', name);
            end
            val = double(raw);
        end

        function val = validateNonnegativeScalar(raw, name)
            if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && isfinite(raw) && raw >= 0)
                error('PIDProject:Robot2D:InvalidParameter', ...
                    'Parameter %s must be a finite non-negative real scalar.', name);
            end
            val = double(raw);
        end
    end
end
