classdef IMUSensor2D < handle
    % IMUSensor2D Noisy 2D strapdown IMU sensor model.
    %
    % Samples the true body-frame linear accelerations and yaw rate from the
    % planar rigid-body state derivative x_dot = [x_dot; y_dot; psi_dot;
    % u_dot; v_dot; r_dot] and true state x = [x; y; psi; u; v; r]:
    %
    %   a_x_true = u_dot - v * r        (body-frame surge specific force) [m/s^2]
    %   a_y_true = v_dot + u * r        (body-frame sway specific force)  [m/s^2]
    %   omega_z_true = r                (body-frame yaw rate)             [rad/s]
    %
    % Measurement model with zero-mean Gaussian white noise and optional
    % constant biases (Groves, 2013; Farrell, 2008):
    %
    %   a_meas     = [a_x_true; a_y_true] + accel_bias + accel_noise
    %   omega_meas = omega_z_true + gyro_bias + gyro_noise
    %
    % Noise is generated from a private, explicitly seeded Mersenne Twister
    % stream so repeated runs are reproducible and global RNG state is never
    % modified.
    %
    % References:
    %   Groves, P. D. (2013). Principles of GNSS, Inertial, and Multisensor
    %       Integrated Navigation Systems (2nd ed.). Artech House.
    %   Farrell, J. A. (2008). Aided Navigation: GPS with High Rate Sensors.
    %       McGraw-Hill.
    %   Fossen, T. I. (2021). Handbook of Marine Craft Hydrodynamics and
    %       Motion Control (2nd ed.). Wiley.

    properties (SetAccess = private)
        accel_noise_std (1,1) double {mustBeFinite, mustBeNonnegative} = 0.15
        gyro_noise_std (1,1) double {mustBeFinite, mustBeNonnegative} = 0.01
        accel_bias (2,1) double {mustBeFinite} = [0.02; -0.015] % [m/s^2]
        gyro_bias (1,1) double {mustBeFinite} = 0.002          % [rad/s]
        seed (1,1) double {mustBeFinite, mustBeInteger, mustBeNonnegative} = 42
        debug (1,1) logical = false
    end

    properties (Access = private)
        stream = RandStream('mt19937ar', 'Seed', 42);
    end

    methods
        function obj = IMUSensor2D(config)
            % IMUSensor2D Constructor.
            % Required fields: accel_noise_std [m/s^2], gyro_noise_std [rad/s],
            %                  accel_bias (2x1) [m/s^2], gyro_bias [rad/s],
            %                  seed (integer).
            % Optional fields: debug (logical).
            arguments
                config (1,1) struct
            end

            requiredFields = {'accel_noise_std', 'gyro_noise_std', ...
                'accel_bias', 'gyro_bias', 'seed'};
            for i = 1:numel(requiredFields)
                if ~isfield(config, requiredFields{i})
                    error('PIDProject:IMU:MissingConfig', ...
                        'Config struct is missing required field: %s', requiredFields{i});
                end
            end

            obj.accel_noise_std = IMUSensor2D.validateNonnegativeScalar( ...
                config.accel_noise_std, 'accel_noise_std');
            obj.gyro_noise_std = IMUSensor2D.validateNonnegativeScalar( ...
                config.gyro_noise_std, 'gyro_noise_std');

            if ~(isnumeric(config.accel_bias) && isreal(config.accel_bias) && ...
                    isequal(size(config.accel_bias), [2, 1]) && ...
                    all(isfinite(config.accel_bias)))
                error('PIDProject:IMU:InvalidDimension', ...
                    'accel_bias must be a finite real 2x1 column vector [m/s^2].');
            end
            if ~(isnumeric(config.gyro_bias) && isreal(config.gyro_bias) && ...
                    isscalar(config.gyro_bias) && isfinite(config.gyro_bias))
                error('PIDProject:IMU:InvalidDimension', ...
                    'gyro_bias must be a finite real scalar [rad/s].');
            end

            seed = config.seed;
            if ~(isnumeric(seed) && isreal(seed) && isscalar(seed) && ...
                    isfinite(seed) && seed >= 0 && seed == fix(seed))
                error('PIDProject:IMU:InvalidParameter', ...
                    'seed must be a finite non-negative integer.');
            end

            obj.accel_bias = double(config.accel_bias);
            obj.gyro_bias = double(config.gyro_bias);
            obj.seed = double(seed);

            if isfield(config, 'debug')
                obj.debug = logical(config.debug);
            end

            obj.stream = RandStream('mt19937ar', 'Seed', obj.seed);

            if obj.debug
                fprintf(['[IMUSensor2D] Initialized: sigma_a=%.4f m/s^2, ', ...
                    'sigma_g=%.4f rad/s, b_a=[%.4f; %.4f] m/s^2, b_g=%.4f rad/s, seed=%d\n'], ...
                    obj.accel_noise_std, obj.gyro_noise_std, ...
                    obj.accel_bias(1), obj.accel_bias(2), obj.gyro_bias, obj.seed);
            end
        end

        function meas = measure(obj, xDot, state)
            % measure Samples a noisy IMU measurement from plant dynamics.
            % Inputs:
            %   xDot  (6x1) continuous-time state derivative [units/s]
            %   state (6x1) true robot state [x; y; psi; u; v; r]
            % Output struct fields:
            %   accel (2x1) [a_x_meas; a_y_meas] [m/s^2]
            %   omega_z (1x1) measured yaw rate [rad/s]
            %   a_x, a_y, gyro (scalar aliases)
            %   a_x_true, a_y_true, omega_z_true (noise-free values)
            arguments
                obj
                xDot double {mustBeReal, mustBeFinite}
                state double {mustBeReal, mustBeFinite}
            end

            if ~isequal(size(xDot), [6, 1])
                error('PIDProject:IMU:InvalidDimension', ...
                    'State derivative xDot must be a 6x1 column vector.');
            end
            if ~isequal(size(state), [6, 1])
                error('PIDProject:IMU:InvalidDimension', ...
                    'State vector must be a 6x1 column vector [x; y; psi; u; v; r].');
            end

            u = state(4);
            v = state(5);
            r = state(6);

            % True body-frame specific force and yaw rate (Fossen, 2021)
            aXTrue = xDot(4) - v * r;
            aYTrue = xDot(5) + u * r;
            omegaTrue = r;

            accelNoise = obj.accel_noise_std * randn(obj.stream, 2, 1);
            gyroNoise = obj.gyro_noise_std * randn(obj.stream, 1, 1);

            accelMeas = [aXTrue; aYTrue] + obj.accel_bias + accelNoise;
            omegaMeas = omegaTrue + obj.gyro_bias + gyroNoise;

            meas = struct( ...
                'accel', accelMeas, ...
                'omega_z', omegaMeas, ...
                'a_x', accelMeas(1), ...
                'a_y', accelMeas(2), ...
                'gyro', omegaMeas, ...
                'a_x_true', aXTrue, ...
                'a_y_true', aYTrue, ...
                'omega_z_true', omegaTrue);

            if obj.debug
                fprintf('[IMUSensor2D] a=[%.4f; %.4f] m/s^2, omega_z=%.4f rad/s\n', ...
                    accelMeas(1), accelMeas(2), omegaMeas);
            end
        end

        function reset(obj)
            % reset Re-seeds the private RNG stream for reproducible runs.
            arguments
                obj
            end
            obj.stream = RandStream('mt19937ar', 'Seed', obj.seed);
        end

        function cov = getNoiseCovariance(obj)
            % getNoiseCovariance Returns scalar/2x2 noise covariance struct.
            arguments
                obj
            end
            cov = struct( ...
                'accel', (obj.accel_noise_std^2) * eye(2), ...
                'gyro', obj.gyro_noise_std^2);
        end
    end

    methods (Static, Access = private)
        function val = validateNonnegativeScalar(raw, name)
            if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && isfinite(raw) && raw >= 0)
                error('PIDProject:IMU:InvalidParameter', ...
                    'Parameter %s must be a finite non-negative real scalar.', name);
            end
            val = double(raw);
        end
    end
end
