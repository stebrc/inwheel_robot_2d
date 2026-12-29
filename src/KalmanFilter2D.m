classdef KalmanFilter2D < handle
    % KalmanFilter2D Dead-reckoning Extended Kalman Filter for the 2D robot.
    %
    % Estimates x_hat = [x_hat; y_hat; psi_hat; u_hat; v_hat; r_hat] and its
    % 6x6 error covariance P using ONLY noisy strapdown IMU measurements
    % [a_x_meas; a_y_meas; omega_z_meas]. No GPS, position aid, or wheel
    % odometry update is applied, so the estimate naturally drifts because
    % IMU noise and biases are integrated without bound (Groves, 2013;
    % Maybeck, 1979; Farrell, 2008).
    %
    % Discrete-time prediction (forward Euler strapdown, step dt [s]):
    %
    %   x_hat(k+1) = x_hat(k) + dt * [
    %       u_hat*cos(psi_hat) - v_hat*sin(psi_hat)
    %       u_hat*sin(psi_hat) + v_hat*cos(psi_hat)
    %       omega_z_meas
    %       a_x_meas + v_hat*omega_z_meas
    %       a_y_meas - u_hat*omega_z_meas
    %       0                                      ]
    %
    % with psi_hat wrapped to [-pi, pi] via atan2(sin(psi), cos(psi)).
    % The analytical Jacobian is F = I_6 + dt * A, where
    %
    %   A = [ 0 0 -(u*s + v*c)       c  -s  0
    %         0 0  (u*c - v*s)       s   c  0
    %         0 0       0            0   0  0
    %         0 0       0            0   w  0
    %         0 0       0           -w   0  0
    %         0 0       0            0   0  0 ]
    %
    % with c = cos(psi_hat), s = sin(psi_hat), w = omega_z_meas.
    % Covariance prediction: P = F*P*F' + Q (6x6 Q), or
    % P = F*P*F' + G*Q_imu*G' when Q is supplied as a 3x3 IMU input
    % covariance. An optional Joseph-form gyro update on r (H = [0 0 0 0 0 1])
    % is supported via config.R_gyro. When beacon-aided localization is
    % enabled, updatePosition(z_pos, R_pos) applies a global 2D position
    % update with measurement model H = [I_2, zeros(2,4)], where R_pos is
    % the geometry-dependent covariance supplied by MultilaterationEstimator
    % (not a hardcoded constant).
    %
    % References:
    %   Groves, P. D. (2013). Principles of GNSS, Inertial, and Multisensor
    %       Integrated Navigation Systems (2nd ed.). Artech House.
    %   Maybeck, P. S. (1979). Stochastic Models, Estimation, and Control,
    %       Vol. 1. Academic Press.
    %   Farrell, J. A. (2008). Aided Navigation: GPS with High Rate Sensors.
    %       McGraw-Hill.

    properties (SetAccess = private)
        x_hat (6,1) double {mustBeFinite} = zeros(6, 1)
        P (6,6) double {mustBeFinite} = eye(6)
        Q double {mustBeFinite} = 1e-4 * eye(6)
        R_gyro (1,1) double {mustBeFinite, mustBeNonnegative} = 1e-4
        enabled (1,1) logical = true
        debug (1,1) logical = false
    end

    properties (Access = private)
        x0_hat (6,1) double {mustBeFinite} = zeros(6, 1)
        P0 (6,6) double {mustBeFinite} = eye(6)
        I6 (6,6) double {mustBeFinite} = eye(6)
        useGyroUpdate (1,1) logical = false
        qIsImuMapped (1,1) logical = false
    end

    methods
        function obj = KalmanFilter2D(config)
            % KalmanFilter2D Constructor.
            % Required fields: x0_hat (6x1), P0 (6x6 SPD), Q (6x6 PSD or
            %                  3x3 IMU-mapped PSD).
            % Optional fields: R_gyro (positive scalar, or NaN/Inf to
            %                  disable the gyro update), enabled (logical),
            %                  debug (logical).
            arguments
                config (1,1) struct
            end

            requiredFields = {'x0_hat', 'P0', 'Q'};
            for i = 1:numel(requiredFields)
                if ~isfield(config, requiredFields{i})
                    error('PIDProject:EKF:MissingConfig', ...
                        'Config struct is missing required field: %s', requiredFields{i});
                end
            end

            if ~(isnumeric(config.x0_hat) && isreal(config.x0_hat) && ...
                    isequal(size(config.x0_hat), [6, 1]) && all(isfinite(config.x0_hat)))
                error('PIDProject:EKF:InvalidDimension', ...
                    'x0_hat must be a finite real 6x1 column vector.');
            end

            if ~(isnumeric(config.P0) && isreal(config.P0) && ...
                    isequal(size(config.P0), [6, 6]) && all(isfinite(config.P0(:))))
                error('PIDProject:EKF:InvalidDimension', ...
                    'P0 must be a finite real 6x6 matrix.');
            end
            KalmanFilter2D.validateCovariance(config.P0, 'P0', true);

            qRaw = config.Q;
            if ~(isnumeric(qRaw) && isreal(qRaw) && all(isfinite(qRaw(:))))
                error('PIDProject:EKF:InvalidCovariance', ...
                    'Q must be a finite real covariance matrix.');
            end
            if isequal(size(qRaw), [6, 6])
                KalmanFilter2D.validateCovariance(qRaw, 'Q', false);
                qIsImu = false;
            elseif isequal(size(qRaw), [3, 3])
                KalmanFilter2D.validateCovariance(qRaw, 'Q', false);
                qIsImu = true;
            else
                error('PIDProject:EKF:InvalidDimension', ...
                    'Q must be a 6x6 state covariance or a 3x3 IMU input covariance.');
            end

            if isfield(config, 'R_gyro')
                rGyro = config.R_gyro;
                if ~(isnumeric(rGyro) && isreal(rGyro) && isscalar(rGyro))
                    error('PIDProject:EKF:InvalidParameter', ...
                        'R_gyro must be a real scalar variance [rad^2/s^2].');
                end
                if isnan(rGyro) || isinf(rGyro)
                    useGyro = false;
                    obj.R_gyro = 1e-4;
                elseif rGyro > 0
                    useGyro = true;
                    obj.R_gyro = double(rGyro);
                else
                    error('PIDProject:EKF:InvalidParameter', ...
                        'R_gyro must be positive (or NaN/Inf to disable).');
                end
            else
                useGyro = false;
            end

            if isfield(config, 'enabled')
                obj.enabled = logical(config.enabled);
            end
            if isfield(config, 'debug')
                obj.debug = logical(config.debug);
            end

            obj.x0_hat = double(config.x0_hat);
            obj.P0 = double(config.P0);
            obj.x_hat = obj.x0_hat;
            obj.P = obj.P0;
            obj.Q = double(qRaw);
            obj.qIsImuMapped = qIsImu;
            obj.useGyroUpdate = useGyro;

            if obj.debug
                fprintf(['[KalmanFilter2D] Initialized: Q=%dx%d, ', ...
                    'R_gyro=%.3e, gyroUpdate=%d, enabled=%d\n'], ...
                    size(obj.Q, 1), size(obj.Q, 2), obj.R_gyro, ...
                    obj.useGyroUpdate, obj.enabled);
            end
        end

        function predict(obj, aMeas, omegaMeas, dt)
            % predict Propagates x_hat and P with noisy strapdown IMU inputs.
            %   aMeas     (2x1) measured body acceleration [m/s^2]
            %   omegaMeas (1x1) measured yaw rate [rad/s]
            %   dt        (1x1) positive time step [s]
            arguments
                obj
                aMeas double {mustBeReal, mustBeFinite}
                omegaMeas double {mustBeReal, mustBeFinite}
                dt (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
            end

            if ~isequal(size(aMeas), [2, 1])
                error('PIDProject:EKF:InvalidDimension', ...
                    'aMeas must be a 2x1 column vector [a_x; a_y] [m/s^2].');
            end
            if ~isscalar(omegaMeas)
                error('PIDProject:EKF:InvalidDimension', ...
                    'omegaMeas must be a scalar yaw rate [rad/s].');
            end

            x = obj.x_hat;
            psi = x(3);
            u = x(4);
            v = x(5);
            ax = double(aMeas(1));
            ay = double(aMeas(2));
            w = double(omegaMeas);
            c = cos(psi);
            s = sin(psi);

            % Strapdown state prediction (Euler)
            xNext = zeros(6, 1);
            xNext(1) = x(1) + dt * (u * c - v * s);
            xNext(2) = x(2) + dt * (u * s + v * c);
            xNext(3) = KalmanFilter2D.wrapAngleToPi(psi + dt * w);
            xNext(4) = u + dt * (ax + v * w);
            xNext(5) = v + dt * (ay - u * w);
            xNext(6) = x(6);

            % Analytical state-transition Jacobian F = I + dt * A
            F = eye(6);
            F(1,3) = dt * (-u * s - v * c);
            F(1,4) = dt * c;
            F(1,5) = -dt * s;
            F(2,3) = dt * (u * c - v * s);
            F(2,4) = dt * s;
            F(2,5) = dt * c;
            F(4,5) = dt * w;
            F(5,4) = -dt * w;

            % Covariance prediction
            Ppred = F * obj.P * F' + obj.processNoise(dt, u, v);
            Ppred = 0.5 * (Ppred + Ppred');

            if any(~isfinite(xNext)) || any(~isfinite(Ppred(:)))
                error('PIDProject:EKF:NumericalDivergence', ...
                    'Kalman filter prediction produced non-finite values.');
            end

            obj.x_hat = xNext;
            obj.P = Ppred;

            if obj.debug
                fprintf('[KalmanFilter2D] predict: x_hat=[%.3f m, %.3f m, %.2f deg], trace(P)=%.4f\n', ...
                    obj.x_hat(1), obj.x_hat(2), rad2deg(obj.x_hat(3)), trace(obj.P));
            end
        end

        function updateGyro(obj, omegaMeas)
            % updateGyro Optional Joseph-form scalar gyro update on r.
            % Measurement model: z = H*x + v, H = [0 0 0 0 0 1], R = R_gyro.
            arguments
                obj
                omegaMeas double {mustBeReal, mustBeFinite}
            end

            if ~isscalar(omegaMeas)
                error('PIDProject:EKF:InvalidDimension', ...
                    'omegaMeas must be a scalar yaw rate [rad/s].');
            end
            if ~obj.useGyroUpdate
                return;
            end

            H = [0.0, 0.0, 0.0, 0.0, 0.0, 1.0];
            R = obj.R_gyro;
            innovation = double(omegaMeas) - obj.x_hat(6);
            S = H * obj.P * H' + R;
            K = (obj.P * H') / S;

            xNew = obj.x_hat + K * innovation;
            xNew(3) = KalmanFilter2D.wrapAngleToPi(xNew(3));

            % Joseph-form covariance update preserves symmetry and PSD
            IKH = obj.I6 - K * H;
            PNew = IKH * obj.P * IKH' + K * R * K';
            PNew = 0.5 * (PNew + PNew');

            if any(~isfinite(xNew)) || any(~isfinite(PNew(:)))
                error('PIDProject:EKF:NumericalDivergence', ...
                    'Kalman filter gyro update produced non-finite values.');
            end

            obj.x_hat = xNew;
            obj.P = PNew;

            if obj.debug
                fprintf('[KalmanFilter2D] updateGyro: y=%.4f rad/s, r_hat=%.4f rad/s\n', ...
                    innovation, obj.x_hat(6));
            end
        end

        function updatePosition(obj, zPos, RPos)
            % updatePosition Global 2D position update with Joseph covariance form.
            % Measurement model: z_pos = H*x + v, H = [I_2, zeros(2,4)],
            % R_pos = measurement covariance from multilateration (2x2 PSD).
            arguments
                obj
                zPos double {mustBeReal, mustBeFinite}
                RPos double {mustBeReal, mustBeFinite}
            end

            if ~isequal(size(zPos), [2, 1])
                error('PIDProject:EKF:InvalidDimension', ...
                    'zPos must be a 2x1 column vector [x; y] [m].');
            end
            if ~isequal(size(RPos), [2, 2])
                error('PIDProject:EKF:InvalidDimension', ...
                    'RPos must be a 2x2 symmetric positive semi-definite covariance [m^2].');
            end
            KalmanFilter2D.validateCovariance(RPos, 'RPos', false);

            H = [1.0, 0.0, 0.0, 0.0, 0.0, 0.0; ...
                 0.0, 1.0, 0.0, 0.0, 0.0, 0.0];
            R = double(RPos);
            innovation = zPos - H * obj.x_hat;
            S = H * obj.P * H' + R;
            S = 0.5 * (S + S');

            if rcond(S) > 1e-14
                K = (obj.P * H') / S;
            else
                K = (obj.P * H') * pinv(S);
            end

            xNew = obj.x_hat + K * innovation;
            xNew(3) = KalmanFilter2D.wrapAngleToPi(xNew(3));

            % Joseph-form covariance update preserves symmetry and PSD
            IKH = obj.I6 - K * H;
            PNew = IKH * obj.P * IKH' + K * R * K';
            PNew = 0.5 * (PNew + PNew');

            if any(~isfinite(xNew)) || any(~isfinite(PNew(:)))
                error('PIDProject:EKF:NumericalDivergence', ...
                    'Kalman filter position update produced non-finite values.');
            end

            obj.x_hat = xNew;
            obj.P = PNew;

            if obj.debug
                fprintf(['[KalmanFilter2D] updatePosition: y=[%.4f; %.4f] m, ', ...
                    'x_hat=[%.3f; %.3f] m, trace(P)=%.4f\n'], ...
                    innovation(1), innovation(2), obj.x_hat(1), obj.x_hat(2), ...
                    trace(obj.P));
            end
        end

        function step(obj, aMeas, omegaMeas, dt)
            % step Runs prediction followed by the optional gyro update.
            arguments
                obj
                aMeas double {mustBeReal, mustBeFinite}
                omegaMeas double {mustBeReal, mustBeFinite}
                dt (1,1) double {mustBeReal, mustBeFinite, mustBePositive}
            end
            obj.predict(aMeas, omegaMeas, dt);
            obj.updateGyro(omegaMeas);
        end

        function reset(obj)
            % reset Restores x_hat and P to the configured initial values.
            arguments
                obj
            end
            obj.x_hat = obj.x0_hat;
            obj.P = obj.P0;
        end
    end

    methods (Static)
        function wrapped = wrapAngleToPi(angle)
            % wrapAngleToPi Wraps angle [rad] to [-pi, pi] without toolboxes.
            arguments
                angle double {mustBeFinite}
            end
            wrapped = atan2(sin(angle), cos(angle));
        end
    end

    methods (Access = private)
        function Qadd = processNoise(obj, dt, u, v)
            if obj.qIsImuMapped
                % Explicit input-to-state noise mapping for [a_x; a_y; omega_z]
                G = zeros(6, 3);
                G(3,3) = dt;
                G(4,1) = dt;
                G(4,3) = dt * v;
                G(5,2) = dt;
                G(5,3) = -dt * u;
                Qadd = G * obj.Q * G';
            else
                Qadd = obj.Q;
            end
        end
    end

    methods (Static, Access = private)
        function validateCovariance(M, name, requirePD)
            M = double(M);
            tol = 1e-8 * max(1.0, norm(M, 'fro'));
            if norm(M - M', 'fro') > tol
                error('PIDProject:EKF:InvalidCovariance', ...
                    '%s must be a symmetric matrix.', name);
            end
            eigVals = eig(0.5 * (M + M'));
            if requirePD
                if any(eigVals <= 0)
                    error('PIDProject:EKF:InvalidCovariance', ...
                        '%s must be positive definite.', name);
                end
            else
                if any(eigVals < -tol)
                    error('PIDProject:EKF:InvalidCovariance', ...
                        '%s must be positive semi-definite.', name);
                end
            end
        end
    end
end
