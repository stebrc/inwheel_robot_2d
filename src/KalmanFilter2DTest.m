classdef KalmanFilter2DTest < matlab.unittest.TestCase
    % KalmanFilter2DTest Unit tests for the 6-state 2D EKF.
    % Covers zero-noise trajectory tracking, dead-reckoning divergence with
    % covariance growth, symmetry/PSD invariants, heading wrapping, Joseph-form
    % global position updates, closed-loop estimated-state feedback, and
    % validation errors.

    properties
        Config struct = struct()
    end

    methods (TestMethodSetup)
        function setupConfig(testCase)
            testCase.Config = struct( ...
                'x0_hat', zeros(6, 1), ...
                'P0', diag([1e-4, 1e-4, 1e-5, 1e-4, 1e-4, 1e-5]), ...
                'Q', diag([1e-9, 1e-9, 1e-8, 1e-6, 1e-6, 1e-4]), ...
                'R_gyro', 1e-4, ...
                'enabled', true, ...
                'debug', false);
        end
    end

    methods (Test)
        function testZeroNoiseEKFMatchesGroundTruth(testCase)
            robotCfg = struct( ...
                'm', 15.0, ...
                'I_z', 0.75, ...
                'L', 0.50, ...
                'c_u', 4.0, ...
                'c_v', 375.0, ...
                'c_r', 1.5, ...
                'x0', [0.0; 0.0; 0.3; 1.0; -0.2; 0.5], ...
                'debug', false);
            robot = InWheelRobot2D(robotCfg);

            imuCfg = struct( ...
                'accel_noise_std', 0.0, ...
                'gyro_noise_std', 0.0, ...
                'accel_bias', [0.0; 0.0], ...
                'gyro_bias', 0.0, ...
                'seed', 1, ...
                'debug', false);
            imu = IMUSensor2D(imuCfg);

            ekfCfg = testCase.Config;
            ekfCfg.x0_hat = robot.state;
            ekfCfg.R_gyro = 1e-8;
            ekf = KalmanFilter2D(ekfCfg);

            dt = 0.002;
            wheelThrusts = [20.0; 8.0];
            maxPosErr = 0.0;
            maxVelErr = 0.0;

            for k = 1:500 % 1.0 s short-run consistency check
                xDot = robot.dynamics(robot.state, wheelThrusts);
                meas = imu.measure(xDot, robot.state);
                ekf.step(meas.accel, meas.omega_z, dt);
                robot.step(wheelThrusts, dt);

                e = robot.state - ekf.x_hat;
                e(3) = KalmanFilter2D.wrapAngleToPi(e(3));
                maxPosErr = max(maxPosErr, hypot(e(1), e(2)));
                maxVelErr = max(maxVelErr, hypot(e(4), e(5)));
            end

            testCase.verifyLessThan(maxPosErr, 0.03);
            testCase.verifyLessThan(maxVelErr, 0.03);
            testCase.verifyLessThan(abs(e(3)), deg2rad(1.0));
            testCase.verifyTrue(all(isfinite(ekf.x_hat)));
            testCase.verifyTrue(all(isfinite(ekf.P(:))));
        end

        function testDeadReckoningDivergenceAndCovarianceGrowth(testCase)
            imuCfg = struct( ...
                'accel_noise_std', 0.15, ...
                'gyro_noise_std', 0.01, ...
                'accel_bias', [0.02; -0.015], ...
                'gyro_bias', 0.002, ...
                'seed', 42, ...
                'debug', false);
            imu = IMUSensor2D(imuCfg);

            robotCfg = struct( ...
                'm', 15.0, ...
                'I_z', 0.75, ...
                'L', 0.50, ...
                'c_u', 4.0, ...
                'c_v', 375.0, ...
                'c_r', 1.5, ...
                'x0', zeros(6, 1), ...
                'debug', false);
            robot = InWheelRobot2D(robotCfg);

            ekf = KalmanFilter2D(testCase.Config);
            dt = 0.005;
            nSteps = 600;
            wheelThrusts = [25.0; 18.0];

            drift = zeros(nSteps, 1);
            traceP = zeros(nSteps, 1);
            maxAsym = 0.0;
            minEig = Inf;

            for k = 1:nSteps
                xDot = robot.dynamics(robot.state, wheelThrusts);
                meas = imu.measure(xDot, robot.state);
                ekf.step(meas.accel, meas.omega_z, dt);
                robot.step(wheelThrusts, dt);

                e = robot.state - ekf.x_hat;
                e(3) = KalmanFilter2D.wrapAngleToPi(e(3));
                drift(k) = hypot(e(1), e(2));
                traceP(k) = trace(ekf.P);

                if mod(k, 25) == 0 || k == 1
                    maxAsym = max(maxAsym, norm(ekf.P - ekf.P', 'fro'));
                    eigVals = eig(0.5 * (ekf.P + ekf.P'));
                    minEig = min(minEig, min(eigVals));
                end
            end

            % Dead-reckoning position drift grows without position aiding
            third = round(nSteps / 3);
            testCase.verifyGreaterThan(mean(drift(end-third+1:end)), ...
                mean(drift(1:third)));
            testCase.verifyGreaterThan(drift(end), 0.02);

            % Covariance trace grows monotonically under IMU-driven prediction
            dTrace = diff(traceP);
            testCase.verifyGreaterThanOrEqual(min(dTrace), -1e-12);
            testCase.verifyGreaterThan(traceP(end), traceP(1));

            % Covariance remains symmetric and positive semi-definite
            testCase.verifyLessThan(maxAsym, 1e-10);
            testCase.verifyGreaterThanOrEqual(minEig, -1e-10);
        end

        function testHeadingWrapAndGyroUpdate(testCase)
            cfg = testCase.Config;
            cfg.x0_hat = [0.0; 0.0; pi - 0.05; 1.0; 0.0; 0.0];
            cfg.R_gyro = 1e-4;
            ekf = KalmanFilter2D(cfg);

            for k = 1:100
                ekf.step([0.0; 0.0], 0.5, 0.01);
                testCase.verifyGreaterThanOrEqual(ekf.x_hat(3), -pi - 1e-12);
                testCase.verifyLessThanOrEqual(ekf.x_hat(3), pi + 1e-12);
            end
            testCase.verifyGreaterThan(ekf.x_hat(6), 0.4);
            testCase.verifyTrue(all(isfinite(ekf.P(:))));
        end

        function testClosedLoopEstimatedStateFeedback(testCase)
            config = init_robot_params();
            config.debug = false;
            config.terminal.plot = false;
            config.sim.t_end = 2.0;
            config.ekf.enabled = true;
            config.beacons.enabled = false; % isolate IMU-only EKF covariance growth
            config.obstacles.enabled = false; % isolate EKF covariance telemetry

            path = SplinePath2D(config.path.waypoints, config.path.ds, false);
            guidance = GuidanceController(config.guidance);
            controller = ThrustThetaController(config.control);
            allocator = ControlAllocator(config.robot);
            robot = InWheelRobot2D(config.robot);
            imu = IMUSensor2D(config.imu);
            ekf = KalmanFilter2D(config.ekf);

            sim = Simulator(config, robot, allocator, controller, path, guidance, imu, ekf);
            sim.run();
            hist = sim.getHistory();

            nPts = numel(hist.t);
            testCase.verifySize(hist.x_hat, [6, nPts]);
            testCase.verifySize(hist.estimationError, [6, nPts]);
            testCase.verifySize(hist.covarianceDiag, [6, nPts]);
            testCase.verifySize(hist.imuAccel, [2, nPts]);
            testCase.verifySize(hist.imuOmegaZ, [nPts, 1]);
            testCase.verifyTrue(all(isfinite(hist.state(:))));
            testCase.verifyTrue(all(isfinite(hist.x_hat(:))));
            testCase.verifyTrue(all(isfinite(hist.estimationError(:))));
            testCase.verifyGreaterThanOrEqual(min(hist.covarianceDiag(:)), -1e-12);

            % Wrapped heading error must stay in [-pi, pi]
            testCase.verifyLessThanOrEqual(max(abs(hist.estimationError(3, :))), pi + 1e-12);

            % Noise/bias creates nonzero estimation error over the run
            posErr = hypot(hist.estimationError(1, :), hist.estimationError(2, :));
            testCase.verifyGreaterThan(max(posErr), 1e-6);
            testCase.verifyTrue(all(diff(sum(hist.covarianceDiag, 1)) >= -1e-10));
        end

        function testPositionUpdateShrinksCovarianceAndPreservesPSD(testCase)
            ekf = KalmanFilter2D(testCase.Config);
            for k = 1:20
                ekf.predict([0.0; 0.0], 0.0, 0.01);
            end
            traceBefore = trace(ekf.P);
            RPos = diag([0.04, 0.06]);

            ekf.updatePosition([1.0; -0.5], RPos);

            testCase.verifyLessThan(trace(ekf.P), traceBefore);
            testCase.verifyLessThan(norm(ekf.P - ekf.P', 'fro'), 1e-12);
            eigVals = eig(0.5 * (ekf.P + ekf.P'));
            testCase.verifyGreaterThanOrEqual(min(eigVals), -1e-12);
            testCase.verifyGreaterThan(ekf.x_hat(1), 0.0);
            testCase.verifyLessThan(ekf.x_hat(2), 0.0);
            testCase.verifyGreaterThanOrEqual(ekf.x_hat(3), -pi);
            testCase.verifyLessThanOrEqual(ekf.x_hat(3), pi);

            % Joseph form must keep covariance symmetric even after repeated use
            for k = 1:5
                ekf.updatePosition([1.0; -0.5], RPos);
            end
            testCase.verifyLessThan(norm(ekf.P - ekf.P', 'fro'), 1e-12);
            testCase.verifyGreaterThanOrEqual(min(eig(0.5 * (ekf.P + ekf.P'))), -1e-12);
        end

        function testPositionUpdateValidationErrors(testCase)
            ekf = KalmanFilter2D(testCase.Config);
            testCase.verifyError(@() ekf.updatePosition([1.0; 2.0; 3.0], eye(2)), ...
                'PIDProject:EKF:InvalidDimension');
            testCase.verifyError(@() ekf.updatePosition(1.0, eye(2)), ...
                'PIDProject:EKF:InvalidDimension');
            testCase.verifyError(@() ekf.updatePosition([1.0; 2.0], eye(3)), ...
                'PIDProject:EKF:InvalidDimension');
            testCase.verifyError(@() ekf.updatePosition([1.0; 2.0], ...
                [1.0, 0.2; 0.0, 1.0]), 'PIDProject:EKF:InvalidCovariance');
            testCase.verifyError(@() ekf.updatePosition([1.0; 2.0], -eye(2)), ...
                'PIDProject:EKF:InvalidCovariance');
        end

        function testValidationErrors(testCase)
            badCfg = rmfield(testCase.Config, 'P0');
            testCase.verifyError(@() KalmanFilter2D(badCfg), 'PIDProject:EKF:MissingConfig');

            badCfg = testCase.Config;
            badCfg.x0_hat = zeros(5, 1);
            testCase.verifyError(@() KalmanFilter2D(badCfg), 'PIDProject:EKF:InvalidDimension');

            badCfg = testCase.Config;
            badCfg.P0 = eye(5);
            testCase.verifyError(@() KalmanFilter2D(badCfg), 'PIDProject:EKF:InvalidDimension');

            badCfg = testCase.Config;
            badCfg.P0 = eye(6);
            badCfg.P0(1, 2) = 0.1;
            testCase.verifyError(@() KalmanFilter2D(badCfg), 'PIDProject:EKF:InvalidCovariance');

            badCfg = testCase.Config;
            badCfg.P0 = zeros(6, 6);
            testCase.verifyError(@() KalmanFilter2D(badCfg), 'PIDProject:EKF:InvalidCovariance');

            badCfg = testCase.Config;
            badCfg.Q = eye(4);
            testCase.verifyError(@() KalmanFilter2D(badCfg), 'PIDProject:EKF:InvalidDimension');

            badCfg = testCase.Config;
            badCfg.Q = -eye(6);
            testCase.verifyError(@() KalmanFilter2D(badCfg), 'PIDProject:EKF:InvalidCovariance');

            badCfg = testCase.Config;
            badCfg.R_gyro = -1.0;
            testCase.verifyError(@() KalmanFilter2D(badCfg), 'PIDProject:EKF:InvalidParameter');

            ekf = KalmanFilter2D(testCase.Config);
            testCase.verifyError(@() ekf.predict(zeros(3, 1), 0.0, 0.01), ...
                'PIDProject:EKF:InvalidDimension');
            testCase.verifyError(@() ekf.predict([0.0; 0.0], [1.0; 2.0], 0.01), ...
                'PIDProject:EKF:InvalidDimension');
            testCase.verifyError(@() ekf.updateGyro([1.0; 2.0]), ...
                'PIDProject:EKF:InvalidDimension');
            testCase.verifyError(@() ekf.step([0.0; 0.0], 0.0, 0.0), ?MException);

            % 3x3 IMU-mapped Q variant must be accepted
            imuQ = testCase.Config;
            imuQ.Q = diag([0.15^2, 0.15^2, 0.01^2]);
            ekfImu = KalmanFilter2D(imuQ);
            ekfImu.step([0.1; -0.2], 0.05, 0.01);
            testCase.verifyTrue(all(isfinite(ekfImu.P(:))));
            testCase.verifyLessThan(norm(ekfImu.P - ekfImu.P', 'fro'), 1e-10);
        end
    end
end
