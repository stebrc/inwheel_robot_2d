classdef IMUTest < matlab.unittest.TestCase
    % IMUTest Unit tests for the noisy 2D strapdown IMUSensor2D model.
    % Covers exact noise-free body accelerations (including centripetal u*r),
    % bias injection, deterministic seeded noise, and validation errors.

    properties
        Config struct = struct()
    end

    methods (TestMethodSetup)
        function setupConfig(testCase)
            testCase.Config = struct( ...
                'accel_noise_std', 0.0, ...
                'gyro_noise_std', 0.0, ...
                'accel_bias', [0.0; 0.0], ...
                'gyro_bias', 0.0, ...
                'seed', 42, ...
                'debug', false);
        end
    end

    methods (Test)
        function testZeroNoiseExactBodyAccelerations(testCase)
            robotCfg = struct( ...
                'm', 15.0, ...
                'I_z', 0.75, ...
                'L', 0.50, ...
                'c_u', 4.0, ...
                'c_v', 375.0, ...
                'c_r', 1.5, ...
                'x0', [1.0; -2.0; 0.4; 2.5; -0.3; 0.8], ...
                'debug', false);
            robot = InWheelRobot2D(robotCfg);
            wheelThrusts = [25.0; -10.0];
            xDot = robot.dynamics(robot.state, wheelThrusts);

            imu = IMUSensor2D(testCase.Config);
            meas = imu.measure(xDot, robot.state);

            u = robot.state(4);
            v = robot.state(5);
            r = robot.state(6);
            expectedAx = xDot(4) - v * r;
            expectedAy = xDot(5) + u * r;

            testCase.verifyEqual(meas.a_x, expectedAx, 'AbsTol', 1e-12);
            testCase.verifyEqual(meas.a_y, expectedAy, 'AbsTol', 1e-12);
            testCase.verifyEqual(meas.accel, [expectedAx; expectedAy], 'AbsTol', 1e-12);
            testCase.verifyEqual(meas.omega_z, r, 'AbsTol', 1e-12);

            % Confirm the centripetal u*r coupling is physically non-trivial
            testCase.verifyGreaterThan(abs(u * r), 1e-3);
            testCase.verifyGreaterThan(abs(meas.a_y - xDot(5)), 1e-6);
        end

        function testBiasInjectionNoiseFree(testCase)
            robotCfg = struct( ...
                'm', 15.0, ...
                'I_z', 0.75, ...
                'L', 0.50, ...
                'c_u', 4.0, ...
                'c_v', 375.0, ...
                'c_r', 1.5, ...
                'x0', [0.0; 0.0; 0.2; 1.5; 0.4; -0.3], ...
                'debug', false);
            robot = InWheelRobot2D(robotCfg);
            xDot = robot.dynamics(robot.state, [20.0; 15.0]);

            cfg = testCase.Config;
            cfg.accel_bias = [0.02; -0.015];
            cfg.gyro_bias = 0.002;
            imu = IMUSensor2D(cfg);
            meas = imu.measure(xDot, robot.state);

            expectedAx = xDot(4) - robot.state(5) * robot.state(6) + cfg.accel_bias(1);
            expectedAy = xDot(5) + robot.state(4) * robot.state(6) + cfg.accel_bias(2);
            testCase.verifyEqual(meas.a_x, expectedAx, 'AbsTol', 1e-12);
            testCase.verifyEqual(meas.a_y, expectedAy, 'AbsTol', 1e-12);
            testCase.verifyEqual(meas.omega_z, robot.state(6) + cfg.gyro_bias, 'AbsTol', 1e-12);
        end

        function testSeededNoiseIsDeterministic(testCase)
            cfg = testCase.Config;
            cfg.accel_noise_std = 0.15;
            cfg.gyro_noise_std = 0.01;
            cfg.accel_bias = [0.01; -0.02];
            cfg.gyro_bias = 0.003;
            cfg.seed = 7;

            robotCfg = struct( ...
                'm', 15.0, ...
                'I_z', 0.75, ...
                'L', 0.50, ...
                'c_u', 4.0, ...
                'c_v', 375.0, ...
                'c_r', 1.5, ...
                'x0', [0.0; 0.0; 0.0; 2.0; 0.0; 0.5], ...
                'debug', false);
            robot = InWheelRobot2D(robotCfg);
            xDot = robot.dynamics(robot.state, [20.0; 20.0]);

            imuA = IMUSensor2D(cfg);
            imuB = IMUSensor2D(cfg);
            m1 = imuA.measure(xDot, robot.state);
            m2 = imuA.measure(xDot, robot.state);
            mB1 = imuB.measure(xDot, robot.state);

            testCase.verifyEqual(m1.accel, mB1.accel, 'AbsTol', 1e-12);
            testCase.verifyEqual(m1.omega_z, mB1.omega_z, 'AbsTol', 1e-12);
            testCase.verifyGreaterThan(norm(m1.accel - m2.accel), 1e-6);

            imuA.reset();
            m1Reset = imuA.measure(xDot, robot.state);
            testCase.verifyEqual(m1Reset.accel, m1.accel, 'AbsTol', 1e-12);
            testCase.verifyEqual(m1Reset.omega_z, m1.omega_z, 'AbsTol', 1e-12);
        end

        function testValidationErrors(testCase)
            badCfg = rmfield(testCase.Config, 'seed');
            testCase.verifyError(@() IMUSensor2D(badCfg), 'PIDProject:IMU:MissingConfig');

            badCfg = testCase.Config;
            badCfg.accel_bias = [1.0; 2.0; 3.0];
            testCase.verifyError(@() IMUSensor2D(badCfg), 'PIDProject:IMU:InvalidDimension');

            badCfg = testCase.Config;
            badCfg.gyro_bias = [1.0; 2.0];
            testCase.verifyError(@() IMUSensor2D(badCfg), 'PIDProject:IMU:InvalidDimension');

            badCfg = testCase.Config;
            badCfg.accel_noise_std = -0.1;
            testCase.verifyError(@() IMUSensor2D(badCfg), 'PIDProject:IMU:InvalidParameter');

            badCfg = testCase.Config;
            badCfg.gyro_noise_std = -1.0;
            testCase.verifyError(@() IMUSensor2D(badCfg), 'PIDProject:IMU:InvalidParameter');

            badCfg = testCase.Config;
            badCfg.seed = -3;
            testCase.verifyError(@() IMUSensor2D(badCfg), 'PIDProject:IMU:InvalidParameter');

            imu = IMUSensor2D(testCase.Config);
            testCase.verifyError(@() imu.measure(zeros(5, 1), zeros(6, 1)), ...
                'PIDProject:IMU:InvalidDimension');
            testCase.verifyError(@() imu.measure(zeros(6, 1), zeros(5, 1)), ...
                'PIDProject:IMU:InvalidDimension');
        end
    end
end
