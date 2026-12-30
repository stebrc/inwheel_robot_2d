classdef MultilaterationEstimatorTest < matlab.unittest.TestCase
    % MultilaterationEstimatorTest Unit tests for NLLS multilateration and aid.
    % Covers exact zero-noise position recovery (M = 2, 3, 4), range-only mode,
    % analytical covariance scaling and geometry dependence, validation errors,
    % and closed-loop beacon-aided vs IMU-only dead-reckoning comparison.

    methods (Test)
        function testZeroNoiseRecoversExactPositionM2M3M4(testCase)
            estimator = MultilaterationEstimator();
            beaconsAll = [-2.0, -3.0; 10.0, 12.0; 22.0, -4.0; 28.0, 10.0];
            truthPos = [5.0; -2.0];
            truthPsi = 0.7;
            initGuess = [4.5; -1.4; 0.5];

            for M = 2:4
                bp = beaconsAll(1:M, :);
                dx = bp(:, 1) - truthPos(1);
                dy = bp(:, 2) - truthPos(2);
                ranges = hypot(dx, dy);
                bearings = atan2(dy, dx) - truthPsi;
                bearings = atan2(sin(bearings), cos(bearings));

                out = estimator.estimate(bp, ranges, bearings, ...
                    0.15, deg2rad(2.0), initGuess);

                testCase.verifyTrue(out.converged, sprintf('M=%d should converge', M));
                testCase.verifyEqual(out.p_ml, truthPos, 'AbsTol', 1e-6);
                testCase.verifySize(out.p_ml, [2, 1]);
                testCase.verifySize(out.R_pos, [2, 2]);
                testCase.verifySize(out.residuals, [2 * M, 1]);
                testCase.verifyGreaterThanOrEqual(out.iterations, 1);
                testCase.verifyLessThan(norm(out.R_pos - out.R_pos', 'fro'), 1e-12);
                testCase.verifyGreaterThanOrEqual(min(eig(0.5 * (out.R_pos + out.R_pos'))), -1e-12);
                testCase.verifyGreaterThan(out.pdop, 0.0);
            end
        end

        function testRangeOnlyModeAndSingleBeaconMode(testCase)
            estimator = MultilaterationEstimator();
            beacons = [-2.0, -3.0; 10.0, 12.0; 22.0, -4.0; 28.0, 10.0];
            truthPos = [5.0; -2.0];
            truthPsi = 0.4;
            initGuess = [4.5; -1.4; truthPsi];
            dx = beacons(:, 1) - truthPos(1);
            dy = beacons(:, 2) - truthPos(2);
            ranges = hypot(dx, dy);

            % Range-only mode (M = 4 >= 3), bearings empty
            outRO = estimator.estimate(beacons, ranges, [], 0.15, 0.0, initGuess);
            testCase.verifyTrue(outRO.converged);
            testCase.verifyEqual(outRO.p_ml, truthPos, 'AbsTol', 1e-6);
            testCase.verifySize(outRO.residuals, [4, 1]);
            testCase.verifySize(outRO.R_pos, [2, 2]);

            % Range-only with M = 2 must reject insufficient beacons
            testCase.verifyError(@() estimator.estimate(beacons(1:2, :), ...
                ranges(1:2), [], 0.15, 0.0, initGuess), ...
                'RobotProject:Multilateration:InsufficientBeacons');

            % Single range-bearing beacon (M = 1) with fixed heading
            bp1 = beacons(1, :);
            r1 = ranges(1);
            b1 = atan2(bp1(2) - truthPos(2), bp1(1) - truthPos(1)) - truthPsi;
            b1 = atan2(sin(b1), cos(b1));
            outOne = estimator.estimate(bp1, r1, b1, 0.15, deg2rad(2.0), initGuess);
            testCase.verifyTrue(outOne.converged);
            testCase.verifyEqual(outOne.p_ml, truthPos, 'AbsTol', 1e-6);
            testCase.verifyEqual(outOne.psi_ml, truthPsi, 'AbsTol', 1e-12);
            testCase.verifyEqual(outOne.psiVariance, 0.0, 'AbsTol', 1e-12);
        end

        function testCovarianceScalingAndPoorGeometry(testCase)
            estimator = MultilaterationEstimator();
            truthPos = [5.0; -2.0];
            initGuess = [4.5; -1.4; 0.7];
            bpGood = [-2.0, -3.0; 10.0, 12.0; 22.0, -4.0; 28.0, 10.0];
            dx = bpGood(:, 1) - truthPos(1);
            dy = bpGood(:, 2) - truthPos(2);
            rGood = hypot(dx, dy);
            bGood = atan2(dy, dx) - initGuess(3);
            bGood = atan2(sin(bGood), cos(bGood));

            % Doubling range noise std (range-only) quadruples covariance trace
            outR1 = estimator.estimate(bpGood, rGood, [], 0.10, 0.0, initGuess);
            outR2 = estimator.estimate(bpGood, rGood, [], 0.20, 0.0, initGuess);
            tr1 = trace(outR1.R_pos);
            tr2 = trace(outR2.R_pos);
            testCase.verifyEqual(tr2 / tr1, 4.0, 'RelTol', 1e-6);

            % Doubling both range and bearing noise std quadruples trace
            outB1 = estimator.estimate(bpGood, rGood, bGood, 0.10, deg2rad(1.0), initGuess);
            outB2 = estimator.estimate(bpGood, rGood, bGood, 0.20, deg2rad(2.0), initGuess);
            testCase.verifyEqual(trace(outB2.R_pos) / trace(outB1.R_pos), 4.0, 'RelTol', 1e-6);

            % Collinear range-only beacons are poorly conditioned vs surrounding
            % geometry at the SAME noise level (sigma_r = 0.15 m, sigma_alpha <= 2 deg)
            outGood015 = estimator.estimate(bpGood, rGood, [], 0.15, 0.0, initGuess);
            bpCollinear = [0.0, 0.0; 10.0, 0.0; 20.0, 0.0; 30.0, 0.0];
            rCol = hypot(bpCollinear(:, 1) - truthPos(1), ...
                bpCollinear(:, 2) - truthPos(2));
            outCol = estimator.estimate(bpCollinear, rCol, [], 0.15, 0.0, initGuess);
            testCase.verifyGreaterThan(trace(outCol.R_pos), trace(outGood015.R_pos));

            % Clustered / poorly conditioned range-bearing beacon geometry
            bpPoor = [0.0, 0.0; 1.0, 0.0; 2.0, 0.0; 1.0, 0.5];
            dxP = bpPoor(:, 1) - truthPos(1);
            dyP = bpPoor(:, 2) - truthPos(2);
            rPoor = hypot(dxP, dyP);
            bPoor = atan2(dyP, dxP) - initGuess(3);
            bPoor = atan2(sin(bPoor), cos(bPoor));
            outBGood015 = estimator.estimate(bpGood, rGood, bGood, 0.15, ...
                deg2rad(2.0), initGuess);
            outPoor = estimator.estimate(bpPoor, rPoor, bPoor, 0.15, ...
                deg2rad(2.0), initGuess);
            testCase.verifyGreaterThan(trace(outPoor.R_pos), trace(outBGood015.R_pos));
        end

        function testValidationErrors(testCase)
            estimator = MultilaterationEstimator();
            bp = [-2.0, -3.0; 10.0, 12.0; 22.0, -4.0];
            r = [7.0; 15.0; 17.0];
            b = [0.2; -0.2; 0.1];
            initGuess = [5.0; -2.0; 0.0];

            testCase.verifyError(@() estimator.estimate([1.0, 2.0, 3.0], r, b, ...
                0.15, 0.02, initGuess), 'RobotProject:Multilateration:InvalidPositions');
            testCase.verifyError(@() estimator.estimate(bp, r(1:2), b, ...
                0.15, 0.02, initGuess), 'RobotProject:Multilateration:InvalidDimension');
            testCase.verifyError(@() estimator.estimate(bp, [-1.0; 2.0; 3.0], b, ...
                0.15, 0.02, initGuess), 'RobotProject:Multilateration:InvalidMeasurement');
            testCase.verifyError(@() estimator.estimate(bp, r, b(1:2), ...
                0.15, 0.02, initGuess), 'RobotProject:Multilateration:InvalidDimension');
            testCase.verifyError(@() estimator.estimate(bp, r, b, ...
                -0.15, 0.02, initGuess), 'RobotProject:Multilateration:InvalidParameter');
            testCase.verifyError(@() estimator.estimate(bp, r, b, ...
                0.15, -0.02, initGuess), 'RobotProject:Multilateration:InvalidParameter');
            testCase.verifyError(@() estimator.estimate(bp, r, b, ...
                0.15, 0.02, [5.0; -2.0]), 'RobotProject:Multilateration:InvalidInitialGuess');
        end

        function testClosedLoopBeaconAidBeatsDeadReckoning(testCase)
            config = init_robot_params();
            config.debug = false;
            config.terminal.plot = false;
            config.sim.t_end = 10.0;
            config.ekf.enabled = true;
            config.obstacles.enabled = false; % isolate beacon-aided vs IMU-only comparison

            cfgImu = config;
            cfgImu.beacons.enabled = false;
            histImu = testCase.runClosedLoop(cfgImu);

            cfgAid = config;
            cfgAid.beacons.enabled = true;
            histAid = testCase.runClosedLoop(cfgAid);

            errImu = hypot(histImu.estimationError(1, :), ...
                histImu.estimationError(2, :));
            errAid = hypot(histAid.estimationError(1, :), ...
                histAid.estimationError(2, :));
            rmsImu = sqrt(mean(errImu.^2));
            rmsAid = sqrt(mean(errAid.^2));

            testCase.verifyLessThan(errAid(end), errImu(end));
            testCase.verifyLessThan(rmsAid, rmsImu);

            % Beacon update telemetry is logged and finite
            testCase.verifyGreaterThan(nnz(histAid.beaconUpdate), 0);
            testCase.verifySize(histAid.mlPosition, [2, numel(histAid.t)]);
            testCase.verifySize(histAid.mlCovariance, [4, numel(histAid.t)]);
            testCase.verifySize(histAid.mlCovarianceDiag, [2, numel(histAid.t)]);
            testCase.verifySize(histAid.mlInnovation, [2, numel(histAid.t)]);
            testCase.verifySize(histAid.mlConverged, [numel(histAid.t), 1]);
            validFix = ~isnan(histAid.mlPosition(1, :));
            testCase.verifyTrue(all(isfinite(histAid.mlPosition(:, validFix)), 'all'));
            testCase.verifyTrue(all(isfinite(histAid.mlCovariance(:, validFix)), 'all'));
            testCase.verifyTrue(all(isfinite(histAid.mlCovarianceDiag(:, validFix)), 'all'));
            testCase.verifyTrue(any(histAid.mlConverged));
            testCase.verifyEqual(nnz(histImu.beaconUpdate), 0);
        end
    end

    methods (Access = private)
        function hist = runClosedLoop(testCase, cfg)
            path = SplinePath2D(cfg.path.waypoints, cfg.path.ds, false);
            guidance = GuidanceController(cfg.guidance);
            controller = ThrustThetaController(cfg.control);
            allocator = ControlAllocator(cfg.robot);
            robot = InWheelRobot2D(cfg.robot);
            imu = IMUSensor2D(cfg.imu);
            ekf = KalmanFilter2D(cfg.ekf);
            beacons = RangeBearingSensor2D(cfg.beacons);
            mlEstimator = MultilaterationEstimator(cfg.beacons);
            sim = Simulator(cfg, robot, allocator, controller, path, ...
                guidance, imu, ekf, beacons, mlEstimator);
            sim.run();
            hist = sim.getHistory();
        end
    end
end
