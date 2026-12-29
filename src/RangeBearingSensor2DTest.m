classdef RangeBearingSensor2DTest < matlab.unittest.TestCase
    % RangeBearingSensor2DTest Unit tests for noisy range-bearing beacon sensor.
    % Covers zero-noise analytical range/bearing, body-frame bearing wrapping,
    % max_range visibility masking, deterministic seeded noise, and errors.

    properties
        Config struct = struct()
    end

    methods (TestMethodSetup)
        function setupConfig(testCase)
            testCase.Config = struct( ...
                'positions', [-2.0, -3.0; 10.0, 12.0; 22.0, -4.0; 28.0, 10.0], ...
                'range_noise_std', 0.0, ...
                'bearing_noise_std', 0.0, ...
                'max_range', Inf, ...
                'seed', 101, ...
                'debug', false);
        end
    end

    methods (Test)
        function testZeroNoiseExactRangeAndBearing(testCase)
            sensor = RangeBearingSensor2D(testCase.Config);
            xTrue = [5.0; -2.0; 0.7; 1.0; 0.0; 0.0];
            meas = sensor.measure(xTrue);

            bp = testCase.Config.positions;
            expectedRanges = hypot(bp(:, 1) - xTrue(1), bp(:, 2) - xTrue(2));
            expectedBearings = atan2(bp(:, 2) - xTrue(2), bp(:, 1) - xTrue(1)) - xTrue(3);
            expectedBearings = atan2(sin(expectedBearings), cos(expectedBearings));

            testCase.verifySize(meas.ranges, [4, 1]);
            testCase.verifySize(meas.bearings, [4, 1]);
            testCase.verifySize(meas.visibleMask, [4, 1]);
            testCase.verifyClass(meas.visibleMask, 'logical');
            testCase.verifyTrue(all(meas.visibleMask));
            testCase.verifyEqual(meas.ranges, expectedRanges, 'AbsTol', 1e-12);
            testCase.verifyEqual(meas.bearings, expectedBearings, 'AbsTol', 1e-12);
            testCase.verifyEqual(meas.beaconPositions, bp, 'AbsTol', 1e-12);
        end

        function testBearingWrappedToPi(testCase)
            cfg = testCase.Config;
            cfg.positions = [1.0, 0.0; -1.0, 0.0; 0.0, 1.0; 0.0, -1.0];
            sensor = RangeBearingSensor2D(cfg);
            xTrue = [0.0; 0.0; -pi + 0.05; 0.0; 0.0; 0.0];
            meas = sensor.measure(xTrue);

            expected = atan2(cfg.positions(:, 2) - xTrue(2), ...
                cfg.positions(:, 1) - xTrue(1)) - xTrue(3);
            expected = atan2(sin(expected), cos(expected));
            testCase.verifyEqual(meas.bearings, expected, 'AbsTol', 1e-12);
            testCase.verifyGreaterThanOrEqual(min(meas.bearings), -pi - 1e-12);
            testCase.verifyLessThanOrEqual(max(meas.bearings), pi + 1e-12);
        end

        function testMaxRangeVisibilityMask(testCase)
            cfg = testCase.Config;
            cfg.positions = [3.0, 0.0; 10.0, 0.0; 0.0, 4.0; 20.0, 0.0];
            cfg.max_range = 5.0;
            sensor = RangeBearingSensor2D(cfg);
            meas = sensor.measure([0.0; 0.0; 0.0; 0.0; 0.0; 0.0]);

            expectedMask = [true; false; true; false];
            testCase.verifyEqual(meas.visibleMask, expectedMask);
            testCase.verifyEqual(meas.ranges([1, 3]), [3.0; 4.0], 'AbsTol', 1e-12);
            testCase.verifyTrue(all(isnan(meas.ranges([2, 4]))));
            testCase.verifyTrue(all(isnan(meas.bearings([2, 4]))));
        end

        function testSeededNoiseDeterministicAndReset(testCase)
            cfg = testCase.Config;
            cfg.range_noise_std = 0.15;
            cfg.bearing_noise_std = deg2rad(2.0);
            cfg.seed = 7;
            sensorA = RangeBearingSensor2D(cfg);
            sensorB = RangeBearingSensor2D(cfg);
            xTrue = [1.0; 2.0; 0.3; 0.0; 0.0; 0.0];

            mA1 = sensorA.measure(xTrue);
            mA2 = sensorA.measure(xTrue);
            mB1 = sensorB.measure(xTrue);

            testCase.verifyEqual(mA1.ranges, mB1.ranges, 'AbsTol', 1e-12);
            testCase.verifyEqual(mA1.bearings, mB1.bearings, 'AbsTol', 1e-12);
            testCase.verifyGreaterThan(norm(mA1.ranges - mA2.ranges), 1e-6);

            sensorA.reset();
            mA1Reset = sensorA.measure(xTrue);
            testCase.verifyEqual(mA1Reset.ranges, mA1.ranges, 'AbsTol', 1e-12);
            testCase.verifyEqual(mA1Reset.bearings, mA1.bearings, 'AbsTol', 1e-12);
        end

        function testValidationErrors(testCase)
            badCfg = rmfield(testCase.Config, 'positions');
            testCase.verifyError(@() RangeBearingSensor2D(badCfg), ...
                'RobotProject:Beacons:MissingConfig');

            badCfg = testCase.Config;
            badCfg.positions = [1.0, 2.0, 3.0; 4.0, 5.0, 6.0];
            testCase.verifyError(@() RangeBearingSensor2D(badCfg), ...
                'RobotProject:Beacons:InvalidPositions');

            badCfg = testCase.Config;
            badCfg.positions = [1.0, 2.0; NaN, 4.0];
            testCase.verifyError(@() RangeBearingSensor2D(badCfg), ...
                'RobotProject:Beacons:InvalidPositions');

            badCfg = testCase.Config;
            badCfg.positions = zeros(0, 2);
            testCase.verifyError(@() RangeBearingSensor2D(badCfg), ...
                'RobotProject:Beacons:InvalidPositions');

            badCfg = testCase.Config;
            badCfg.range_noise_std = -0.1;
            testCase.verifyError(@() RangeBearingSensor2D(badCfg), ...
                'RobotProject:Beacons:InvalidParameter');

            badCfg = testCase.Config;
            badCfg.bearing_noise_std = -0.01;
            testCase.verifyError(@() RangeBearingSensor2D(badCfg), ...
                'RobotProject:Beacons:InvalidParameter');

            badCfg = testCase.Config;
            badCfg.max_range = 0.0;
            testCase.verifyError(@() RangeBearingSensor2D(badCfg), ...
                'RobotProject:Beacons:InvalidParameter');

            badCfg = testCase.Config;
            badCfg.max_range = NaN;
            testCase.verifyError(@() RangeBearingSensor2D(badCfg), ...
                'RobotProject:Beacons:InvalidParameter');

            badCfg = testCase.Config;
            badCfg.seed = -1;
            testCase.verifyError(@() RangeBearingSensor2D(badCfg), ...
                'RobotProject:Beacons:InvalidParameter');

            sensor = RangeBearingSensor2D(testCase.Config);
            testCase.verifyError(@() sensor.measure(zeros(5, 1)), ...
                'RobotProject:Beacons:InvalidDimension');
        end
    end
end
