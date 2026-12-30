classdef GuidanceTest < matlab.unittest.TestCase
    % GuidanceTest Unit tests for GuidanceController and guided Simulator loop.
    % Covers LOS bearing alignment, zero cross-track error on-path, curvature
    % thrust scaling, goal ramp-down & stop flag, cross-track scaling, error
    % handling, and full closed-loop spline path-following integration.

    properties
        Config struct = struct()
    end

    methods (TestMethodSetup)
        function setupConfig(testCase)
            testCase.Config = struct( ...
                'L_d', 1.5, ...
                'T_nom', 20.0, ...
                'r_goal', 0.5, ...
                'k_kappa', 2.0, ...
                'k_ey', 0.5, ...
                'useCrossTrackScaling', false, ...
                'debug', false);
        end
    end

    methods (Test)
        function testLosHeadingPointsTowardLookaheadOnAndOffPath(testCase)
            path = SplinePath2D([0.0, 0.0; 10.0, 0.0], 0.05, false);
            guid = GuidanceController(testCase.Config);

            % On-path robot facing +X: zero cross-track error, zero heading cmd
            stateOn = [2.0; 0.0; 0.0; 0.0; 0.0; 0.0];
            [cmdOn, goalOn, diagOn] = guid.compute(stateOn, path);
            testCase.verifyFalse(goalOn);
            testCase.verifyEqual(diagOn.e_y, 0.0, 'AbsTol', 1e-6);
            testCase.verifyEqual(diagOn.p_la, [3.5; 0.0], 'AbsTol', 1e-6);
            testCase.verifyEqual(cmdOn(2), 0.0, 'AbsTol', 1e-6);
            testCase.verifyEqual(cmdOn(1), testCase.Config.T_nom, 'AbsTol', 1e-6);

            % Off-path robot to LEFT (y = +1.0 m): heading must point toward look-ahead
            stateOff = [2.0; 1.0; 0.0; 0.0; 0.0; 0.0];
            [cmdOff, ~, diagOff] = guid.compute(stateOff, path);
            expectedHeading = atan2(diagOff.p_la(2) - stateOff(2), diagOff.p_la(1) - stateOff(1));
            testCase.verifyEqual(diagOff.e_y, 1.0, 'AbsTol', 1e-6);
            testCase.verifyEqual(cmdOff(2), expectedHeading, 'AbsTol', 1e-12);
            testCase.verifyLessThan(cmdOff(2), 0.0); % Steers right (negative yaw) back to path
        end

        function testCurvatureThrustSlowdown(testCase)
            R = 5.0;
            angles = linspace(0.0, pi, 13).';
            wps = [R * cos(angles), R * sin(angles)];
            path = SplinePath2D(wps, 0.05, false);
            guid = GuidanceController(testCase.Config);

            sMid = 0.5 * path.totalLength;
            pMid = path.evaluate(sMid);
            [cmd, goalReached, diag] = guid.compute([pMid(1); pMid(2); pi; 0.0; 0.0; 0.0], path);

            testCase.verifyFalse(goalReached);
            expectedKappaEff = max(abs(diag.kappa), abs(diag.kappa_la));
            expectedT = testCase.Config.T_nom / (1.0 + testCase.Config.k_kappa * expectedKappaEff);
            testCase.verifyEqual(cmd(1), expectedT, 'AbsTol', 1e-9);
            testCase.verifyLessThan(cmd(1), testCase.Config.T_nom);
        end

        function testGoalRampDownAndReachedFlag(testCase)
            path = SplinePath2D([0.0, 0.0; 10.0, 0.0], 0.05, false);
            guid = GuidanceController(testCase.Config);

            % Outside r_goal: full nominal thrust, goal not reached
            [cmdFar, goalFar] = guid.compute([9.0; 0.0; 0.0; 0.0; 0.0; 0.0], path);
            testCase.verifyFalse(goalFar);
            testCase.verifyEqual(cmdFar(1), testCase.Config.T_nom, 'AbsTol', 1e-9);

            % Halfway inside r_goal: thrust tapered to 50%, goal reached
            [cmdHalf, goalHalf] = guid.compute([9.75; 0.0; 0.0; 0.0; 0.0; 0.0], path);
            testCase.verifyTrue(goalHalf);
            testCase.verifyEqual(cmdHalf(1), 0.5 * testCase.Config.T_nom, 'AbsTol', 1e-6);

            % Exactly at final waypoint: thrust is zero, goal reached
            [cmdGoal, goalAtEnd] = guid.compute([10.0; 0.0; 0.0; 0.0; 0.0; 0.0], path);
            testCase.verifyTrue(goalAtEnd);
            testCase.verifyEqual(cmdGoal(1), 0.0, 'AbsTol', 1e-6);
        end

        function testCrossTrackScalingOption(testCase)
            cfg = testCase.Config;
            cfg.useCrossTrackScaling = true;
            path = SplinePath2D([0.0, 0.0; 10.0, 0.0], 0.05, false);
            guid = GuidanceController(cfg);

            [cmd, ~, diag] = guid.compute([3.0; 2.0; 0.0; 0.0; 0.0; 0.0], path);
            expectedT = cfg.T_nom / (1.0 + cfg.k_ey * abs(diag.e_y));
            testCase.verifyEqual(cmd(1), expectedT, 'AbsTol', 1e-9);
        end

        function testErrorHandling(testCase)
            badCfg = rmfield(testCase.Config, 'L_d');
            testCase.verifyError(@() GuidanceController(badCfg), 'PIDProject:Guidance:MissingConfig');

            badCfg = testCase.Config;
            badCfg.L_d = 0.0;
            testCase.verifyError(@() GuidanceController(badCfg), 'PIDProject:Guidance:InvalidLookahead');

            badCfg = testCase.Config;
            badCfg.L_d = -1.0;
            testCase.verifyError(@() GuidanceController(badCfg), 'PIDProject:Guidance:InvalidLookahead');

            badCfg = testCase.Config;
            badCfg.r_goal = 0.0;
            testCase.verifyError(@() GuidanceController(badCfg), 'PIDProject:Guidance:InvalidValue');

            badCfg = testCase.Config;
            badCfg.T_nom = -5.0;
            testCase.verifyError(@() GuidanceController(badCfg), 'PIDProject:Guidance:InvalidValue');

            % Passing only path without guidance to Simulator must error
            simCfg = init_robot_params();
            simCfg.debug = false;
            simCfg.terminal.plot = false;
            path = SplinePath2D(simCfg.path.waypoints, simCfg.path.ds, false);
            testCase.verifyError(@() Simulator(simCfg, InWheelRobot2D(simCfg.robot), ...
                ControlAllocator(simCfg.robot), ThrustThetaController(simCfg.control), path), ...
                'PIDProject:Simulator:InvalidGuidanceConfig');
        end

        function testEndToEndGuidedClosedLoopSimulation(testCase)
            config = init_robot_params();
            config.debug = false;
            config.terminal.plot = false;
            config.ekf.enabled = false; % nominal ground-truth feedback for this test
            config.obstacles.enabled = false; % isolate nominal path tracking

            path = SplinePath2D(config.path.waypoints, config.path.ds, false);
            guidance = GuidanceController(config.guidance);
            controller = ThrustThetaController(config.control);
            allocator = ControlAllocator(config.robot);
            robot = InWheelRobot2D(config.robot);

            sim = Simulator(config, robot, allocator, controller, path, guidance);
            sim.run();

            hist = sim.getHistory();
            testCase.verifyTrue(hist.goalReached(end));
            testCase.verifyLessThan(hist.t(end), config.sim.t_end);
            testCase.verifyLessThan(max(abs(hist.crossTrackError)), 0.75);
            testCase.verifyEqual(size(hist.lookaheadPoints), [2, numel(hist.t)]);
            testCase.verifyGreaterThanOrEqual(min(hist.wheelThrusts, [], 'all'), config.robot.F_min - 1e-12);
            testCase.verifyLessThanOrEqual(max(hist.wheelThrusts, [], 'all'), config.robot.F_max + 1e-12);
            testCase.verifyTrue(all(isfinite(hist.crossTrackError)));
            testCase.verifyTrue(all(isfinite(hist.T_cmd)));

            % Verify derived angle telemetry logged for visualization
            nPts = numel(hist.t);
            testCase.verifySize(hist.courseAngle, [nPts, 1]);
            testCase.verifySize(hist.sideslipAngle, [nPts, 1]);
            testCase.verifySize(hist.pathTangentAngle, [nPts, 1]);
            testCase.verifyTrue(all(isfinite(hist.courseAngle)));
            testCase.verifyTrue(all(isfinite(hist.sideslipAngle)));
            testCase.verifyTrue(all(isfinite(hist.pathTangentAngle)));

            expectedChi = ThrustThetaController.wrapAngleToPi( ...
                hist.state(3, :).' + hist.sideslipAngle);
            testCase.verifyEqual(hist.courseAngle, expectedChi, 'AbsTol', 1e-12);
        end
    end
end
