classdef Robot2DTest < matlab.unittest.TestCase
    % Robot2DTest Unit tests for InWheelRobot2D and closed-loop Simulator.
    % Covers physical invariants (equal thrust pure translation, opposite
    % thrust pure rotation, kinetic energy conservation/dissipation),
    % kinematics rotation, error validation, and end-to-end simulation.

    properties
        Config struct = struct()
    end

    methods (TestMethodSetup)
        function setupConfig(testCase)
            testCase.Config = struct( ...
                'm', 15.0, ...
                'I_z', 0.75, ...
                'L', 0.50, ...
                'c_u', 4.0, ...
                'c_v', 25.0, ...
                'c_r', 1.5, ...
                'x0', zeros(6, 1), ...
                'debug', false);
        end
    end

    methods (Test)
        function testEqualWheelThrustPureTranslation(testCase)
            % Physical invariant: F_L == F_R yields zero yaw rate, zero sway,
            % and forward motion only along initial heading.
            robot = InWheelRobot2D(testCase.Config);
            F = [15.0; 15.0]; % Pure forward thrust = 30 N

            for k = 1:100
                robot.step(F, 0.02);
            end

            testCase.verifyGreaterThan(robot.state(1), 0.0);
            testCase.verifyGreaterThan(robot.state(4), 0.0);
            testCase.verifyEqual(robot.state(2), 0.0, 'AbsTol', 1e-12); % y == 0
            testCase.verifyEqual(robot.state(3), 0.0, 'AbsTol', 1e-12); % psi == 0
            testCase.verifyEqual(robot.state(5), 0.0, 'AbsTol', 1e-12); % v == 0
            testCase.verifyEqual(robot.state(6), 0.0, 'AbsTol', 1e-12); % r == 0
        end

        function testOppositeWheelThrustPureRotation(testCase)
            % Physical invariant: F_L == -F_R yields pure CCW rotation with
            % zero surge/sway acceleration and zero translational displacement.
            robot = InWheelRobot2D(testCase.Config);
            F = [-10.0; 10.0]; % Pure CCW yaw torque = 0.25 * 20 = 5 N*m

            for k = 1:100
                robot.step(F, 0.02);
            end

            testCase.verifyGreaterThan(robot.state(3), 0.0); % CCW positive psi
            testCase.verifyGreaterThan(robot.state(6), 0.0); % Positive yaw rate r
            testCase.verifyEqual(robot.state(1), 0.0, 'AbsTol', 1e-12); % x == 0
            testCase.verifyEqual(robot.state(2), 0.0, 'AbsTol', 1e-12); % y == 0
            testCase.verifyEqual(robot.state(4), 0.0, 'AbsTol', 1e-12); % u == 0
            testCase.verifyEqual(robot.state(5), 0.0, 'AbsTol', 1e-12); % v == 0

            % Also verify instantaneous zero surge acceleration at non-zero yaw rate
            xDot = robot.dynamics(robot.state, F);
            testCase.verifyEqual(xDot(4), 0.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(xDot(5), 0.0, 'AbsTol', 1e-12);
        end

        function testInertialKinematicsRotation(testCase)
            % At psi = +90 deg (facing +Y), surge u > 0 moves purely along +Y
            cfg = testCase.Config;
            cfg.x0 = [0.0; 0.0; pi/2; 2.0; 0.0; 0.0];
            robot = InWheelRobot2D(cfg);

            xDot = robot.dynamics(robot.state, [0.0; 0.0]);
            testCase.verifyEqual(xDot(1), 0.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(xDot(2), 2.0, 'AbsTol', 1e-12);
        end

        function testKineticEnergyExactAndConservationUndamped(testCase)
            % Exact formula check
            cfg = testCase.Config;
            cfg.c_u = 0.0;
            cfg.c_v = 0.0;
            cfg.c_r = 0.0;
            cfg.x0 = [0.0; 0.0; 0.0; 2.0; -1.0; 4.0];
            robot = InWheelRobot2D(cfg);

            e0 = robot.computeKineticEnergy();
            expectedTrans = 0.5 * 15.0 * (2.0^2 + (-1.0)^2); % 37.5 J
            expectedRot = 0.5 * 0.75 * 4.0^2;               % 6.0 J
            testCase.verifyEqual(e0.translational, expectedTrans, 'AbsTol', 1e-12);
            testCase.verifyEqual(e0.rotational, expectedRot, 'AbsTol', 1e-12);
            testCase.verifyEqual(e0.total, expectedTrans + expectedRot, 'AbsTol', 1e-12);

            % Unforced undamped Coriolis coupling conserves kinetic energy
            for k = 1:500
                robot.step([0.0; 0.0], 0.01);
            end
            eEnd = robot.computeKineticEnergy();
            testCase.verifyEqual(eEnd.total, e0.total, 'RelTol', 1e-6);
        end

        function testKineticEnergyDissipationDamped(testCase)
            cfg = testCase.Config;
            cfg.x0 = [0.0; 0.0; 0.3; 2.0; 0.5; 1.5];
            robot = InWheelRobot2D(cfg);

            e0 = robot.computeKineticEnergy();
            for k = 1:250
                robot.step([0.0; 0.0], 0.02);
            end
            eEnd = robot.computeKineticEnergy();
            testCase.verifyLessThan(eEnd.total, 0.25 * e0.total);
        end

        function testResetAndValidationErrors(testCase)
            robot = InWheelRobot2D(testCase.Config);
            robot.step([10.0; 5.0], 0.05);
            robot.reset();
            testCase.verifyEqual(robot.state, zeros(6, 1), 'AbsTol', 1e-12);

            badCfg = rmfield(testCase.Config, 'I_z');
            testCase.verifyError(@() InWheelRobot2D(badCfg), 'PIDProject:Robot2D:MissingConfig');

            badCfg = testCase.Config;
            badCfg.m = -5.0;
            testCase.verifyError(@() InWheelRobot2D(badCfg), 'PIDProject:Robot2D:InvalidParameter');

            badCfg = testCase.Config;
            badCfg.x0 = [0; 0; 0];
            testCase.verifyError(@() InWheelRobot2D(badCfg), 'PIDProject:Robot2D:InvalidDimension');

            testCase.verifyError(@() robot.step(5.0, 0.02), ?MException);
            testCase.verifyError(@() robot.step([5.0, 5.0], 0.02), ?MException);
            testCase.verifyError(@() robot.step([5.0; 5.0], 0.0), ?MException);
        end

        function testEndToEndClosedLoopSimulation(testCase)
            config = init_robot_params();
            config.debug = false;
            config.terminal.plot = false;
            config.ekf.enabled = false; % nominal ground-truth feedback for this test

            robot = InWheelRobot2D(config.robot);
            allocator = ControlAllocator(config.robot);
            controller = ThrustThetaController(config.control);
            sim = Simulator(config, robot, allocator, controller);
            sim.run();

            hist = sim.getHistory();
            nSteps = floor(config.sim.t_end / config.sim.dt + 1e-12) + 1;

            testCase.verifySize(hist.t, [nSteps, 1]);
            testCase.verifySize(hist.state, [6, nSteps]);
            testCase.verifySize(hist.wheelThrusts, [2, nSteps]);
            testCase.verifySize(hist.kineticEnergyTotal, [nSteps, 1]);

            % Wheel thrusts must never exceed actuator limits
            testCase.verifyGreaterThanOrEqual(min(hist.wheelThrusts, [], 'all'), config.robot.F_min - 1e-12);
            testCase.verifyLessThanOrEqual(max(hist.wheelThrusts, [], 'all'), config.robot.F_max + 1e-12);

            % Heading must settle near final reference (-135 deg)
            finalErr = hist.headingError(end);
            testCase.verifyLessThan(abs(finalErr), deg2rad(2.0));
            testCase.verifyTrue(all(isfinite(hist.kineticEnergyTotal)));
        end
    end
end
