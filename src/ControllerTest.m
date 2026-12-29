classdef ControllerTest < matlab.unittest.TestCase
    % ControllerTest Unit tests for ThrustThetaController.
    % Covers heading wrap-around across +-pi, P/I/D actions, derivative kick
    % suppression, anti-windup clamping, speed PID mode, and error handling.

    properties
        Config struct = struct()
    end

    methods (TestMethodSetup)
        function setupConfig(testCase)
            testCase.Config = struct( ...
                'Kp_psi', 10.0, ...
                'Ki_psi', 0.0, ...
                'Kd_psi', 0.0, ...
                'Kp_u', 15.0, ...
                'Ki_u', 2.0, ...
                'Kd_u', 0.0, ...
                'Fx_limit', 80.0, ...
                'tau_limit', 100.0, ...
                'integral_limit_psi', 2.0, ...
                'integral_limit_u', 5.0, ...
                'enableAntiWindup', true, ...
                'debug', false);
        end
    end

    methods (Test)
        function testHeadingWrapAroundPositiveToNegative(testCase)
            % +179 deg to -179 deg must yield +2 deg error (NOT -358 deg)
            ctrl = ThrustThetaController(testCase.Config);
            state = [0.0; 0.0; deg2rad(179.0); 0.0; 0.0; 0.0];
            thetaCmd = deg2rad(-179.0);

            [wrench, diag] = ctrl.compute(state, 10.0, thetaCmd, 0.05);
            expectedErr = deg2rad(2.0);

            testCase.verifyEqual(diag.e_psi, expectedErr, 'AbsTol', 1e-12);
            testCase.verifyEqual(wrench(1), 10.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(wrench(2), 10.0 * expectedErr, 'AbsTol', 1e-12);
        end

        function testHeadingWrapAroundNegativeToPositive(testCase)
            % -179 deg to +179 deg must yield -2 deg error (NOT +358 deg)
            ctrl = ThrustThetaController(testCase.Config);
            state = [0.0; 0.0; deg2rad(-179.0); 0.0; 0.0; 0.0];
            thetaCmd = deg2rad(179.0);

            [wrench, diag] = ctrl.compute(state, 0.0, thetaCmd, 0.05);
            expectedErr = deg2rad(-2.0);

            testCase.verifyEqual(diag.e_psi, expectedErr, 'AbsTol', 1e-12);
            testCase.verifyEqual(wrench(2), 10.0 * expectedErr, 'AbsTol', 1e-12);
        end

        function testWrapAngleToPiMultiTurn(testCase)
            angles = [3*pi, -5*pi/2, 2*pi + deg2rad(15), deg2rad(-358)];
            wrapped = ThrustThetaController.wrapAngleToPi(angles);
            expected = [pi, -pi/2, deg2rad(15), deg2rad(2)];
            % Check cosine/sine equivalence for +-pi boundary
            testCase.verifyEqual(cos(wrapped), cos(expected), 'AbsTol', 1e-12);
            testCase.verifyEqual(sin(wrapped), sin(expected), 'AbsTol', 1e-12);
            testCase.verifyLessThanOrEqual(max(abs(wrapped)), pi + 1e-12);
        end

        function testDerivativeActionAndKickSuppression(testCase)
            cfg = testCase.Config;
            cfg.Kp_psi = 0.0;
            cfg.Kd_psi = 2.0;
            ctrl = ThrustThetaController(cfg);

            dt = 0.1;
            s1 = [0; 0; deg2rad(179); 0; 0; 0];
            [w1, ~] = ctrl.compute(s1, 0.0, deg2rad(-179), dt);
            testCase.verifyEqual(w1(2), 0.0, 'AbsTol', 1e-12); % First step kick suppressed

            % Error moves from +2 deg to +4 deg -> dErr = +2 deg, D = 2 * deg2rad(2)/0.1
            s2 = [0; 0; deg2rad(177); 0; 0; 0];
            [w2, ~] = ctrl.compute(s2, 0.0, deg2rad(-179), dt);
            testCase.verifyEqual(w2(2), 2.0 * deg2rad(2.0) / dt, 'AbsTol', 1e-12);
        end

        function testHeadingAntiWindupIntegralAndTorqueClamp(testCase)
            % Integral clamp with unsaturated torque
            cfg = testCase.Config;
            cfg.Kp_psi = 0.0;
            cfg.Ki_psi = 1.0;
            cfg.integral_limit_psi = 0.4;
            ctrl = ThrustThetaController(cfg);

            s = [0; 0; 0; 0; 0; 0];
            for k = 1:10
                w = ctrl.compute(s, 0.0, 1.0, 0.1);
            end
            testCase.verifyEqual(ctrl.getHeadingIntegral(), 0.4, 'AbsTol', 1e-12);
            testCase.verifyEqual(w(2), 0.4, 'AbsTol', 1e-12);

            % Conditional integration under torque saturation
            cfgAW = testCase.Config;
            cfgAW.Kp_psi = 20.0;
            cfgAW.Ki_psi = 5.0;
            cfgAW.tau_limit = 5.0;
            cfgAW.enableAntiWindup = true;
            ctrlAW = ThrustThetaController(cfgAW);

            cfgNoAW = cfgAW;
            cfgNoAW.enableAntiWindup = false;
            ctrlNoAW = ThrustThetaController(cfgNoAW);

            for k = 1:5
                wAW = ctrlAW.compute(s, 0.0, 1.0, 0.1);
                wNoAW = ctrlNoAW.compute(s, 0.0, 1.0, 0.1);
            end
            testCase.verifyEqual(wAW(2), 5.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(wNoAW(2), 5.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(ctrlAW.getHeadingIntegral(), 0.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(ctrlNoAW.getHeadingIntegral(), 0.5, 'AbsTol', 1e-12);
        end

        function testSpeedControlModeAndForceClamp(testCase)
            ctrl = ThrustThetaController(testCase.Config);
            s = [0; 0; 0; 1.0; 0; 0]; % u = 1.0 m/s
            [w, diag] = ctrl.computeFromSpeed(s, 2.0, 0.0, 0.1); % e_u = 1.0

            % Fx = Kp_u * 1.0 + Ki_u * (1.0 * 0.1) = 15.0 + 0.2 = 15.2 N
            testCase.verifyEqual(diag.e_u, 1.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(w(1), 15.2, 'AbsTol', 1e-12);

            % Verify thrust clamp in compute()
            wClamp = ctrl.compute(s, 200.0, 0.0, 0.1);
            testCase.verifyEqual(wClamp(1), testCase.Config.Fx_limit, 'AbsTol', 1e-12);
        end

        function testResetAndValidationErrors(testCase)
            cfg = testCase.Config;
            cfg.Ki_psi = 1.0;
            ctrl = ThrustThetaController(cfg);
            ctrl.compute(zeros(6, 1), 0.0, 1.0, 0.1);
            ctrl.computeFromSpeed(zeros(6, 1), 2.0, 0.0, 0.1);
            ctrl.reset();
            testCase.verifyEqual(ctrl.getHeadingIntegral(), 0.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(ctrl.getSpeedIntegral(), 0.0, 'AbsTol', 1e-12);

            badCfg = rmfield(testCase.Config, 'Kp_psi');
            testCase.verifyError(@() ThrustThetaController(badCfg), 'PIDProject:Controller:MissingConfig');

            badCfg = testCase.Config;
            badCfg.Kp_psi = -1.0;
            testCase.verifyError(@() ThrustThetaController(badCfg), 'PIDProject:Controller:InvalidValue');

            badCfg = testCase.Config;
            badCfg.tau_limit = 0.0;
            testCase.verifyError(@() ThrustThetaController(badCfg), 'PIDProject:Controller:InvalidValue');

            testCase.verifyError(@() ctrl.compute([0; 0; 0], 1.0, 0.0, 0.1), ?MException);
            testCase.verifyError(@() ctrl.compute(zeros(6, 1), 1.0, 0.0, 0.0), ?MException);
        end
    end
end
