classdef AllocatorTest < matlab.unittest.TestCase
    % AllocatorTest Unit tests for ControlAllocator.
    % Covers exact mixer equations, round-trip allocation/inversion, saturation
    % clamping, edge cases, and invalid configuration/dimension errors.

    properties
        Config struct = struct()
    end

    methods (TestMethodSetup)
        function setupConfig(testCase)
            testCase.Config = struct( ...
                'L', 0.50, ...
                'F_min', -40.0, ...
                'F_max', 40.0, ...
                'debug', false);
        end
    end

    methods (Test)
        function testExactMixerEquations(testCase)
            alloc = ControlAllocator(testCase.Config);

            % Desired F_x = 20 N, tau_z = 5 N*m, L = 0.5 m -> L/2 = 0.25 m
            % F_L = 0.5 * (20 - 5/0.25) = 0 N
            % F_R = 0.5 * (20 + 5/0.25) = 20 N
            [F, isSat] = alloc.allocate([20.0; 5.0]);
            testCase.verifyEqual(F, [0.0; 20.0], 'AbsTol', 1e-12);
            testCase.verifyFalse(isSat);
        end

        function testAllocationRoundTripUnsaturated(testCase)
            alloc = ControlAllocator(testCase.Config);
            testWrenches = [
                [0.0; 0.0], ...
                [30.0; 0.0], ...
                [0.0; 10.0], ...
                [25.0; -7.5], ...
                [-18.0; 6.0]
            ];

            for i = 1:size(testWrenches, 2)
                wCmd = testWrenches(:, i);
                [F, isSat] = alloc.allocate(wCmd);
                wActual = alloc.invert(F);

                testCase.verifyFalse(isSat);
                testCase.verifyEqual(wActual, wCmd, 'AbsTol', 1e-12);
            end
        end

        function testMixerMatrixInverseIdentity(testCase)
            alloc = ControlAllocator(testCase.Config);
            m = alloc.getMixerMatrices();
            testCase.verifyEqual(m.B * m.Binv, eye(2), 'AbsTol', 1e-12);
            testCase.verifyEqual(m.Binv * m.B, eye(2), 'AbsTol', 1e-12);
        end

        function testSaturationClampingAndActualWrench(testCase)
            alloc = ControlAllocator(testCase.Config);

            % Raw: F_L = 0.5*(60 - 15/0.25) = 0 N, F_R = 0.5*(60 + 15/0.25) = 60 N (clamped to 40)
            [F, isSat] = alloc.allocate([60.0; 15.0]);
            testCase.verifyTrue(isSat);
            testCase.verifyEqual(F, [0.0; 40.0], 'AbsTol', 1e-12);

            % Actual wrench after saturation: Fx = 0+40 = 40 N, tau_z = 0.25*(40-0) = 10 N*m
            wActual = alloc.invert(F);
            testCase.verifyEqual(wActual, [40.0; 10.0], 'AbsTol', 1e-12);

            % Both wheels saturated negative
            [FNeg, isSatNeg] = alloc.allocate([-120.0; 0.0]);
            testCase.verifyTrue(isSatNeg);
            testCase.verifyEqual(FNeg, [-40.0; -40.0], 'AbsTol', 1e-12);
            testCase.verifyEqual(alloc.invert(FNeg), [-80.0; 0.0], 'AbsTol', 1e-12);
        end

        function testAsymmetricSaturationLimits(testCase)
            cfg = testCase.Config;
            cfg.F_min = -10.0;
            cfg.F_max = 30.0;
            alloc = ControlAllocator(cfg);

            [F, isSat] = alloc.allocate([0.0; 10.0]); % Raw: [-20; 20]
            testCase.verifyTrue(isSat);
            testCase.verifyEqual(F, [-10.0; 20.0], 'AbsTol', 1e-12);
            testCase.verifyEqual(alloc.invert(F), [10.0; 7.5], 'AbsTol', 1e-12);
        end

        function testValidationAndDimensionErrors(testCase)
            badCfg = rmfield(testCase.Config, 'L');
            testCase.verifyError(@() ControlAllocator(badCfg), 'PIDProject:Allocator:MissingConfig');

            badCfg = testCase.Config;
            badCfg.L = 0.0;
            testCase.verifyError(@() ControlAllocator(badCfg), 'PIDProject:Allocator:InvalidTrackWidth');

            badCfg = testCase.Config;
            badCfg.F_min = 10.0;
            badCfg.F_max = 10.0;
            testCase.verifyError(@() ControlAllocator(badCfg), 'PIDProject:Allocator:InvalidLimits');

            alloc = ControlAllocator(testCase.Config);
            testCase.verifyError(@() alloc.allocate(10.0), ?MException);
            testCase.verifyError(@() alloc.allocate([10.0, 5.0]), ?MException);
            testCase.verifyError(@() alloc.invert([1.0; 2.0; 3.0]), ?MException);
            testCase.verifyError(@() alloc.allocate([NaN; 0.0]), ?MException);
        end
    end
end
