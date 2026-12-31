classdef ObstacleField2DTest < matlab.unittest.TestCase
    % ObstacleField2DTest Unit tests for circular obstacles and reactive avoidance.
    % Covers static obstacle invariance, constant-speed piecewise-constant
    % back-and-forth motion with strict boundary reversals, snapshot-only API,
    % validation errors, guidance thought-process vectors, closing-speed boost
    % and emergency pivot-before-drive deceleration, static obstacle avoidance
    % on a straight path, and closed-loop obstacle avoidance with static +
    % faster factory-like repetitive moving obstacles (both nominal truth
    % feedback and the full default beacon-aided EKF configuration).

    methods (Test)
        function testStaticObstacleStaysAtExactInitialCenter(testCase)
            list = testCase.makeObstacle([3.0; 4.0], 0.5, 0.0, [1.0; 2.0], 2.0, 1.0);
            cfg = testCase.makeConfig(list);
            field = ObstacleField2D(cfg);

            for k = 1:200
                field.advance(0.05);
            end

            snap = field.getSnapshot();
            testCase.verifyEqual(snap.centers, [3.0; 4.0], 'AbsTol', 1e-12);
            testCase.verifyEqual(snap.radii, 0.5, 'AbsTol', 1e-12);

            [isCol, clearance] = field.checkCollision([3.0; 4.0], 0.35);
            testCase.verifyTrue(isCol);
            testCase.verifyLessThan(clearance, 0.0);
            [isColFar, clearFar] = field.checkCollision([0.0; 0.0], 0.35);
            testCase.verifyFalse(isColFar);
            testCase.verifyGreaterThan(clearFar, 0.0);
        end

        function testMovingObstacleConstantSpeedAndBoundaryReversal(testCase)
            center0 = [2.0; -1.0];
            dirVec = [3.0; 4.0];
            uDir = dirVec / norm(dirVec);
            speed = 1.0;
            halfSpan = 0.5;
            dt = 0.1;
            nSteps = 60;

            cfg = testCase.makeConfig(testCase.makeObstacle( ...
                center0, 0.4, speed, dirVec, halfSpan, 1.0));
            field = ObstacleField2D(cfg);

            sHist = zeros(nSteps + 1, 1);
            dHist = zeros(nSteps, 1);
            for k = 1:nSteps
                prevCenter = field.getSnapshot().centers;
                field.advance(dt);
                curCenter = field.getSnapshot().centers;
                delta = curCenter - prevCenter;

                sHist(k + 1) = dot(curCenter - center0, uDir);
                dHist(k) = dot(delta, uDir);

                testCase.verifyEqual(hypot(delta(1), delta(2)), speed * dt, ...
                    'AbsTol', 1e-12);
                testCase.verifyEqual(abs(uDir(1) * delta(2) - uDir(2) * delta(1)), ...
                    0.0, 'AbsTol', 1e-12);
                testCase.verifyLessThanOrEqual(abs(sHist(k + 1)), halfSpan + 1e-12);
            end

            testCase.verifyTrue(any(dHist > 0));
            testCase.verifyTrue(any(dHist < 0));
            for k = 2:nSteps
                if sign(dHist(k)) ~= sign(dHist(k - 1))
                    testCase.verifyEqual(abs(sHist(k)), halfSpan, 'AbsTol', 1e-9);
                end
            end

            % initial_sign = -1 must start motion in the negative line direction
            cfgNeg = testCase.makeConfig(testCase.makeObstacle( ...
                [0.0; 0.0], 0.4, 0.8, [1.0; 0.0], 0.6, -1.0));
            fieldNeg = ObstacleField2D(cfgNeg);
            p0 = fieldNeg.getSnapshot().centers;
            fieldNeg.advance(0.1);
            p1 = fieldNeg.getSnapshot().centers;
            testCase.verifyLessThan(p1(1), p0(1));

            % Omitted initial_sign defaults to +1 along the fixed line direction
            obsDefault = rmfield(testCase.makeObstacle( ...
                [0.0; 0.0], 0.4, 0.8, [1.0; 0.0], 0.6, 1.0), 'initial_sign');
            fieldDefault = ObstacleField2D(testCase.makeConfig(obsDefault));
            q0 = fieldDefault.getSnapshot().centers;
            fieldDefault.advance(0.1);
            q1 = fieldDefault.getSnapshot().centers;
            testCase.verifyGreaterThan(q1(1), q0(1));
        end

        function testSnapshotExposesOnlyCentersAndRadii(testCase)
            list = testCase.makeObstacle([1.0; 1.0], 0.4, 0.0, [1.0; 0.0], 1.0, 1.0);
            list(2) = testCase.makeObstacle([4.0; 2.0], 0.5, 0.4, [0.0; 1.0], 1.5, 1.0);
            cfg = testCase.makeConfig(list);
            field = ObstacleField2D(cfg);

            snap = field.getSnapshot();
            names = fieldnames(snap);
            testCase.verifyEqual(numel(names), 2);
            testCase.verifyTrue(isfield(snap, 'centers'));
            testCase.verifyTrue(isfield(snap, 'radii'));
            forbidden = {'velocity', 'speed', 'direction', ...
                'travel_half_span', 'initial_sign', 'motion'};
            for i = 1:numel(forbidden)
                testCase.verifyFalse(isfield(snap, forbidden{i}));
            end
            testCase.verifySize(snap.centers, [2, 2]);
            testCase.verifySize(snap.radii, [1, 2]);
        end

        function testValidationErrorsAndDisabledField(testCase)
            baseList = testCase.makeObstacle([1.0; 1.0], 0.4, 0.0, [1.0; 0.0], 1.0, 1.0);
            baseCfg = testCase.makeConfig(baseList);

            testCase.verifyError(@() ObstacleField2D(rmfield(baseCfg, 'k_rep')), ...
                'RobotProject:Obstacles:MissingConfig');

            cfg = baseCfg;
            cfg.list(1).radius = 0.0;
            testCase.verifyError(@() ObstacleField2D(cfg), ...
                'RobotProject:Obstacles:InvalidRadius');

            cfg = baseCfg;
            cfg.list(1).speed = -0.1;
            testCase.verifyError(@() ObstacleField2D(cfg), ...
                'RobotProject:Obstacles:InvalidSpeed');

            cfg = baseCfg;
            cfg.list(1).direction = [0.0; 0.0];
            testCase.verifyError(@() ObstacleField2D(cfg), ...
                'RobotProject:Obstacles:InvalidDirection');

            cfg = baseCfg;
            cfg.list(1).travel_half_span = 0.0;
            testCase.verifyError(@() ObstacleField2D(cfg), ...
                'RobotProject:Obstacles:InvalidTravelSpan');

            cfg = baseCfg;
            cfg.list(1).initial_sign = 2.0;
            testCase.verifyError(@() ObstacleField2D(cfg), ...
                'RobotProject:Obstacles:InvalidSign');

            cfg = baseCfg;
            cfg.list(1).center = [1.0; 2.0; 3.0];
            testCase.verifyError(@() ObstacleField2D(cfg), ...
                'RobotProject:Obstacles:InvalidCenter');

            cfgDisabled = baseCfg;
            cfgDisabled.enabled = false;
            fieldDisabled = ObstacleField2D(cfgDisabled);
            snapDisabled = fieldDisabled.getSnapshot();
            testCase.verifyEmpty(snapDisabled.radii);
            [isCol, clearance] = fieldDisabled.checkCollision([1.0; 1.0], 0.35);
            testCase.verifyFalse(isCol);
            testCase.verifyEqual(clearance, Inf);

            % Guidance obstacle optional parameter validation
            path = SplinePath2D([0.0, 0.0; 10.0, 0.0], 0.05, false);
            badObsCfg = baseCfg;
            badObsCfg.closing_speed_gain = -0.1;
            testCase.verifyError(@() GuidanceController( ...
                testCase.makeGuidanceConfig(), badObsCfg), ...
                'PIDProject:Guidance:InvalidValue');
            badObsCfg = baseCfg;
            badObsCfg.max_closing_boost = 0.5;
            testCase.verifyError(@() GuidanceController( ...
                testCase.makeGuidanceConfig(), badObsCfg), ...
                'PIDProject:Guidance:InvalidValue');
            badObsCfg = baseCfg;
            badObsCfg.radial_behind_factor = 1.5;
            testCase.verifyError(@() GuidanceController( ...
                testCase.makeGuidanceConfig(), badObsCfg), ...
                'PIDProject:Guidance:InvalidValue');

            % Invalid obstacle snapshot and optional time step
            guidance = GuidanceController(testCase.makeGuidanceConfig(), baseCfg);
            badSnap = struct('centers', zeros(2, 2), 'radii', [1.0, 1.0, 1.0]);
            testCase.verifyError(@() guidance.compute(zeros(6, 1), path, badSnap), ...
                'PIDProject:Guidance:InvalidObstacleSnapshot');
            validSnap = struct('centers', zeros(2, 0), 'radii', zeros(1, 0));
            testCase.verifyError(@() guidance.compute( ...
                zeros(6, 1), path, validSnap, 0.0), ...
                'PIDProject:Guidance:InvalidTimeStep');
        end

        function testGuidanceThoughtProcessDiagnostics(testCase)
            path = SplinePath2D([0.0, 0.0; 10.0, 0.0], 0.05, false);
            guidance = GuidanceController(testCase.makeGuidanceConfig(), ...
                testCase.makeConfig(testCase.makeObstacle( ...
                [3.0; 0.0], 0.4, 0.0, [1.0; 0.0], 1.0, 1.0)));
            state = [1.0; 0.0; 0.0; 0.0; 0.0; 0.0];

            % Two obstacles: first inside influence_dist, second outside.
            snap = struct( ...
                'centers', [3.0, 6.0; 0.0, 0.0], ...
                'radii', [0.4, 0.4]);
            [cmd, goal, diag] = guidance.compute(state, path, snap);

            testCase.verifyFalse(goal);
            testCase.verifySize(diag.u_los, [2, 1]);
            testCase.verifySize(diag.f_rep_total, [2, 1]);
            testCase.verifySize(diag.f_tan_total, [2, 1]);
            testCase.verifySize(diag.u_blend, [2, 1]);
            testCase.verifySize(diag.activeMask, [1, 2]);
            testCase.verifySize(diag.d_clear, [1, 2]);
            testCase.verifyClass(diag.activeMask, 'logical');
            testCase.verifyEqual(diag.activeMask, [true, false]);

            % Inflated clearances: ||p-c_i|| - (r_i + robot_radius + margin)
            testCase.verifyEqual(diag.d_clear(1), 2.0 - (0.4 + 0.35 + 0.45), ...
                'AbsTol', 1e-12);
            testCase.verifyEqual(diag.d_clear(2), 5.0 - (0.4 + 0.35 + 0.45), ...
                'AbsTol', 1e-12);
            testCase.verifyLessThan(diag.d_clear(1), 2.5);
            testCase.verifyGreaterThan(diag.d_clear(2), 2.5);

            % LOS and blended directions are unit vectors; u_blend matches theta_cmd.
            testCase.verifyEqual(norm(diag.u_los), 1.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(norm(diag.u_blend), 1.0, 'AbsTol', 1e-12);
            testCase.verifyEqual(diag.u_los, [1.0; 0.0], 'AbsTol', 1e-12);
            testCase.verifyEqual(diag.u_blend, ...
                [cos(cmd(2)); sin(cmd(2))], 'AbsTol', 1e-12);

            % Repulsive push is away from obstacle 1 (-x) and tangential detour
            % exists; no contribution from inactive obstacle 2.
            testCase.verifyLessThan(diag.f_rep_total(1), 0.0);
            testCase.verifyGreaterThan(dot(diag.f_rep_total, [-1.0; 0.0]), 0.0);
            testCase.verifyGreaterThan(norm(diag.f_tan_total), 0.0);
            testCase.verifyLessThan(diag.f_tan_total(2), 0.0);

            % Now place both obstacles far away: nominal command and zero forces.
            snapFar = struct( ...
                'centers', [7.0, 9.0; 0.0, 0.0], ...
                'radii', [0.4, 0.4]);
            [cmdFar, ~, diagFar] = guidance.compute(state, path, snapFar);
            testCase.verifyEqual(diagFar.activeMask, [false, false]);
            testCase.verifyEqual(diagFar.f_rep_total, [0.0; 0.0], 'AbsTol', 1e-15);
            testCase.verifyEqual(diagFar.f_tan_total, [0.0; 0.0], 'AbsTol', 1e-15);
            testCase.verifyEqual(diagFar.u_blend, diagFar.u_los, 'AbsTol', 1e-12);
            testCase.verifyEqual(diagFar.u_blend, ...
                [cos(cmdFar(2)); sin(cmdFar(2))], 'AbsTol', 1e-12);

            % No obstacles preserves backward compatibility with empty diagnostics.
            guidNoObs = GuidanceController(testCase.makeGuidanceConfig());
            [cmdNone, ~, diagNone] = guidNoObs.compute(state, path);
            testCase.verifySize(diagNone.activeMask, [1, 0]);
            testCase.verifySize(diagNone.d_clear, [1, 0]);
            testCase.verifyEqual(diagNone.f_rep_total, [0.0; 0.0]);
            testCase.verifyEqual(diagNone.f_tan_total, [0.0; 0.0]);
            testCase.verifyEqual(diagNone.u_blend, ...
                [cos(cmdNone(2)); sin(cmdNone(2))], 'AbsTol', 1e-12);
        end

        function testClosingSpeedBoostUsesOnlySnapshotCenters(testCase)
            path = SplinePath2D([0.0, 0.0; 10.0, 0.0], 0.05, false);
            obs = testCase.makeObstacle([3.0; 0.0], 0.4, 0.0, [1.0; 0.0], 1.0, 1.0);
            obsCfg = testCase.makeConfig(obs);
            state = [1.0; 0.0; 0.0; 0.0; 0.0; 0.0];
            dt = 0.1;

            guidClosing = GuidanceController(testCase.makeGuidanceConfig(), obsCfg);
            guidReceding = GuidanceController(testCase.makeGuidanceConfig(), obsCfg);

            % Seed previous centers so the second call estimates opposite
            % obstacle velocities from snapshot centers only.
            guidClosing.compute(state, path, ...
                struct('centers', [3.1; 0.0], 'radii', 0.4), dt);
            guidReceding.compute(state, path, ...
                struct('centers', [2.9; 0.0], 'radii', 0.4), dt);

            snapNow = struct('centers', [3.0; 0.0], 'radii', 0.4);
            [~, ~, diagClosing] = guidClosing.compute(state, path, snapNow, dt);
            [~, ~, diagReceding] = guidReceding.compute(state, path, snapNow, dt);

            testCase.verifyTrue(diagClosing.activeMask(1));
            testCase.verifyEqual(diagClosing.d_clear, diagReceding.d_clear, ...
                'AbsTol', 1e-12);
            testCase.verifyGreaterThan(norm(diagClosing.f_rep_total), ...
                1.5 * norm(diagReceding.f_rep_total));
            testCase.verifyGreaterThan(norm(diagClosing.f_tan_total), ...
                1.5 * norm(diagReceding.f_tan_total));
        end

        function testEmergencyDecelerationAndPivotBeforeDrive(testCase)
            path = SplinePath2D([0.0, 0.0; 10.0, 0.0], 0.05, false);
            obs = testCase.makeObstacle([2.4; 0.0], 0.4, 0.0, [1.0; 0.0], 1.0, 1.0);
            obsCfg = testCase.makeConfig(obs);
            state = [1.0; 0.0; 0.0; 0.0; 0.0; 0.0];
            snap = struct('centers', [2.4; 0.0], 'radii', 0.4);

            guid = GuidanceController(testCase.makeGuidanceConfig(), obsCfg);
            [cmdTight, ~, diagTight] = guid.compute(state, path, snap);

            % d_clear = 1.4 - (0.4 + 0.35 + 0.45) = 0.20 m, inside both the
            % 0.50 m emergency band and 0.30 m pivot-before-drive band.
            testCase.verifyEqual(diagTight.d_clear(1), 0.20, 'AbsTol', 1e-12);
            testCase.verifyLessThan(cmdTight(1), 0.5 * testCase.makeGuidanceConfig().T_nom);

            % Compare with a farther obstacle (same direction) where there is no
            % emergency braking active.
            snapFar = struct('centers', [3.2; 0.0], 'radii', 0.4);
            [cmdFar, ~, ~] = guid.compute(state, path, snapFar);
            testCase.verifyGreaterThan(cmdFar(1), cmdTight(1));

            % If robot heading is opposite the commanded pivot direction inside
            % pivot_clearance, T_cmd is forced to zero (turn in place first).
            thetaCmd = atan2(diagTight.u_blend(2), diagTight.u_blend(1));
            stateOpp = state;
            stateOpp(3) = thetaCmd + pi;
            [cmdPivot, ~, ~] = guid.compute(stateOpp, path, snap);
            testCase.verifyEqual(cmdPivot(1), 0.0, 'AbsTol', 1e-12);
        end

        function testGuidanceAvoidsStaticObstacleOnStraightPath(testCase)
            config = init_robot_params();
            config.debug = false;
            config.terminal.plot = false;
            config = rmfield(config, {'imu', 'ekf', 'beacons'});
            config.sim.t_end = 20.0;
            config.obstacles.method = 'apf';
            config.path.waypoints = [0.0, 0.0; 10.0, 0.0];
            config.obstacles.enabled = true;
            config.obstacles.list = testCase.makeObstacle( ...
                [5.0; 0.0], 0.4, 0.0, [1.0; 0.0], 1.0, 1.0);

            hist = testCase.runObstacleClosedLoop(config);

            testCase.verifyTrue(hist.goalReached(end));
            testCase.verifyFalse(any(hist.collision));
            testCase.verifyGreaterThan(min(hist.minClearance), 0.0);
            testCase.verifyGreaterThan(max(abs(hist.state(2, :))), 0.5);
            testCase.verifySize(hist.obstacleCenters, [2, 1, numel(hist.t)]);
        end

        function testClosedLoopStaticAndMovingObstaclesZeroCollisions(testCase)
            config = init_robot_params();
            config.debug = false;
            config.terminal.plot = false;
            config = rmfield(config, {'imu', 'ekf', 'beacons'});
            config.obstacles.enabled = true;
            config.obstacles.method = 'apf';

            hist = testCase.runObstacleClosedLoop(config);
            nObs = numel(config.obstacles.list);

            testCase.verifyTrue(hist.goalReached(end));
            testCase.verifyFalse(any(hist.collision));
            testCase.verifyGreaterThanOrEqual(min(hist.minClearance), 0.0);
            testCase.verifySize(hist.obstacleCenters, [2, nObs, numel(hist.t)]);
            testCase.verifyEqual(size(hist.minClearance), [numel(hist.t), 1]);
            testCase.verifyEqual(size(hist.collision), [numel(hist.t), 1]);

            % Guidance thought-process vectors logged at every step.
            nSteps = numel(hist.t);
            testCase.verifySize(hist.guidancePosition, [2, nSteps]);
            testCase.verifySize(hist.guidanceULos, [2, nSteps]);
            testCase.verifySize(hist.guidanceFRep, [2, nSteps]);
            testCase.verifySize(hist.guidanceFTan, [2, nSteps]);
            testCase.verifySize(hist.guidanceUBlend, [2, nSteps]);
            testCase.verifySize(hist.guidanceActiveMask, [nObs, nSteps]);
            testCase.verifySize(hist.guidanceDClear, [nObs, nSteps]);
            testCase.verifyClass(hist.guidanceActiveMask, 'logical');
            testCase.verifyTrue(all(isfinite(hist.guidanceULos(:))));
            testCase.verifyTrue(all(isfinite(hist.guidanceFRep(:))));
            testCase.verifyTrue(all(isfinite(hist.guidanceFTan(:))));
            testCase.verifyTrue(all(isfinite(hist.guidanceUBlend(:))));
            testCase.verifyTrue(all(isfinite(hist.guidanceDClear(:))));

            losNorms = sqrt(sum(hist.guidanceULos.^2, 1));
            blendNorms = sqrt(sum(hist.guidanceUBlend.^2, 1));
            testCase.verifyEqual(losNorms, ones(1, nSteps), 'AbsTol', 1e-12);
            testCase.verifyEqual(blendNorms, ones(1, nSteps), 'AbsTol', 1e-12);
            expectedBlend = [cos(hist.theta_cmd.'); sin(hist.theta_cmd.')];
            testCase.verifyEqual(hist.guidanceUBlend, expectedBlend, 'AbsTol', 1e-12);
            testCase.verifyTrue(any(hist.guidanceActiveMask, 'all'));
            testCase.verifyTrue(any(~hist.guidanceActiveMask, 'all'));
            testCase.verifyTrue(any(sqrt(sum(hist.guidanceFRep.^2, 1)) > 0));
            testCase.verifyTrue(any(sqrt(sum(hist.guidanceFTan.^2, 1)) > 0));

            % First default obstacle is static; moving obstacles must travel.
            testCase.verifyEqual(hist.obstacleCenters(:, 1, end), ...
                hist.obstacleCenters(:, 1, 1), 'AbsTol', 1e-12);
            testCase.verifyGreaterThan( ...
                norm(hist.obstacleCenters(:, 2, end) - hist.obstacleCenters(:, 2, 1), 'fro'), ...
                0.1);
        end

        function testVOConfigurationValidation(testCase)
            arguments
                testCase
            end
            config = init_robot_params();
            testCase.verifyEqual(config.obstacles.method, 'apf');
            for method = ["vo", "apf"]
                config.obstacles.method = method;
                guidance = GuidanceController(config.guidance, config.obstacles);
                testCase.verifyEqual(guidance.method, method);
            end

            config.obstacles.method = 'unknown';
            testCase.verifyError(@() GuidanceController(config.guidance, config.obstacles), ...
                'PIDProject:Guidance:InvalidObstacleMethod');

            config.obstacles.method = 'vo';
            invalidFields = {'vo_time_horizon', 'vo_num_angles', 'vo_speed_scales', ...
                'vo_w_heading', 'vo_w_speed', 'vo_dt_fd', 'vo_planner_buffer'};
            invalidValues = {0, 3.5, [0; 1], -1, Inf, 0, -0.01};
            for k = 1:numel(invalidFields)
                badConfig = config.obstacles;
                badConfig.(invalidFields{k}) = invalidValues{k};
                testCase.verifyError(@() GuidanceController(config.guidance, badConfig), ...
                    'PIDProject:Guidance:InvalidValue', invalidFields{k});
            end
        end

        function testVOEstimatesClosingSpeedFromSnapshots(testCase)
            arguments
                testCase
            end
            config = init_robot_params();
            config.obstacles.method = 'vo';
            config.obstacles.vo_dt_fd = 0.1;
            guidance = GuidanceController(config.guidance, config.obstacles);
            path = SplinePath2D([0.0, 0.0; 25.0, 0.0], 0.05, false);
            state = zeros(6, 1);
            snapshot = struct('centers', [24.2; 0.0], 'radii', 0.4);

            [~, ~, initial] = guidance.compute(state, path, snapshot);
            testCase.verifyFalse(initial.activeMask);
            testCase.verifyEqual(initial.f_rep_total, zeros(2, 1));

            % At -2 m/s this obstacle blocks LOS within the VO horizon,
            % although the current clearance exceeds the influence distance.
            snapshot.centers(1) = 24.0;
            [cmd, ~, closing] = guidance.compute(state, path, snapshot);
            testCase.verifyTrue(closing.activeMask);
            testCase.verifyGreaterThan(closing.d_clear, config.obstacles.influence_dist);
            testCase.verifyEqual(closing.f_rep_total, [-1; 0], 'AbsTol', 1e-12);
            testCase.verifyEqual(closing.f_tan_total, closing.u_blend - closing.u_los);
            testCase.verifyTrue(cmd(1) < config.guidance.T_nom || abs(cmd(2)) > 1e-12);

            guidance.reset();
            [~, ~, resetDiag] = guidance.compute(state, path, snapshot);
            testCase.verifyFalse(resetDiag.activeMask);
        end

        function testVOPlannerBufferChangesPredictionOnly(testCase)
            arguments
                testCase
            end
            config = init_robot_params();
            config.obstacles.method = 'vo';
            path = SplinePath2D([0.0, 0.0; 10.0, 0.0], 0.05, false);
            snapshot = struct('centers', [3.0; 1.50], 'radii', 0.4);
            buffered = GuidanceController(config.guidance, config.obstacles);
            config.obstacles.vo_planner_buffer = 0.0;
            unbuffered = GuidanceController(config.guidance, config.obstacles);

            [cmd, ~, diag] = buffered.compute(zeros(6, 1), path, snapshot);
            [cmdUnbuffered, ~, diagUnbuffered] = unbuffered.compute(zeros(6, 1), path, snapshot);

            expectedClearance = hypot(3.0, 1.50) - ...
                (0.4 + config.obstacles.robot_radius + config.obstacles.safety_margin);
            testCase.verifyEqual(diag.d_clear, expectedClearance, 'AbsTol', 1e-12);
            testCase.verifyEqual(diag.d_clear, diagUnbuffered.d_clear);
            testCase.verifyEqual(diagUnbuffered.f_rep_total, zeros(2, 1));
            testCase.verifyGreaterThan(norm(diag.f_rep_total), 0.0);
            testCase.verifyNotEqual(cmd, cmdUnbuffered);
        end

        function testVOStopsWhenAllCandidatesAreBlocked(testCase)
            arguments
                testCase
            end
            config = init_robot_params();
            config.obstacles.method = 'vo';
            config.obstacles.vo_num_angles = 1;
            guidance = GuidanceController(config.guidance, config.obstacles);
            path = SplinePath2D([0.0, 0.0; 10.0, 0.0], 0.05, false);
            snapshot = struct('centers', [0.5; 0.0], 'radii', 0.4);

            [cmd, ~, diag] = guidance.compute(zeros(6, 1), path, snapshot);
            testCase.verifyEqual(cmd(1), 0);
            testCase.verifyLessThan(diag.d_clear, 0);
            testCase.verifyEqual(diag.u_blend, [-1; 0], 'AbsTol', 1e-12);
        end

        function testVOAvoidsHeadOnAndFastCrossingObstacles(testCase)
            arguments
                testCase
            end
            config = init_robot_params();
            config.debug = false;
            config.terminal.plot = false;
            config.animation.enabled = false;
            config = rmfield(config, {'imu', 'ekf', 'beacons'});
            config.path.waypoints = [0.0, 0.0; 16.0, 0.0];
            config.obstacles.method = 'vo';

            encounters = [
                testCase.makeObstacle([10.0; 0.0], 0.4, 1.4, [-1.0; 0.0], 4.0, 1.0)
                testCase.makeObstacle([8.0; 2.5], 0.4, 1.8, [0.0; -1.0], 5.0, 1.0)
            ];
            labels = {'head-on obstacle', 'fast-crossing obstacle'};
            for k = 1:numel(encounters)
                config.obstacles.list = encounters(k);
                hist = testCase.runObstacleClosedLoop(config);
                label = labels{k};
                testCase.verifyTrue(hist.goalReached(end), label);
                testCase.verifyFalse(any(hist.collision), label);
                testCase.verifyGreaterThanOrEqual(min(hist.minClearance), 0.0, label);
                testCase.verifyEqual(vecnorm(hist.guidanceULos, 2, 1), ...
                    ones(1, numel(hist.t)), 'AbsTol', 1e-12);
                testCase.verifyEqual(vecnorm(hist.guidanceUBlend, 2, 1), ...
                    ones(1, numel(hist.t)), 'AbsTol', 1e-12);
                testCase.verifyTrue(any(vecnorm(hist.guidanceFTan, 2, 1) > 0.1), label);
            end
        end

        function testDefaultVOKeepsTrueClearanceAboveSafetyMargin(testCase)
            arguments
                testCase
            end
            config = init_robot_params();
            config.obstacles.method = 'vo';
            config.debug = false;
            config.terminal.plot = false;
            config.animation.enabled = false;
            hist = testCase.runObstacleClosedLoop(config);

            testCase.verifyTrue(hist.goalReached(end));
            testCase.verifyFalse(any(hist.collision));
            testCase.verifyGreaterThan(min(hist.minClearance), config.obstacles.safety_margin);
        end

        function testAPFClosedLoopWithBeaconAidedEKFZeroCollisions(testCase)
            config = init_robot_params();
            config.debug = false;
            config.terminal.plot = false;
            config.animation.enabled = false;
            config.obstacles.enabled = true;
            config.obstacles.method = 'apf';

            % Noisy IMU, beacon-aided EKF, all three default obstacles,
            % and the live guidance animation disabled.
            hist = testCase.runObstacleClosedLoop(config);

            testCase.verifyTrue(hist.goalReached(end));
            testCase.verifyFalse(any(hist.collision));
            testCase.verifyGreaterThan(min(hist.minClearance), 0.0);
            testCase.verifyLessThan(hist.t(end), config.sim.t_end);
        end
    end

    methods (Access = private)
        function obs = makeObstacle(~, center, radius, speed, direction, halfSpan, initSign)
            obs = struct();
            obs.center = center;
            obs.radius = radius;
            obs.speed = speed;
            obs.direction = direction;
            obs.travel_half_span = halfSpan;
            obs.initial_sign = initSign;
        end

        function cfg = makeConfig(~, list)
            cfg = struct( ...
                'enabled', true, ...
                'robot_radius', 0.35, ...
                'safety_margin', 0.45, ...
                'influence_dist', 2.5, ...
                'k_rep', 1.5, ...
                'debug', false, ...
                'list', list);
        end

        function cfg = makeGuidanceConfig(~)
            cfg = struct( ...
                'L_d', 1.5, ...
                'T_nom', 16.0, ...
                'r_goal', 0.5, ...
                'k_kappa', 2.0, ...
                'k_ey', 0.25, ...
                'useCrossTrackScaling', false, ...
                'debug', false);
        end

        function hist = runObstacleClosedLoop(testCase, config)
            path = SplinePath2D(config.path.waypoints, config.path.ds, false);
            guidance = GuidanceController(config.guidance, config.obstacles);
            controller = ThrustThetaController(config.control);
            allocator = ControlAllocator(config.robot);
            robot = InWheelRobot2D(config.robot);
            obstacles = ObstacleField2D(config.obstacles);

            emptyImu = IMUSensor2D.empty(0, 0);
            emptyEkf = KalmanFilter2D.empty(0, 0);
            emptyBeacons = RangeBearingSensor2D.empty(0, 0);
            emptyMl = MultilaterationEstimator.empty(0, 0);
            sim = Simulator(config, robot, allocator, controller, path, ...
                guidance, emptyImu, emptyEkf, emptyBeacons, emptyMl, obstacles);
            sim.run();
            hist = sim.getHistory();
            testCase.verifyNotEmpty(hist);
        end
    end
end
