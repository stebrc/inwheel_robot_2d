classdef ObstacleField2DTest < matlab.unittest.TestCase
    % ObstacleField2DTest Unit tests for circular obstacles and reactive avoidance.
    % Covers static obstacle invariance, constant-speed piecewise-constant
    % back-and-forth motion with strict boundary reversals, snapshot-only API,
    % validation errors, static obstacle avoidance on a straight path, and
    % closed-loop obstacle avoidance with static + slowly moving obstacles.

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

            % Invalid obstacle snapshot passed to GuidanceController
            path = SplinePath2D([0.0, 0.0; 10.0, 0.0], 0.05, false);
            guidance = GuidanceController(testCase.makeGuidanceConfig(), baseCfg);
            badSnap = struct('centers', zeros(2, 2), 'radii', [1.0, 1.0, 1.0]);
            testCase.verifyError(@() guidance.compute(zeros(6, 1), path, badSnap), ...
                'PIDProject:Guidance:InvalidObstacleSnapshot');
        end

        function testGuidanceAvoidsStaticObstacleOnStraightPath(testCase)
            config = init_robot_params();
            config.debug = false;
            config.terminal.plot = false;
            config = rmfield(config, {'imu', 'ekf', 'beacons'});
            config.sim.t_end = 20.0;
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

            hist = testCase.runObstacleClosedLoop(config);
            nObs = numel(config.obstacles.list);

            testCase.verifyTrue(hist.goalReached(end));
            testCase.verifyFalse(any(hist.collision));
            testCase.verifyGreaterThanOrEqual(min(hist.minClearance), 0.0);
            testCase.verifySize(hist.obstacleCenters, [2, nObs, numel(hist.t)]);
            testCase.verifyEqual(size(hist.minClearance), [numel(hist.t), 1]);
            testCase.verifyEqual(size(hist.collision), [numel(hist.t), 1]);

            % First default obstacle is static; moving obstacles must travel.
            testCase.verifyEqual(hist.obstacleCenters(:, 1, end), ...
                hist.obstacleCenters(:, 1, 1), 'AbsTol', 1e-12);
            testCase.verifyGreaterThan( ...
                norm(hist.obstacleCenters(:, 2, end) - hist.obstacleCenters(:, 2, 1), 'fro'), ...
                0.1);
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
