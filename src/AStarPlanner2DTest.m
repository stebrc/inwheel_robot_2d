classdef AStarPlanner2DTest < matlab.unittest.TestCase
    % AStarPlanner2DTest Grid geometry, replanning, and final pose alignment.

    methods (Test)
        function testEmptyGridReturnsStraightRoute(testCase)
            arguments
                testCase
            end
            planner = AStarPlanner2D();
            start = [0.13; -0.07];
            goal = [8.14; 2.23; pi/3];
            result = planner.plan(start, goal, struct());

            testCase.verifyTrue(result.success);
            testCase.verifyEqual(result.path, [start, goal(1:2)]);
            testCase.verifyEqual(result.path_length, norm(goal(1:2) - start), 'AbsTol', 1e-12);
            testCase.verifyEqual(result.end_yaw, goal(3));
        end

        function testStaticDiskRequiresClearDetour(testCase)
            arguments
                testCase
            end
            config = init_robot_params();
            snapshot = struct('centers', [4; 0], 'radii', 0.6);
            start = [0; 0];
            goal = [8; 0; pi/2];
            for smooth = [false, true]
                config.planner.smooth_path = smooth;
                planner = AStarPlanner2D(config.planner, config.obstacles.robot_radius);
                result = planner.plan(start, goal, snapshot);
                testCase.assertTrue(result.success);
                testCase.verifyEqual(result.path(:, [1, end]), [start, goal(1:2)], 'AbsTol', 1e-12);
                testCase.verifyGreaterThan(result.path_length, 8);
                testCase.verifyGreaterThan(result.grid_nodes_expanded, 0);
                testCase.verifyFalse(planner.remainingPathBlocked(result.path, snapshot));

                % Independently check the closest point on every segment.
                a = result.path(:, 1:end-1);
                d = diff(result.path, 1, 2);
                offset = snapshot.centers - a;
                f = max(0, min(1, sum(offset .* d, 1) ./ sum(d.^2, 1)));
                radius = snapshot.radii + config.obstacles.robot_radius + config.planner.inflate_margin;
                testCase.verifyGreaterThan(min(vecnorm(offset - d .* f, 2, 1)), radius);
            end
        end

        function testBlockedGridFailsAndOccupiedEndpointSnaps(testCase)
            arguments
                testCase
            end
            planner = AStarPlanner2D();
            goal = [8; 0; 0];
            snapshot = struct('centers', [0; 0], 'radii', 100);
            result = planner.plan([0; 0], goal, snapshot);
            testCase.verifyFalse(result.success);
            testCase.verifyEmpty(result.path);

            narrowGrid = AStarPlanner2D(struct('grid_bounds', [-1; 9; -0.4; 0.4], ...
                'end_pose', goal));
            wall = struct('centers', [4; 0], 'radii', 0.4);
            disconnected = narrowGrid.plan([0; 0], goal, wall);
            testCase.verifyFalse(disconnected.success);
            testCase.verifyGreaterThan(disconnected.grid_nodes_expanded, 0);

            snapshot.radii = 0.40;
            result = planner.plan([0; 0], goal, snapshot);
            testCase.assertTrue(result.success);
            testCase.verifyGreaterThan(norm(result.path(:, 1)), ...
                snapshot.radii + planner.robot_radius + planner.inflate_margin);
            testCase.verifyEqual(result.path(:, end), goal(1:2), 'AbsTol', 1e-12);
        end

        function testInvalidConfigAndSnapshot(testCase)
            arguments
                testCase
            end
            fields = {'mode', 'resolution', 'grid_bounds', 'start_pos', ...
                'end_pose', 'replan_period', 'smooth_path', 'goal_pos_tol', 'goal_yaw_tol', ...
                'inflate_margin', 'require_goal_yaw'};
            values = {'continuous', 0, [1; 0; -1; 1], [1, 0], [1; 0], ...
                NaN, 1, 0, 4, -0.05, 1};
            for k = 1:numel(fields)
                config = struct(fields{k}, values{k});
                testCase.verifyError(@() AStarPlanner2D(config), 'AStarPlanner2D:InvalidConfig', fields{k});
            end
            planner = AStarPlanner2D();
            snapshot = struct('centers', zeros(2, 2), 'radii', 0.5);
            testCase.verifyError(@() planner.plan([0; 0], [8; 0; 0], snapshot), ...
                'AStarPlanner2D:InvalidSnapshot');
        end

        function testPolylineQueriesAndTerminalAlignment(testCase)
            arguments
                testCase
            end
            path = PolylinePath2D([0, 2, 2; 0, 0, 3], [2; 3; pi/2], 0.35, deg2rad(5));
            [~, s] = path.projectClosestPoint([1.5; -0.2]);
            [point, lookahead] = path.getLookaheadPoint(s, 1.0);
            testCase.verifyEqual(lookahead, 2.5, 'AbsTol', 1e-12);
            testCase.verifyEqual(point, [2; 0.5], 'AbsTol', 1e-12);

            guidance = GuidanceController();
            state = [2; 2.9; 0; 0; 0; 0];
            [command, reached] = guidance.compute(state, path);
            testCase.verifyFalse(reached);
            testCase.verifyEqual(command, [0; pi/2]);
            state(3) = pi/2 + 2*pi;
            [~, reached] = guidance.compute(state, path);
            testCase.verifyTrue(reached);
        end

        function testMovingObstacleTriggersOnlineRouteChangeAndBothModesReachPose(testCase)
            arguments
                testCase
            end
            config = init_robot_params();
            config = rmfield(config, {'imu', 'ekf', 'beacons'});
            config.debug = false;
            config.animation.enabled = false;
            config.terminal.plot = false;
            config.sim.t_end = 25.0;
            config.planner.end_pose = [10; 0; pi/4];
            config.planner.require_goal_yaw = true;
            % Keep the periodic interval longer than the run to isolate the
            % obstruction trigger in the online case.
            config.planner.replan_period = 30.0;
            config.obstacles.list = struct('center', [5; 2.8], 'radius', 0.4, ...
                'speed', 0.8, 'direction', [0; -1], 'travel_half_span', 3.2, ...
                'initial_sign', 1);

            for mode = ["offline", "online"]
                config.planner.mode = mode;
                planner = AStarPlanner2D(config.planner, config.obstacles.robot_radius);
                sim = Simulator(config, InWheelRobot2D(config.robot), ...
                    ControlAllocator(config.robot), ThrustThetaController(config.control), ...
                    planner, GuidanceController(config.guidance, config.obstacles));
                sim.run();
                history = sim.getHistory();
                summary = history.planner.summary;
                testCase.verifyTrue(history.goalReached(end), char(mode));
                testCase.verifyFalse(any(history.collision), char(mode));
                testCase.verifyLessThanOrEqual(summary.final_position_error, planner.goal_pos_tol);
                testCase.verifyLessThanOrEqual(summary.final_heading_error_deg, rad2deg(planner.goal_yaw_tol));

                attempts = history.planner.attempts;
                testCase.verifyEqual(attempts(1).path, [0, 10; 0, 0], 'AbsTol', 1e-12);
                if mode == "offline"
                    testCase.verifyEqual(summary.replan_count, 0);
                    activePath = sim.getActivePath();
                    testCase.verifyEqual(activePath.waypoints, attempts(1).path.');
                else
                    changed = [attempts.trigger] == "obstruction" & [attempts.success];
                    testCase.assertTrue(any(changed));
                    routes = [attempts(changed).path];
                    testCase.verifyGreaterThan(max(abs(routes(2, :))), 0.5);
                    testCase.verifyGreaterThan(summary.avg_replan_ms, 0.0);
                end
            end
        end

        function testDefaultRunStopsStrictlyInsidePositionTolerance(testCase)
            arguments
                testCase
            end
            config = init_robot_params();
            config = rmfield(config, {'imu', 'ekf', 'beacons'});
            config.debug = false;
            config.terminal.plot = false;
            config.animation.enabled = false;
            config.obstacles.enabled = false;
            config.sim.t_end = 0.1;
            config.planner.goal_pos_tol = 0.25;
            config.planner.end_pose = [0.25; 0; pi/2];
            planner = AStarPlanner2D(config.planner, config.obstacles.robot_radius);
            sim = Simulator(config, InWheelRobot2D(config.robot), ...
                ControlAllocator(config.robot), ThrustThetaController(config.control), ...
                planner, GuidanceController(config.guidance, config.obstacles));
            sim.run();

            history = sim.getHistory();
            summary = history.planner.summary;
            testCase.assertNumElements(history.t, 2);
            testCase.verifyEqual(history.goalReached(:), [false; true]);
            testCase.verifyEqual(history.T_cmd(end), 0.0);
            testCase.verifyLessThan(summary.feedback_position_error, planner.goal_pos_tol);
            testCase.verifyGreaterThan(summary.feedback_heading_error_deg, rad2deg(planner.goal_yaw_tol));
        end

        function testPeriodicReplanUsesCurrentPosition(testCase)
            arguments
                testCase
            end
            config = init_robot_params();
            config = rmfield(config, {'imu', 'ekf', 'beacons'});
            config.debug = false;
            config.terminal.plot = false;
            config.animation.enabled = false;
            config.obstacles.enabled = false;
            config.sim.t_end = 0.22;
            config.planner.replan_period = 0.10;
            planner = AStarPlanner2D(config.planner, config.obstacles.robot_radius);
            sim = Simulator(config, InWheelRobot2D(config.robot), ...
                ControlAllocator(config.robot), ThrustThetaController(config.control), ...
                planner, GuidanceController(config.guidance, config.obstacles));
            sim.run();
            history = sim.getHistory();
            attempts = history.planner.attempts;
            testCase.assertEqual([attempts.trigger], ["initial", "periodic", "periodic"]);
            testCase.verifyEqual([attempts.time], [0, 0.10, 0.20], 'AbsTol', 1e-12);
            for attempt = attempts(2:end)
                index = find(abs(history.t - attempt.time) < 1e-12, 1);
                testCase.verifyEqual(attempt.path(:, 1), history.guidancePosition(:, index), ...
                    'AbsTol', 1e-12);
            end
        end
    end
end
