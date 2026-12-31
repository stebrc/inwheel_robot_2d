% main Root entry script for the 2D Differential-Drive Robot simulation.
% Initializes paths relative to this script, loads configuration, instantiates
% the path planner, guidance law, controller, control allocator, robot plant,
% noisy strapdown IMU sensor, range-bearing beacon sensor, multilateration
% estimator, beacon-aided EKF, obstacle field, and simulator orchestrator,
% executes the closed-loop run with estimated-state feedback, and leaves all
% simulation objects and logged history in the base workspace for inspection.

close all; clear; clc;

projectRoot = fileparts(mfilename('fullpath'));
addpath(genpath(projectRoot));

try
    % 1. Load Configuration
    config = init_robot_params();

    % 2. Instantiate Components
    planner = AStarPlanner2D(config.planner, config.obstacles.robot_radius);
    if planner.enabled
        config.robot.x0(1:2) = planner.start_pos;
        config.ekf.x0_hat(1:2) = planner.start_pos;
        path = planner;
    else
        path = SplinePath2D(config.path.waypoints, config.path.ds, config.debug);
    end
    guidance = GuidanceController(config.guidance, config.obstacles);
    controller = ThrustThetaController(config.control);
    allocator = ControlAllocator(config.robot);
    robot = InWheelRobot2D(config.robot);
    imu = IMUSensor2D(config.imu);
    ekf = KalmanFilter2D(config.ekf);
    beacons = RangeBearingSensor2D(config.beacons);
    mlEstimator = MultilaterationEstimator(config.beacons);
    obstacles = ObstacleField2D(config.obstacles);

    % 3. Initialize Orchestrator (closed-loop feedback uses x_hat by default)
    sim = Simulator(config, robot, allocator, controller, path, guidance, ...
        imu, ekf, beacons, mlEstimator, obstacles);

    % 4. Run Simulation & Export Telemetry to Base Workspace
    sim.run();
    results = sim.getHistory();
    path = sim.getActivePath();

    if config.debug
        fprintf('[main] 2D differential-drive path-following simulation finished successfully.\n');
    end
catch ME
    fprintf(2, '[main] Error (%s): %s\n', ME.identifier, ME.message);
    rethrow(ME);
end
