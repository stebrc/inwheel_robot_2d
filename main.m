function main()
    % main Root entry point for the 2D Differential-Drive Robot simulation.
    % Initializes paths relative to this file, loads configuration,
    % instantiates the spline path, guidance law, controller, control allocator,
    % robot plant, and simulator orchestrator, and executes the closed-loop run.

    rootPath = fileparts(mfilename('fullpath'));
    addpath(genpath(rootPath));

    try
        % 1. Load Configuration
        config = init_robot_params();

        % 2. Instantiate Components
        path = SplinePath2D(config.path.waypoints, config.path.ds, config.debug);
        guidance = GuidanceController(config.guidance);
        controller = ThrustThetaController(config.control);
        allocator = ControlAllocator(config.robot);
        robot = InWheelRobot2D(config.robot);

        % 3. Initialize Orchestrator
        simulator = Simulator(config, robot, allocator, controller, path, guidance);

        % 4. Run Simulation
        simulator.run();

        if config.debug
            fprintf('[main] 2D differential-drive path-following simulation finished successfully.\n');
        end
    catch ME
        fprintf(2, '[main] Error (%s): %s\n', ME.identifier, ME.message);
        rethrow(ME);
    end
end
