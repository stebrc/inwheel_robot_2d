function main()
    % main Root entry point for the 2D Differential-Drive Robot simulation.
    % Initializes paths relative to this file, loads configuration,
    % instantiates the robot plant, control allocator, controller, and
    % simulator orchestrator, and executes the closed-loop run.

    rootPath = fileparts(mfilename('fullpath'));
    addpath(genpath(rootPath));

    try
        % 1. Load Configuration
        config = init_robot_params();

        % 2. Instantiate Components
        robot = InWheelRobot2D(config.robot);
        allocator = ControlAllocator(config.robot);
        controller = ThrustThetaController(config.control);

        % 3. Initialize Orchestrator
        simulator = Simulator(config, robot, allocator, controller);

        % 4. Run Simulation
        simulator.run();

        if config.debug
            fprintf('[main] 2D differential-drive robot simulation finished successfully.\n');
        end
    catch ME
        fprintf(2, '[main] Error (%s): %s\n', ME.identifier, ME.message);
        rethrow(ME);
    end
end
