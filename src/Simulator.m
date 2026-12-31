classdef Simulator < handle
    % Simulator Orchestrates closed-loop 2D differential-drive robot simulation.
    %
    % Supports two modes:
    %   1. Path-following guidance mode (when SplinePath2D and GuidanceController
    %      are provided):
    %        Waypoints -> SplinePath2D -> GuidanceController -> (T_cmd, theta_cmd)
    %        -> ThrustThetaController -> ControlAllocator -> InWheelRobot2D
    %      Terminates early once the final waypoint is reached within r_goal.
    %   2. Legacy command-schedule mode (when path and guidance are omitted):
    %        (T_ref, theta_ref) schedule -> ThrustThetaController -> ControlAllocator
    %        -> InWheelRobot2D
    %
    % A noisy strapdown IMU (IMUSensor2D) and EKF (KalmanFilter2D) may be
    % supplied explicitly or instantiated automatically from config.imu and
    % config.ekf. The EKF predicts every dt using ONLY noisy IMU measurements.
    % When config.beacons.enabled is true, a fixed beacon array
    % (RangeBearingSensor2D) is sampled every config.beacons.update_period,
    % a global position fix is computed by MultilaterationEstimator (NLLS with
    % analytical covariance propagation), and KalmanFilter2D.updatePosition is
    % applied with the propagated covariance R_pos. When config.beacons.enabled
    % is false, the EKF is IMU-only dead reckoning and its estimate drifts.
    % When config.ekf.enabled is true, GuidanceController and
    % ThrustThetaController consume the estimated state x_hat; when false they
    % consume x_true. When obstacles are enabled, ObstacleField2D advances every
    % dt and ONLY its instantaneous snapshot (centers, radii) plus dt is passed
    % to GuidanceController, keeping guidance completely agnostic to the
    % obstacle motion law (dt only supports finite-difference closing speed).
    %
    % Logs pose, velocities, EKF estimate x_hat, estimation error e_est,
    % covariance diagonal diag(P), raw IMU measurements, multilateration fixes
    % p_ml, propagated covariance diag(R_pos), position innovations, obstacle
    % center history (2xMxN), minimum true obstacle clearance [m], and
    % collision flags, plus commands, course angle (chi), sideslip angle (beta),
    % path tangent angle (theta_p), cross-track error (e_y), heading error
    % (e_psi), arc-length progress, look-ahead targets, signed curvature
    % (kappa), wrenches, wheel thrusts, kinetic energy, and the exact guidance
    % thought-process vectors (u_los, f_rep_total, f_tan_total, u_blend,
    % activeMask, d_clear). Post-run diagnostics and live guidance animation
    % are gated by config.terminal.plot and config.animation.enabled.
    %
    % References:
    %   Fossen, T. I. (2021). Handbook of Marine Craft Hydrodynamics and
    %       Motion Control (2nd ed.). Wiley.
    %   Groves, P. D. (2013). Principles of GNSS, Inertial, and Multisensor
    %       Integrated Navigation Systems (2nd ed.). Artech House.
    %   Maybeck, P. S. (1979). Stochastic Models, Estimation, and Control,
    %       Vol. 1. Academic Press.
    %   Coulter, R. C. (1992). Implementation of the Pure Pursuit Path
    %       Tracking Algorithm. CMU-RI-TR-92-01, Carnegie Mellon University.
    %   Siegwart, R., Nourbakhsh, I. R., & Scaramuzza, D. (2011).
    %       Introduction to Autonomous Mobile Robots (2nd ed.). MIT Press.
    %   Khatib, O. (1986). Real-Time Obstacle Avoidance for Manipulators and
    %       Mobile Robots. The International Journal of Robotics Research,
    %       5(1), 90-98.

    properties (Access = private)
        config struct = struct()
        robot InWheelRobot2D = InWheelRobot2D.empty(0, 0)
        allocator ControlAllocator = ControlAllocator.empty(0, 0)
        controller ThrustThetaController = ThrustThetaController.empty(0, 0)
        path = SplinePath2D.empty(0, 0)
        planner AStarPlanner2D = AStarPlanner2D.empty(0, 0)
        guidance GuidanceController = GuidanceController.empty(0, 0)
        imu IMUSensor2D = IMUSensor2D.empty(0, 0)
        ekf KalmanFilter2D = KalmanFilter2D.empty(0, 0)
        beacons RangeBearingSensor2D = RangeBearingSensor2D.empty(0, 0)
        mlEstimator MultilaterationEstimator = MultilaterationEstimator.empty(0, 0)
        obstacles ObstacleField2D = ObstacleField2D.empty(0, 0)
        useGuidance (1,1) logical = false
        hasIMU (1,1) logical = false
        hasEKF (1,1) logical = false
        hasBeacons (1,1) logical = false
        hasObstacles (1,1) logical = false
        stepsPerBeaconUpdate (1,1) double {mustBeFinite, mustBePositive, mustBeInteger} = 1
        animationConfig struct = struct()
        history struct = struct()
    end

    methods
        function obj = Simulator(config, robot, allocator, controller, path, guidance, imu, ekf, beacons, mlEstimator, obstacles)
            % Simulator Constructor.
            % A SplinePath2D or AStarPlanner2D and a GuidanceController enable path following.
            % Optional arguments imu (IMUSensor2D) and ekf (KalmanFilter2D)
            % enable noisy-IMU EKF closed loop when both are supplied.
            % Optional arguments beacons (RangeBearingSensor2D) and mlEstimator
            % (MultilaterationEstimator) enable beacon-aided global position
            % updates when both are supplied and config.beacons.enabled is true.
            % Optional argument obstacles (ObstacleField2D) enables obstacle
            % avoidance; when omitted it is instantiated automatically from
            % config.obstacles when config.obstacles.enabled is true.
            arguments
                config (1,1) struct
                robot (1,1) InWheelRobot2D
                allocator (1,1) ControlAllocator
                controller (1,1) ThrustThetaController
                path = SplinePath2D.empty(0, 0)
                guidance GuidanceController = GuidanceController.empty(0, 0)
                imu IMUSensor2D = IMUSensor2D.empty(0, 0)
                ekf KalmanFilter2D = KalmanFilter2D.empty(0, 0)
                beacons RangeBearingSensor2D = RangeBearingSensor2D.empty(0, 0)
                mlEstimator MultilaterationEstimator = MultilaterationEstimator.empty(0, 0)
                obstacles ObstacleField2D = ObstacleField2D.empty(0, 0)
            end

            hasPath = ~isempty(path);
            hasGuidance = ~isempty(guidance);
            isPlanner = isa(path, 'AStarPlanner2D');
            if hasPath ~= hasGuidance || (~isPlanner && ~isa(path, 'SplinePath2D'))
                error('PIDProject:Simulator:InvalidGuidanceConfig', ...
                    'Path following requires a SplinePath2D or AStarPlanner2D and a GuidanceController.');
            end
            if hasPath && (~isscalar(path) || ~isscalar(guidance))
                error('PIDProject:Simulator:InvalidGuidanceConfig', ...
                    'path and guidance must each be scalar objects.');
            end
            obj.useGuidance = hasPath && hasGuidance;
            if isPlanner
                if ~path.enabled
                    error('PIDProject:Simulator:InvalidGuidanceConfig', 'The supplied A* planner must be enabled.');
                end
                obj.planner = path;
            end

            hasImuArg = ~isempty(imu);
            hasEkfArg = ~isempty(ekf);
            if hasImuArg ~= hasEkfArg
                error('PIDProject:Simulator:InvalidSensorConfig', ...
                    'IMUSensor2D and KalmanFilter2D must be provided together.');
            end
            if hasImuArg
                if ~isscalar(imu) || ~isscalar(ekf)
                    error('PIDProject:Simulator:InvalidSensorConfig', ...
                        'imu and ekf must each be scalar objects.');
                end
                obj.imu = imu;
                obj.ekf = ekf;
                obj.hasIMU = true;
                obj.hasEKF = true;
            else
                cfgHasImu = isfield(config, 'imu') && isstruct(config.imu);
                cfgHasEkf = isfield(config, 'ekf') && isstruct(config.ekf);
                if cfgHasImu && cfgHasEkf
                    obj.imu = IMUSensor2D(config.imu);
                    obj.ekf = KalmanFilter2D(config.ekf);
                    obj.hasIMU = true;
                    obj.hasEKF = true;
                elseif cfgHasImu || cfgHasEkf
                    error('PIDProject:Simulator:InvalidSensorConfig', ...
                        'config must define both config.imu and config.ekf when no sensor objects are passed.');
                end
            end

            hasBeaconArg = ~isempty(beacons);
            hasEstimatorArg = ~isempty(mlEstimator);
            if hasBeaconArg ~= hasEstimatorArg
                error('PIDProject:Simulator:InvalidBeaconConfig', ...
                    'RangeBearingSensor2D and MultilaterationEstimator must be provided together.');
            end
            if hasBeaconArg
                if ~isscalar(beacons) || ~isscalar(mlEstimator)
                    error('PIDProject:Simulator:InvalidBeaconConfig', ...
                        'beacons and mlEstimator must each be scalar objects.');
                end
                obj.beacons = beacons;
                obj.mlEstimator = mlEstimator;
                obj.hasBeacons = true;
            else
                cfgHasBeacons = isfield(config, 'beacons') && isstruct(config.beacons);
                cfgBeaconsEnabled = cfgHasBeacons && ...
                    isfield(config.beacons, 'enabled') && logical(config.beacons.enabled);
                if cfgBeaconsEnabled && obj.hasEKF && obj.hasIMU
                    obj.beacons = RangeBearingSensor2D(config.beacons);
                    obj.mlEstimator = MultilaterationEstimator(config.beacons);
                    obj.hasBeacons = true;
                end
            end

            hasObstacleArg = ~isempty(obstacles);
            if hasObstacleArg
                if ~isscalar(obstacles)
                    error('PIDProject:Simulator:InvalidObstacleConfig', ...
                        'obstacles must be a scalar ObstacleField2D object.');
                end
                obj.obstacles = obstacles;
                obj.hasObstacles = true;
            else
                cfgHasObstacles = isfield(config, 'obstacles') && isstruct(config.obstacles);
                cfgObstaclesEnabled = cfgHasObstacles && ...
                    isfield(config.obstacles, 'enabled') && logical(config.obstacles.enabled);
                if cfgObstaclesEnabled
                    obj.obstacles = ObstacleField2D(config.obstacles);
                    obj.hasObstacles = true;
                end
            end

            if ~isfield(config, 'sim') || ~isstruct(config.sim) || ...
                    ~isfield(config.sim, 'dt') || ~isfield(config.sim, 't_end')
                error('PIDProject:Simulator:MissingConfig', ...
                    'config.sim must define dt and t_end.');
            end

            dt = config.sim.dt;
            tEnd = config.sim.t_end;
            if ~(isnumeric(dt) && isreal(dt) && isscalar(dt) && isfinite(dt) && dt > 0)
                error('PIDProject:Simulator:InvalidTimeStep', ...
                    'config.sim.dt must be a finite positive real scalar [s].');
            end
            if ~(isnumeric(tEnd) && isreal(tEnd) && isscalar(tEnd) && isfinite(tEnd) && tEnd >= 0)
                error('PIDProject:Simulator:InvalidDuration', ...
                    'config.sim.t_end must be a finite non-negative real scalar [s].');
            end

            if obj.hasBeacons
                if ~isfield(config, 'beacons') || ~isstruct(config.beacons) || ...
                        ~isfield(config.beacons, 'update_period')
                    error('PIDProject:Simulator:InvalidBeaconConfig', ...
                        'config.beacons.update_period is required when beacon objects are supplied.');
                end
                updatePeriod = config.beacons.update_period;
                if ~(isnumeric(updatePeriod) && isreal(updatePeriod) && ...
                        isscalar(updatePeriod) && isfinite(updatePeriod) && updatePeriod > 0)
                    error('PIDProject:Simulator:InvalidBeaconConfig', ...
                        'config.beacons.update_period must be a finite positive real scalar [s].');
                end
                obj.stepsPerBeaconUpdate = max(1, round(double(updatePeriod) / dt));
            end

            if ~obj.useGuidance
                if ~isfield(config.sim, 'times') || ~isfield(config.sim, 'T_ref') || ...
                        ~isfield(config.sim, 'theta_ref')
                    error('PIDProject:Simulator:MissingConfig', ...
                        'config.sim must define times, T_ref, and theta_ref in schedule mode.');
                end
                nCmd = numel(config.sim.times);
                if nCmd == 0 || numel(config.sim.T_ref) ~= nCmd || numel(config.sim.theta_ref) ~= nCmd
                    error('PIDProject:Simulator:InvalidSchedule', ...
                        'config.sim.times, T_ref, and theta_ref must be non-empty arrays of equal length.');
                end
            end

            obj.config = config;
            obj.animationConfig = Simulator.parseAnimationConfig(config);
            obj.robot = robot;
            obj.allocator = allocator;
            obj.controller = controller;
            if ~isPlanner
                obj.path = path;
            end
            obj.guidance = guidance;

            % Pre-allocate simulation history buffers
            nSteps = floor(tEnd / dt + 1e-12) + 1;
            nObstacles = 0;
            if obj.hasObstacles
                obstacleSnapshot0 = obj.obstacles.getSnapshot();
                nObstacles = size(obstacleSnapshot0.centers, 2);
            end
            obj.history = struct( ...
                't', zeros(nSteps, 1), ...
                'state', zeros(6, nSteps), ...
                'x_hat', zeros(6, nSteps), ...
                'estimationError', zeros(6, nSteps), ...
                'covarianceDiag', zeros(6, nSteps), ...
                'imuAccel', zeros(2, nSteps), ...
                'imuOmegaZ', zeros(nSteps, 1), ...
                'beaconUpdate', false(nSteps, 1), ...
                'mlConverged', false(nSteps, 1), ...
                'mlPosition', nan(2, nSteps), ...
                'mlCovariance', nan(4, nSteps), ...
                'mlCovarianceDiag', nan(2, nSteps), ...
                'mlInnovation', nan(2, nSteps), ...
                'obstacleCenters', zeros(2, nObstacles, nSteps), ...
                'minClearance', Inf(nSteps, 1), ...
                'collision', false(nSteps, 1), ...
                'guidancePosition', zeros(2, nSteps), ...
                'guidanceULos', zeros(2, nSteps), ...
                'guidanceFRep', zeros(2, nSteps), ...
                'guidanceFTan', zeros(2, nSteps), ...
                'guidanceUBlend', zeros(2, nSteps), ...
                'guidanceActiveMask', false(nObstacles, nSteps), ...
                'guidanceDClear', zeros(nObstacles, nSteps), ...
                'T_ref', zeros(nSteps, 1), ...
                'theta_ref', zeros(nSteps, 1), ...
                'T_cmd', zeros(nSteps, 1), ...
                'theta_cmd', zeros(nSteps, 1), ...
                'pathTangentAngle', zeros(nSteps, 1), ...
                'courseAngle', zeros(nSteps, 1), ...
                'sideslipAngle', zeros(nSteps, 1), ...
                'headingError', zeros(nSteps, 1), ...
                'crossTrackError', zeros(nSteps, 1), ...
                'arcLength', zeros(nSteps, 1), ...
                'curvature', zeros(nSteps, 1), ...
                'closestPoints', zeros(2, nSteps), ...
                'lookaheadPoints', zeros(2, nSteps), ...
                'goalReached', false(nSteps, 1), ...
                'wrenchCmd', zeros(2, nSteps), ...
                'wrenchActual', zeros(2, nSteps), ...
                'wheelThrusts', zeros(2, nSteps), ...
                'isSaturated', false(nSteps, 1), ...
                'kineticEnergyTrans', zeros(nSteps, 1), ...
                'kineticEnergyRot', zeros(nSteps, 1), ...
                'kineticEnergyTotal', zeros(nSteps, 1));
        end

        function run(obj)
            % run Executes the closed-loop simulation.
            arguments
                obj
            end

            dt = obj.config.sim.dt;
            tEnd = obj.config.sim.t_end;
            nSteps = numel(obj.history.t);
            debugEnabled = isfield(obj.config, 'debug') && logical(obj.config.debug);

            if ~obj.useGuidance
                times = obj.config.sim.times;
                TRefSeq = obj.config.sim.T_ref;
                thetaRefSeq = obj.config.sim.theta_ref;
            else
                obj.guidance.reset();
            end

            if obj.hasIMU
                obj.imu.reset();
            end
            if obj.hasEKF
                obj.ekf.reset();
            end
            if obj.hasBeacons
                obj.beacons.reset();
            end
            if obj.hasObstacles
                obj.obstacles.reset();
            end

            usePlanner = ~isempty(obj.planner);
            online = usePlanner && obj.planner.mode == "online";
            if usePlanner
                if isfield(obj.history, 'planner')
                    obj.history = rmfield(obj.history, 'planner');
                end
                if norm(obj.robot.state(1:2) - obj.planner.start_pos) > 1e-9
                    error('PIDProject:Simulator:InvalidPlannerStart', ...
                        'Initialize the robot at the configured A* start position before running.');
                end
                initialSnapshot = struct();
                if obj.hasObstacles
                    initialSnapshot = obj.obstacles.getSnapshot();
                end
                planLog = obj.updatePlan(0.0, "initial", obj.planner.start_pos, initialSnapshot);
                if ~planLog.success
                    error('AStarPlanner2D:NoPathFound', 'No route connects the initial start and goal.');
                end
                waitingForPath = false;
                previouslyBlocked = false;
                nextReplan = obj.planner.replan_period;
            end

            if debugEnabled
                if obj.useGuidance
                    fprintf('[Simulator] Starting guided simulation: path=%.2f m, L_d=%.2f m, t_end=%.2f s, dt=%.3f s\n', ...
                        obj.path.totalLength, obj.guidance.L_d, tEnd, dt);
                else
                    fprintf('[Simulator] Starting 2D robot simulation: t_end=%.2f s, dt=%.3f s, steps=%d\n', ...
                        tEnd, dt, nSteps);
                end
            end

            % Optional live guidance thought-process animation
            anim = [];
            gifFirst = true;
            if obj.animationConfig.enabled && ...
                    isfield(obj.config, 'terminal') && isstruct(obj.config.terminal) && ...
                    isfield(obj.config.terminal, 'plot') && obj.config.terminal.plot
                anim = obj.initGuidanceAnimation();
                if ~isempty(anim) && anim.saveGif && isfile(anim.gifFilename)
                    delete(anim.gifFilename);
                end
            end

            beaconActive = obj.beaconUpdatesEnabled();
            recordedSteps = 0;
            reachedGoal = false;
            wheelThrustsPrev = zeros(2, 1);

            for stepIdx = 1:nSteps
                t = (stepIdx - 1) * dt;
                xTrue = obj.robot.state;
                energy = obj.robot.computeKineticEnergy();

                % Obstacle snapshot at current time t (pre-advance); log true
                % minimum clearance and collision flag using x_true only.
                obsSnapshot = struct('centers', zeros(2, 0), 'radii', zeros(1, 0));
                if obj.hasObstacles
                    obsSnapshot = obj.obstacles.getSnapshot();
                    if ~isempty(obsSnapshot.radii)
                        [obsCollision, obsClearance] = obj.obstacles.checkCollision( ...
                            xTrue(1:2), obj.obstacles.robotRadius);
                        obj.history.obstacleCenters(:, :, stepIdx) = obsSnapshot.centers;
                        obj.history.minClearance(stepIdx) = obsClearance;
                        obj.history.collision(stepIdx) = obsCollision;
                    end
                end

                % Aligned estimate/covariance at current time t (pre-advance)
                xHatLog = xTrue;
                PdiagLog = zeros(6, 1);
                if obj.hasEKF
                    xHatLog = obj.ekf.x_hat;
                    PdiagLog = diag(obj.ekf.P);
                end

                % 1) True state derivative at current state (held previous
                %    wheel thrusts) feeds the noisy IMU sensor model.
                imuAccelLog = zeros(2, 1);
                imuOmegaLog = 0.0;
                if obj.hasIMU && obj.hasEKF
                    xDotTrue = obj.robot.dynamics(xTrue, wheelThrustsPrev);
                    imuMeas = obj.imu.measure(xDotTrue, xTrue);
                    imuAccelLog = imuMeas.accel;
                    imuOmegaLog = imuMeas.omega_z;

                    % 2) Advance EKF with ONLY the noisy IMU measurement
                    obj.ekf.step(imuMeas.accel, imuMeas.omega_z, dt);
                end

                % 2b) Beacon-aided global position update at the configured rate
                if beaconActive && mod(stepIdx - 1, obj.stepsPerBeaconUpdate) == 0
                    beaconMeas = obj.beacons.measure(xTrue);
                    vis = beaconMeas.visibleMask;
                    if any(vis)
                        beaconPosVis = beaconMeas.beaconPositions(vis, :);
                        rangesVis = beaconMeas.ranges(vis);
                        bearingsVis = beaconMeas.bearings(vis);
                        mlOut = obj.mlEstimator.estimate(beaconPosVis, rangesVis, ...
                            bearingsVis, obj.beacons.range_noise_std, ...
                            obj.beacons.bearing_noise_std, obj.ekf.x_hat(1:3));

                        innovation = mlOut.p_ml - obj.ekf.x_hat(1:2);
                        obj.history.mlPosition(:, stepIdx) = mlOut.p_ml;
                        obj.history.mlCovariance(:, stepIdx) = [ ...
                            mlOut.R_pos(1, 1); mlOut.R_pos(1, 2); ...
                            mlOut.R_pos(2, 1); mlOut.R_pos(2, 2)];
                        obj.history.mlCovarianceDiag(:, stepIdx) = diag(mlOut.R_pos);
                        obj.history.mlInnovation(:, stepIdx) = innovation;
                        obj.history.mlConverged(stepIdx) = logical(mlOut.converged);

                        if mlOut.converged && all(isfinite(mlOut.p_ml)) && ...
                                all(isfinite(mlOut.R_pos(:)))
                            obj.ekf.updatePosition(mlOut.p_ml, mlOut.R_pos);
                            obj.history.beaconUpdate(stepIdx) = true;
                        end
                    end
                end

                % 3) Closed-loop feedback state: estimated x_hat when enabled,
                %    otherwise true x_true for nominal comparison.
                if obj.hasEKF && obj.ekf.enabled
                    xFeedback = obj.ekf.x_hat;
                else
                    xFeedback = xTrue;
                end

                % Sideslip angle beta [rad] and inertial course angle chi [rad]
                psi = xTrue(3);
                u = xTrue(4);
                v = xTrue(5);
                if hypot(u, v) < 1e-3
                    beta = 0.0;
                else
                    beta = atan2(v, u);
                end
                chi = ThrustThetaController.wrapAngleToPi(psi + beta);

                if online && norm(xFeedback(1:2) - obj.planner.end_pose(1:2)) >= obj.planner.goal_pos_tol
                    blocked = obj.planner.remainingPathBlocked( ...
                        obj.path.remainingWaypoints(xFeedback(1:2)), obsSnapshot);
                    due = t + 1e-10 >= nextReplan;
                    if due || (blocked && ~previouslyBlocked)
                        trigger = "periodic";
                        if blocked && ~previouslyBlocked
                            trigger = "obstruction";
                        end
                        attempt = obj.updatePlan(t, trigger, xFeedback(1:2), obsSnapshot);
                        planLog(end + 1) = attempt; %#ok<AGROW>
                        waitingForPath = ~attempt.success;
                        if attempt.success
                            blocked = obj.planner.remainingPathBlocked( ...
                                obj.path.remainingWaypoints(xFeedback(1:2)), obsSnapshot);
                        end
                        if due
                            nextReplan = (floor((t + 1e-10) / obj.planner.replan_period) + 1) * ...
                                obj.planner.replan_period;
                        end
                    end
                    previouslyBlocked = blocked;
                end

                % High-level command source (consumes x_hat, not x_true)
                if obj.useGuidance
                    [guidCmd, goalNow, gDiag] = obj.guidance.compute( ...
                        xFeedback, obj.path, obsSnapshot, dt);
                    if usePlanner && ~obj.planner.require_goal_yaw
                        goalNow = gDiag.d_goal < obj.planner.goal_pos_tol;
                    end
                    TCmd = guidCmd(1);
                    thetaCmd = guidCmd(2);
                    if online && waitingForPath
                        TCmd = min(TCmd, 0.0);
                    end

                    obj.history.pathTangentAngle(stepIdx) = gDiag.theta_p;
                    obj.history.crossTrackError(stepIdx) = gDiag.e_y;
                    obj.history.arcLength(stepIdx) = gDiag.s_closest;
                    obj.history.curvature(stepIdx) = gDiag.kappa;
                    obj.history.closestPoints(:, stepIdx) = gDiag.p_closest;
                    obj.history.lookaheadPoints(:, stepIdx) = gDiag.p_la;
                    obj.history.goalReached(stepIdx) = goalNow;
                    obj.history.guidancePosition(:, stepIdx) = xFeedback(1:2);
                    obj.history.guidanceULos(:, stepIdx) = gDiag.u_los;
                    obj.history.guidanceFRep(:, stepIdx) = gDiag.f_rep_total;
                    obj.history.guidanceFTan(:, stepIdx) = gDiag.f_tan_total;
                    obj.history.guidanceUBlend(:, stepIdx) = gDiag.u_blend;
                    if ~isempty(obsSnapshot.radii)
                        obj.history.guidanceActiveMask(:, stepIdx) = gDiag.activeMask(:);
                        obj.history.guidanceDClear(:, stepIdx) = gDiag.d_clear(:);
                    end
                else
                    cmdIdx = find(t >= times - 1e-12, 1, 'last');
                    if isempty(cmdIdx)
                        cmdIdx = 1;
                    end
                    TCmd = TRefSeq(cmdIdx);
                    thetaCmd = thetaRefSeq(cmdIdx);
                    goalNow = false;
                end

                % Control law consumes x_hat (not x_true)
                [wrenchCmd, ctrlDiag] = obj.controller.compute(xFeedback, TCmd, thetaCmd, dt);

                % Control allocation: [Fx_cmd; tau_z_cmd] -> saturated [F_L; F_R]
                [wheelThrusts, isSat] = obj.allocator.allocate(wrenchCmd);
                wrenchActual = obj.allocator.invert(wheelThrusts);

                % Log signals including aligned estimation telemetry
                obj.history.t(stepIdx) = t;
                obj.history.state(:, stepIdx) = xTrue;
                obj.history.x_hat(:, stepIdx) = xHatLog;
                eEst = xTrue - xHatLog;
                eEst(3) = ThrustThetaController.wrapAngleToPi(xTrue(3) - xHatLog(3));
                obj.history.estimationError(:, stepIdx) = eEst;
                obj.history.covarianceDiag(:, stepIdx) = PdiagLog;
                obj.history.imuAccel(:, stepIdx) = imuAccelLog;
                obj.history.imuOmegaZ(stepIdx) = imuOmegaLog;
                obj.history.T_ref(stepIdx) = TCmd;
                obj.history.theta_ref(stepIdx) = thetaCmd;
                obj.history.T_cmd(stepIdx) = TCmd;
                obj.history.theta_cmd(stepIdx) = thetaCmd;
                obj.history.courseAngle(stepIdx) = chi;
                obj.history.sideslipAngle(stepIdx) = beta;
                obj.history.headingError(stepIdx) = ctrlDiag.e_psi;
                obj.history.wrenchCmd(:, stepIdx) = wrenchCmd;
                obj.history.wrenchActual(:, stepIdx) = wrenchActual;
                obj.history.wheelThrusts(:, stepIdx) = wheelThrusts;
                obj.history.isSaturated(stepIdx) = isSat;
                obj.history.kineticEnergyTrans(stepIdx) = energy.translational;
                obj.history.kineticEnergyRot(stepIdx) = energy.rotational;
                obj.history.kineticEnergyTotal(stepIdx) = energy.total;

                recordedSteps = stepIdx;

                % Live guidance animation update (pre-created handles, no full redraw)
                if ~isempty(anim)
                    % Beacon updates can fall between rendered frames.
                    if ~isempty(anim.handles.mlFix) && obj.history.mlConverged(stepIdx)
                        pMl = obj.history.mlPosition(:, stepIdx);
                        if all(isfinite(pMl))
                            anim.latestMlFix = pMl;
                        end
                    end

                    if anim.trailLength > 1
                        anim.trailRobot(:, 1:end-1) = anim.trailRobot(:, 2:end);
                        anim.trailRobot(:, end) = xTrue(1:2);
                        if ~isempty(obsSnapshot.centers)
                            anim.trailObstacles(:, :, 1:end-1) = ...
                                anim.trailObstacles(:, :, 2:end);
                            anim.trailObstacles(:, :, end) = obsSnapshot.centers;
                        end
                    else
                        anim.trailRobot(:, end) = xTrue(1:2);
                        if ~isempty(obsSnapshot.centers)
                            anim.trailObstacles(:, :, end) = obsSnapshot.centers;
                        end
                    end
                    isAnimFrame = (mod(stepIdx - 1, anim.frameStride) == 0) || ...
                        goalNow || (stepIdx == nSteps);
                    if isAnimFrame
                        [anim, gifFirst] = obj.updateGuidanceAnimation( ...
                            anim, stepIdx, gifFirst);
                    end
                end

                % Early exit once final waypoint is reached within r_goal
                if obj.useGuidance && goalNow
                    reachedGoal = true;
                    break;
                end

                % 4) Integrate planar rigid-body dynamics with true thrusts
                obj.robot.step(wheelThrusts, dt);
                if obj.hasObstacles
                    obj.obstacles.advance(dt);
                end
                wheelThrustsPrev = wheelThrusts;
            end

            % Trim pre-allocated buffers on early exit
            if recordedSteps < nSteps
                obj.trimHistory(recordedSteps);
            end

            if debugEnabled
                xf = obj.history.state(:, end);
                if obj.useGuidance
                    ey = obj.history.crossTrackError;
                    fprintf('[Simulator] Complete: goal=%d at t=%.2f s, pose=[%.2f m, %.2f m, %.2f deg], max|e_y|=%.3f m, rms(e_y)=%.3f m, max|beta|=%.2f deg, sat=%d/%d\n', ...
                        reachedGoal, obj.history.t(end), xf(1), xf(2), ...
                        rad2deg(ThrustThetaController.wrapAngleToPi(xf(3))), ...
                        max(abs(ey)), sqrt(mean(ey.^2)), ...
                        rad2deg(max(abs(obj.history.sideslipAngle))), ...
                        nnz(obj.history.isSaturated), recordedSteps);
                else
                    fprintf('[Simulator] Complete: pose=[%.2f m, %.2f m, %.2f deg], sat steps=%d/%d, final KE=%.2f J\n', ...
                        xf(1), xf(2), rad2deg(ThrustThetaController.wrapAngleToPi(xf(3))), ...
                        nnz(obj.history.isSaturated), recordedSteps, obj.history.kineticEnergyTotal(end));
                end
                if obj.hasEKF
                    eEnd = obj.history.estimationError(:, end);
                    fprintf(['[Simulator] EKF: |e_pos|=%.3f m, e_psi=%.2f deg, ', ...
                        'trace(P)=%.4f, feedback=%d\n'], ...
                        hypot(eEnd(1), eEnd(2)), rad2deg(eEnd(3)), ...
                        sum(obj.history.covarianceDiag(:, end)), ...
                        obj.ekf.enabled);
                end
                if obj.hasBeacons && any(obj.history.beaconUpdate)
                    fixIdx = find(~isnan(obj.history.mlPosition(1, :)));
                    if ~isempty(fixIdx)
                        pTrueFix = obj.history.state(1:2, fixIdx);
                        pMlFix = obj.history.mlPosition(:, fixIdx);
                        errMl = hypot(pMlFix(1, :) - pTrueFix(1, :), ...
                            pMlFix(2, :) - pTrueFix(2, :));
                        fprintf('[Simulator] Beacons: updates=%d/%d, mean|p_ml-p_true|=%.3f m\n', ...
                            nnz(obj.history.beaconUpdate), numel(fixIdx), mean(errMl));
                    end
                end
                if obj.hasObstacles && any(isfinite(obj.history.minClearance))
                    fprintf('[Simulator] Obstacles: min clearance=%.3f m, collision steps=%d/%d\n', ...
                        min(obj.history.minClearance), nnz(obj.history.collision), recordedSteps);
                end
            end

            if usePlanner
                obj.reportPlanning(planLog, xFeedback, reachedGoal);
            end

            if isfield(obj.config, 'terminal') && isstruct(obj.config.terminal) && ...
                    isfield(obj.config.terminal, 'plot') && obj.config.terminal.plot
                obj.plotDiagnosticFigures();
            end
        end

        function history = getHistory(obj)
            % getHistory Returns the logged simulation history struct.
            arguments
                obj
            end
            history = obj.history;
        end

        function path = getActivePath(obj)
            % getActivePath Returns the current polyline or legacy spline.
            arguments
                obj
            end
            path = obj.path;
        end
    end

    methods (Access = private)
        function attempt = updatePlan(obj, time, trigger, position, snapshot)
            timer = tic;
            result = obj.planner.plan(position, obj.planner.end_pose, snapshot);
            elapsed = 1000 * toc(timer);
            if result.success
                obj.path = PolylinePath2D(result.path, obj.planner.end_pose, ...
                    obj.planner.goal_pos_tol, obj.planner.goal_yaw_tol);
            end
            attempt = struct('time', time, 'trigger', trigger, 'compute_ms', elapsed, ...
                'path', result.path, 'path_length', result.path_length, ...
                'grid_nodes_expanded', result.grid_nodes_expanded, 'success', result.success);
        end

        function reportPlanning(obj, attempts, finalFeedback, reachedGoal)
            goal = obj.planner.end_pose;
            finalTrue = obj.history.state(1:3, end);
            replans = attempts(2:end);
            averageTime = 0.0;
            if ~isempty(replans)
                averageTime = mean([replans.compute_ms]);
            end
            summary = struct( ...
                'mode', obj.planner.mode, 'initial_path_length', attempts(1).path_length, ...
                'final_path_length', obj.path.totalLength, ...
                'distance_traveled', sum(vecnorm(diff(obj.history.state(1:2, :), 1, 2), 2, 1)), ...
                'replan_count', numel(replans), ...
                'successful_replans', nnz([replans.success]), 'avg_replan_ms', averageTime, ...
                'goal_reached', reachedGoal, ...
                'final_position_error', norm(finalTrue(1:2) - goal(1:2)), ...
                'final_heading_error_deg', abs(rad2deg(ThrustThetaController.wrapAngleToPi(finalTrue(3) - goal(3)))), ...
                'feedback_position_error', norm(finalFeedback(1:2) - goal(1:2)), ...
                'feedback_heading_error_deg', abs(rad2deg(ThrustThetaController.wrapAngleToPi(finalFeedback(3) - goal(3)))), ...
                'min_true_clearance', min(obj.history.minClearance), ...
                'collision_count', nnz(obj.history.collision));
            obj.history.planner = struct('attempts', attempts, 'summary', summary);
            fprintf(['[A* %s] Initial/final path %.2f/%.2f m | traveled %.2f m | replans %d (%d successful), mean %.2f ms ', ...
                '| goal %d | true final position error %.3f m, heading error %.2f deg ', ...
                '| min true clearance %.3f m, collision samples %d\n'], ...
                char(summary.mode), summary.initial_path_length, summary.final_path_length, summary.distance_traveled, ...
                summary.replan_count, summary.successful_replans, summary.avg_replan_ms, ...
                summary.goal_reached, summary.final_position_error, summary.final_heading_error_deg, ...
                summary.min_true_clearance, summary.collision_count);
        end

        function anim = initGuidanceAnimation(obj)
            % initGuidanceAnimation Builds the live guidance animation handles once.
            % Static background elements are drawn here; dynamic elements are
            % pre-created with NaN/zero data and updated in-place every frame.
            arguments
                obj
            end
            anim = [];
            if ~obj.useGuidance || (~obj.hasObstacles && isempty(obj.planner))
                return;
            end

            snap = struct('centers', zeros(2, 0), 'radii', zeros(1, 0));
            segments = struct('isMoving', false(1, 0));
            rRobot = obj.guidance.robot_radius;
            safetyMargin = obj.guidance.safety_margin;
            influenceDist = obj.guidance.influence_dist;
            if obj.hasObstacles
                snap = obj.obstacles.getSnapshot();
                segments = obj.obstacles.getTravelSegments();
                rRobot = obj.obstacles.robotRadius;
                safetyMargin = obj.obstacles.safetyMargin;
                influenceDist = obj.obstacles.influenceDist;
            end
            radii = snap.radii;
            M = numel(radii);
            if M == 0 && isempty(obj.planner)
                return;
            end

            cfgAnim = obj.animationConfig;
            samples = obj.path.getSampledPath();
            pGoal = obj.path.evaluate(obj.path.totalLength);
            if ~isempty(obj.planner)
                pGoal = obj.planner.end_pose(1:2);
            end
            phi = linspace(0.0, 2.0 * pi, 65);
            unitX = cos(phi);
            unitY = sin(phi);

            fig = Simulator.createFigure('Guidance Thought Process Animation');
            ax = axes('Parent', fig);
            hold(ax, 'on');
            grid(ax, 'on');
            axis(ax, 'equal');

            % Static background: repetitive travel corridors and goal.
            firstTravel = true;
            for i = 1:M
                if segments.isMoving(i)
                    if firstTravel
                        plot(ax, [segments.startPoints(1, i), segments.endPoints(1, i)], ...
                            [segments.startPoints(2, i), segments.endPoints(2, i)], ...
                            '--', 'Color', [0.72, 0.72, 0.72], 'LineWidth', 0.8, ...
                            'DisplayName', 'Obstacle travel corridor');
                        firstTravel = false;
                    else
                        plot(ax, [segments.startPoints(1, i), segments.endPoints(1, i)], ...
                            [segments.startPoints(2, i), segments.endPoints(2, i)], ...
                            '--', 'Color', [0.72, 0.72, 0.72], 'LineWidth', 0.8, ...
                            'HandleVisibility', 'off');
                    end
                end
            end

            [routeHandle, routeMarkers] = obj.plotReferenceRoute(ax, true);

            % Fixed limits cover future replans as well as obstacle envelopes.
            allX = samples.points(1, :);
            allY = samples.points(2, :);
            if ~isempty(obj.planner)
                allX = [allX, obj.planner.grid_bounds(1:2).'];
                allY = [allY, obj.planner.grid_bounds(3:4).'];
            end
            for i = 1:M
                if segments.isMoving(i)
                    allX = [allX, segments.startPoints(1, i), segments.endPoints(1, i)];
                    allY = [allY, segments.startPoints(2, i), segments.endPoints(2, i)];
                else
                    allX = [allX, snap.centers(1, i)];
                    allY = [allY, snap.centers(2, i)];
                end
            end
            pad = max([0, radii]) + rRobot + safetyMargin + influenceDist + 0.5;
            xLimits = [min(allX) - pad, max(allX) + pad];
            yLimits = [min(allY) - pad, max(allY) + pad];

            beaconHandle = [];
            mlFixHandle = [];
            if isfield(obj.config, 'beacons') && isstruct(obj.config.beacons) && ...
                    isfield(obj.config.beacons, 'enabled') && obj.config.beacons.enabled && ...
                    isfield(obj.config.beacons, 'positions')
                beaconPositions = obj.config.beacons.positions;
                slate = [0.30, 0.36, 0.42];
                beaconHandle = plot(ax, beaconPositions(:, 1), beaconPositions(:, 2), ...
                    '^', 'LineStyle', 'none', 'MarkerSize', 5, ...
                    'MarkerFaceColor', slate, 'MarkerEdgeColor', slate, 'DisplayName', 'Beacons');
                labelOffset = 0.18; % [m]
                for i = 1:size(beaconPositions, 1)
                    text(ax, beaconPositions(i, 1) + labelOffset, ...
                        beaconPositions(i, 2) + labelOffset, sprintf('B%d', i), ...
                        'Color', slate, 'FontSize', 7, 'HandleVisibility', 'off');
                end

                beaconPad = 0.75; % [m], including label space
                xLimits = [min(xLimits(1), min(beaconPositions(:, 1)) - beaconPad), ...
                    max(xLimits(2), max(beaconPositions(:, 1)) + beaconPad)];
                yLimits = [min(yLimits(1), min(beaconPositions(:, 2)) - beaconPad), ...
                    max(yLimits(2), max(beaconPositions(:, 2)) + beaconPad)];
                mlFixHandle = scatter(ax, NaN, NaN, 24, slate, 'filled', ...
                    'MarkerEdgeColor', slate, 'MarkerFaceAlpha', 0.35, ...
                    'MarkerEdgeAlpha', 0.5, 'DisplayName', 'Multilat. fix');
            end
            xlim(ax, xLimits);
            ylim(ax, yLimits);

            % Rolling fading trails (finite points are updated in-place).
            trailLength = cfgAnim.trail_length;
            trailRobot = nan(2, trailLength);
            trailObstacles = nan(2, M, trailLength);
            robotTrailHandle = scatter(ax, NaN, NaN, 18, zeros(1, 3), 'filled', ...
                'DisplayName', 'Robot trail');
            obstacleTrailHandles = gobjects(1, M);
            for i = 1:M
                obstacleTrailHandles(i) = scatter(ax, NaN, NaN, 16, ...
                    zeros(1, 3), 'filled', 'HandleVisibility', 'off');
            end

            % Dynamic obstacle handles: influence ring, inflated ring, body.
            influenceHandles = gobjects(1, M);
            inflatedHandles = gobjects(1, M);
            bodyHandles = gobjects(1, M);
            for i = 1:M
                influenceHandles(i) = plot(ax, NaN, NaN, '-.', ...
                    'Color', [0.95, 0.68, 0.25], 'LineWidth', 0.9, ...
                    'HandleVisibility', 'off', 'Visible', 'off');
                if i == 1
                    inflatedHandles(i) = plot(ax, NaN, NaN, ':', ...
                        'Color', [0.45, 0.52, 0.60], 'LineWidth', 1.2, ...
                        'DisplayName', 'Inflated ring R_{eff}');
                    bodyHandles(i) = patch('Parent', ax, ...
                        'XData', unitX, 'YData', unitY, ...
                        'FaceColor', [0.55, 0.62, 0.70], 'FaceAlpha', 0.88, ...
                        'EdgeColor', [0.30, 0.36, 0.42], 'LineWidth', 1.2, ...
                        'DisplayName', 'Obstacle physical r_i');
                else
                    inflatedHandles(i) = plot(ax, NaN, NaN, ':', ...
                        'Color', [0.45, 0.52, 0.60], 'LineWidth', 1.2, ...
                        'HandleVisibility', 'off');
                    bodyHandles(i) = patch('Parent', ax, ...
                        'XData', unitX, 'YData', unitY, ...
                        'FaceColor', [0.55, 0.62, 0.70], 'FaceAlpha', 0.88, ...
                        'EdgeColor', [0.30, 0.36, 0.42], 'LineWidth', 1.2, ...
                        'HandleVisibility', 'off');
                end
            end

            % Robot true body, EKF/feedback estimate, and look-ahead target.
            robotBodyHandle = patch('Parent', ax, ...
                'XData', pGoal(1) + rRobot * unitX, ...
                'YData', pGoal(2) + rRobot * unitY, ...
                'FaceColor', [0.20, 0.55, 0.95], 'FaceAlpha', 0.30, ...
                'EdgeColor', [0.05, 0.25, 0.65], 'LineWidth', 1.8, ...
                'DisplayName', 'Robot x_{true}');
            xHatHandle = plot(ax, NaN, NaN, 'o', 'MarkerSize', 9, ...
                'LineWidth', 1.6, 'MarkerEdgeColor', [0.75, 0.10, 0.10], ...
                'DisplayName', 'Estimate x_{hat}');
            lookaheadLineHandle = plot(ax, [NaN, NaN], [NaN, NaN], '--', ...
                'Color', [0.25, 0.25, 0.25], 'LineWidth', 1.0, ...
                'HandleVisibility', 'off');
            lookaheadHandle = plot(ax, NaN, NaN, 'p', 'MarkerSize', 11, ...
                'MarkerFaceColor', [1.0, 0.85, 0.10], ...
                'MarkerEdgeColor', [0.35, 0.25, 0.00], 'LineWidth', 1.0, ...
                'DisplayName', 'Look-ahead p_{la}');

            % Guidance thought-process arrow handles (data-unit arrows).
            qLos = quiver(ax, 0, 0, 0, 0, 0, ...
                'Color', [0.10, 0.35, 0.90], 'LineWidth', 1.8, ...
                'MaxHeadSize', 0.5, 'DisplayName', 'u_{los}');
            qRep = quiver(ax, 0, 0, 0, 0, 0, ...
                'Color', [0.90, 0.15, 0.15], 'LineWidth', 1.8, ...
                'MaxHeadSize', 0.5, 'DisplayName', 'f_{rep,total}');
            qTan = quiver(ax, 0, 0, 0, 0, 0, ...
                'Color', [0.70, 0.15, 0.75], 'LineWidth', 1.8, ...
                'MaxHeadSize', 0.5, 'DisplayName', 'f_{tan,total}');
            qBlend = quiver(ax, 0, 0, 0, 0, 0, ...
                'Color', [0.05, 0.65, 0.20], 'LineWidth', 2.6, ...
                'MaxHeadSize', 0.5, 'DisplayName', 'u_{blend}');
            headingHandle = plot(ax, [NaN, NaN], [NaN, NaN], '-', ...
                'Color', [0.08, 0.14, 0.23], 'LineWidth', 1.6, ...
                'HandleVisibility', 'off');

            hudHandle = text(ax, 0.015, 0.98, '', ...
                'Units', 'normalized', 'VerticalAlignment', 'top', ...
                'HorizontalAlignment', 'left', 'FontName', 'Courier New', ...
                'FontSize', 9, 'Interpreter', 'none', ...
                'BackgroundColor', [1.0, 1.0, 1.0], ...
                'EdgeColor', [0.35, 0.35, 0.35], 'Margin', 4);

            legendHandles = [routeHandle, routeMarkers, robotBodyHandle, xHatHandle, ...
                lookaheadHandle, qLos, qRep, qTan, qBlend];
            if M > 0
                legendHandles = [legendHandles, bodyHandles(1), inflatedHandles(1)];
            end
            if ~isempty(beaconHandle)
                legendHandles = [legendHandles, beaconHandle, mlFixHandle];
            end
            legend(ax, legendHandles, 'Location', 'northeastoutside', 'FontSize', 7);

            xlabel(ax, 'X [m]');
            ylabel(ax, 'Y [m]');
            title(ax, 'Guidance Thought Process Animation');

            anim = struct();
            anim.fig = fig;
            anim.ax = ax;
            anim.radii = radii;
            anim.unitX = unitX;
            anim.unitY = unitY;
            anim.robotRadius = rRobot;
            anim.safetyMargin = safetyMargin;
            anim.influenceDist = influenceDist;
            anim.latestMlFix = [NaN; NaN];
            anim.trailRobot = trailRobot;
            anim.trailObstacles = trailObstacles;
            anim.trailLength = trailLength;
            anim.frameStride = cfgAnim.frame_stride;
            anim.pauseDt = cfgAnim.pause_dt;
            anim.saveGif = cfgAnim.save_gif;
            anim.gifFilename = cfgAnim.gif_filename;
            anim.gifDelay = max(cfgAnim.pause_dt, 0.02);
            anim.arrowScale = max(1.0, 3.5 * rRobot);
            anim.handles = struct( ...
                'route', routeHandle, ...
                'robotTrail', robotTrailHandle, ...
                'obstacleTrails', obstacleTrailHandles, ...
                'influenceRings', influenceHandles, ...
                'inflatedRings', inflatedHandles, ...
                'obstacleBodies', bodyHandles, ...
                'robotBody', robotBodyHandle, ...
                'heading', headingHandle, ...
                'mlFix', mlFixHandle, ...
                'xHat', xHatHandle, ...
                'lookaheadLine', lookaheadLineHandle, ...
                'lookaheadMarker', lookaheadHandle, ...
                'qLos', qLos, ...
                'qRep', qRep, ...
                'qTan', qTan, ...
                'qBlend', qBlend, ...
                'hud', hudHandle);
        end

        function [anim, gifFirst] = updateGuidanceAnimation(obj, anim, stepIdx, gifFirst)
            % updateGuidanceAnimation Updates existing handles for one frame.
            arguments
                obj
                anim (1,1) struct
                stepIdx (1,1) double {mustBeFinite, mustBePositive, mustBeInteger}
                gifFirst (1,1) logical
            end

            pHat = obj.history.guidancePosition(:, stepIdx);
            pTrue = obj.history.state(1:2, stepIdx);
            psiTrue = obj.history.state(3, stepIdx);
            pLa = obj.history.lookaheadPoints(:, stepIdx);
            centers = obj.history.obstacleCenters(:, :, stepIdx);
            active = obj.history.guidanceActiveMask(:, stepIdx);
            radii = anim.radii;
            M = numel(radii);
            rRobot = anim.robotRadius;
            rEffAdd = rRobot + anim.safetyMargin;
            rInflAdd = rEffAdd + anim.influenceDist;
            if ~isempty(obj.planner)
                points = obj.path.waypoints;
                set(anim.handles.route, 'XData', points(:, 1), 'YData', points(:, 2));
            end

            activeFace = [0.98, 0.62, 0.18];
            activeEdge = [0.78, 0.25, 0.05];
            activeRing = [0.85, 0.33, 0.10];
            inactiveFace = [0.55, 0.62, 0.70];
            inactiveEdge = [0.30, 0.36, 0.42];
            inactiveRing = [0.45, 0.52, 0.60];

            % Fading robot trail
            ptsRobot = anim.trailRobot;
            ptsRobot = ptsRobot(:, all(isfinite(ptsRobot), 1));
            if ~isempty(ptsRobot)
                nPts = size(ptsRobot, 2);
                set(anim.handles.robotTrail, ...
                    'XData', ptsRobot(1, :), 'YData', ptsRobot(2, :), ...
                    'SizeData', 18 * ones(1, nPts), ...
                    'CData', Simulator.fadingTrailColors([0.10, 0.35, 0.90], nPts));
            end

            % Fading obstacle trails and live obstacle rings/circles
            for i = 1:M
                cx = centers(1, i);
                cy = centers(2, i);
                r = radii(i);
                rEff = r + rEffAdd;
                rInfl = r + rInflAdd;

                ptsObs = reshape(anim.trailObstacles(:, i, :), 2, anim.trailLength);
                ptsObs = ptsObs(:, all(isfinite(ptsObs), 1));
                if ~isempty(ptsObs)
                    nPts = size(ptsObs, 2);
                    if active(i)
                        trailBase = [0.90, 0.45, 0.10];
                    else
                        trailBase = [0.45, 0.52, 0.60];
                    end
                    set(anim.handles.obstacleTrails(i), ...
                        'XData', ptsObs(1, :), 'YData', ptsObs(2, :), ...
                        'SizeData', 16 * ones(1, nPts), ...
                        'CData', Simulator.fadingTrailColors(trailBase, nPts));
                end

                if active(i)
                    faceColor = activeFace;
                    edgeColor = activeEdge;
                    ringColor = activeRing;
                    ringWidth = 1.8;
                    set(anim.handles.influenceRings(i), 'Visible', 'on', ...
                        'XData', cx + rInfl * anim.unitX, ...
                        'YData', cy + rInfl * anim.unitY, ...
                        'Color', [0.95, 0.68, 0.25], 'LineWidth', 0.9);
                else
                    faceColor = inactiveFace;
                    edgeColor = inactiveEdge;
                    ringColor = inactiveRing;
                    ringWidth = 1.1;
                    set(anim.handles.influenceRings(i), 'Visible', 'off');
                end

                set(anim.handles.obstacleBodies(i), ...
                    'XData', cx + r * anim.unitX, ...
                    'YData', cy + r * anim.unitY, ...
                    'FaceColor', faceColor, 'EdgeColor', edgeColor);
                set(anim.handles.inflatedRings(i), ...
                    'XData', cx + rEff * anim.unitX, ...
                    'YData', cy + rEff * anim.unitY, ...
                    'Color', ringColor, 'LineWidth', ringWidth);
            end

            % Robot pose, estimate marker, and look-ahead geometry
            set(anim.handles.robotBody, ...
                'XData', pTrue(1) + rRobot * anim.unitX, ...
                'YData', pTrue(2) + rRobot * anim.unitY);
            headingTip = pTrue + 1.4 * rRobot * [cos(psiTrue); sin(psiTrue)];
            set(anim.handles.heading, ...
                'XData', [pTrue(1), headingTip(1)], 'YData', [pTrue(2), headingTip(2)]);
            if ~isempty(anim.handles.mlFix)
                set(anim.handles.mlFix, ...
                    'XData', anim.latestMlFix(1), 'YData', anim.latestMlFix(2));
            end
            set(anim.handles.xHat, 'XData', pHat(1), 'YData', pHat(2));
            set(anim.handles.lookaheadLine, ...
                'XData', [pHat(1), pLa(1)], 'YData', [pHat(2), pLa(2)]);
            set(anim.handles.lookaheadMarker, 'XData', pLa(1), 'YData', pLa(2));

            % Guidance thought-process arrows from p_hat
            uLos = obj.history.guidanceULos(:, stepIdx);
            fRep = obj.history.guidanceFRep(:, stepIdx);
            fTan = obj.history.guidanceFTan(:, stepIdx);
            uBlend = obj.history.guidanceUBlend(:, stepIdx);
            sArrow = anim.arrowScale;

            set(anim.handles.qLos, 'XData', pHat(1), 'YData', pHat(2), ...
                'UData', sArrow * uLos(1), 'VData', sArrow * uLos(2));
            if hypot(fRep(1), fRep(2)) > 1e-12
                set(anim.handles.qRep, 'XData', pHat(1), 'YData', pHat(2), ...
                    'UData', sArrow * fRep(1), 'VData', sArrow * fRep(2));
            else
                set(anim.handles.qRep, 'XData', pHat(1), 'YData', pHat(2), ...
                    'UData', 0.0, 'VData', 0.0);
            end
            if hypot(fTan(1), fTan(2)) > 1e-12
                set(anim.handles.qTan, 'XData', pHat(1), 'YData', pHat(2), ...
                    'UData', sArrow * fTan(1), 'VData', sArrow * fTan(2));
            else
                set(anim.handles.qTan, 'XData', pHat(1), 'YData', pHat(2), ...
                    'UData', 0.0, 'VData', 0.0);
            end
            set(anim.handles.qBlend, 'XData', pHat(1), 'YData', pHat(2), ...
                'UData', sArrow * uBlend(1), 'VData', sArrow * uBlend(2));

            % On-plot HUD
            minClear = obj.history.minClearance(stepIdx);
            if isfinite(minClear)
                clearStr = sprintf('%.3f m', minClear);
            else
                clearStr = 'N/A';
            end
            nActive = nnz(active);
            if nActive > 0
                modeStr = 'AVOIDING';
            else
                modeStr = 'NOMINAL LOS';
            end
            hudStr = sprintf(['t = %6.2f s\n', ...
                'min clearance = %s\n', ...
                'active obstacles = %d / %d\n', ...
                'T_cmd = %6.2f N\n', ...
                'mode = %s'], ...
                obj.history.t(stepIdx), clearStr, nActive, M, ...
                obj.history.T_cmd(stepIdx), modeStr);
            set(anim.handles.hud, 'String', hudStr);

            drawnow limitrate;
            if anim.saveGif
                frame = getframe(anim.fig);
                [imInd, cmap] = rgb2ind(frame.cdata, 256);
                if gifFirst
                    imwrite(imInd, cmap, anim.gifFilename, 'gif', ...
                        'LoopCount', Inf, 'DelayTime', anim.gifDelay);
                    gifFirst = false;
                else
                    imwrite(imInd, cmap, anim.gifFilename, 'gif', ...
                        'WriteMode', 'append', 'DelayTime', anim.gifDelay);
                end
            end
            if anim.pauseDt > 0
                pause(anim.pauseDt);
            end
        end

        function trimHistory(obj, nKeep)
            fields = fieldnames(obj.history);
            for i = 1:numel(fields)
                name = fields{i};
                data = obj.history.(name);
                if ndims(data) == 3
                    obj.history.(name) = data(:, :, 1:nKeep);
                elseif size(data, 2) == 1
                    obj.history.(name) = data(1:nKeep, 1);
                else
                    obj.history.(name) = data(:, 1:nKeep);
                end
            end
        end

        function tf = beaconUpdatesEnabled(obj)
            % beaconUpdatesEnabled True when beacon sensor objects and config toggle are active.
            tf = obj.hasBeacons && obj.hasIMU && obj.hasEKF && ...
                isfield(obj.config, 'beacons') && isstruct(obj.config.beacons) && ...
                isfield(obj.config.beacons, 'enabled') && logical(obj.config.beacons.enabled);
        end

        function plotDiagnosticFigures(obj)
            % Keep spatial views full-size and group time series by subsystem.
            hasBeaconFixes = obj.beaconUpdatesEnabled() && ...
                any(~isnan(obj.history.mlPosition(1, :)));
            hasObstacleHistory = obj.hasObstacles && size(obj.history.obstacleCenters, 2) > 0;

            obj.plotTrajectoryAndVectors();
            tracking = Simulator.createFigure('Tracking & Clearance');
            obj.plotAngleTracking(subplot(2, 2, 1, 'Parent', tracking));
            if obj.useGuidance
                obj.plotSideslipAndCurvature(subplot(2, 2, 2, 'Parent', tracking));
                obj.plotTrackingErrors(subplot(2, 2, 3, 'Parent', tracking));
            end
            if hasObstacleHistory
                obj.plotMinimumClearance(subplot(2, 2, 4, 'Parent', tracking));
                obj.plotObstacleAvoidance();
            end

            dynamics = Simulator.createTimeSeriesLayout('Robot Dynamics', 3);
            obj.plotBodyVelocities(dynamics);
            obj.plotWheelThrusts(dynamics);
            obj.plotKineticEnergy(dynamics);

            if obj.hasEKF
                obj.plotTrajectoryDegradation();
                estimation = Simulator.createTimeSeriesLayout('State Estimation', 2 + hasBeaconFixes);
                obj.plotEstimationErrors(estimation);
                obj.plotHeadingAndIMU(estimation);
                if hasBeaconFixes
                    obj.plotMultilaterationErrorVsEKF(estimation);
                    obj.plotBeaconGeometryAndFixes();
                end
            end
        end

        function [route, markers] = plotReferenceRoute(obj, ax, showGoalZone)
            samples = obj.path.getSampledPath();
            if isempty(obj.planner)
                route = plot(ax, samples.points(1, :), samples.points(2, :), 'k--', ...
                    'LineWidth', 1.4, 'DisplayName', 'Spline path');
                wps = obj.path.waypoints;
                markers = plot(ax, wps(:, 1), wps(:, 2), 'ko', 'MarkerSize', 6, ...
                    'MarkerFaceColor', [0.95, 0.80, 0.20], 'DisplayName', 'Waypoints');
                pGoal = wps(end, :).';
                rGoal = obj.guidance.r_goal;
            else
                route = plot(ax, samples.points(1, :), samples.points(2, :), 'k--', ...
                    'LineWidth', 1.5, 'DisplayName', 'Active A* path');
                start = obj.planner.start_pos;
                goal = obj.planner.end_pose;
                pGoal = goal(1:2);
                rGoal = obj.planner.goal_pos_tol;
                startMarker = plot(ax, start(1), start(2), 'go', ...
                    'MarkerSize', 7, 'DisplayName', 'Planned start');
                endArrow = quiver(ax, goal(1), goal(2), 0.9 * cos(goal(3)), 0.9 * sin(goal(3)), ...
                    0, 'Color', [0.12, 0.50, 0.25], 'LineWidth', 2, 'DisplayName', 'End pose');
                markers = [startMarker, endArrow];
            end
            if showGoalZone
                phi = linspace(0, 2 * pi, 65);
                zone = plot(ax, pGoal(1) + rGoal * cos(phi), pGoal(2) + rGoal * sin(phi), ...
                    'r:', 'LineWidth', 1.3, 'DisplayName', 'Goal zone');
                markers = [markers, zone];
            end
        end

        function plotTrajectoryAndVectors(obj)
            % 2D XY path following with heading (psi) & course (chi) arrows.
            Simulator.createFigure('2D XY Path Following & Orientation Vectors');
            hold on;

            s = obj.history.state;
            x = s(1, :);
            y = s(2, :);
            psi = s(3, :);
            chi = obj.history.courseAngle.';
            speed = hypot(s(4, :), s(5, :));

            if obj.useGuidance
                obj.plotReferenceRoute(gca, true);
            end

            plot(x, y, 'b-', 'LineWidth', 1.8, 'DisplayName', 'Robot Trajectory');

            % Fixed-length non-overlapping orientation quiver arrows
            arrowScale = 0.45;
            nPts = numel(x);
            arrowStep = max(1, ceil(nPts / 14));
            idx = 1:arrowStep:nPts;
            quiver(x(idx), y(idx), arrowScale * cos(psi(idx)), arrowScale * sin(psi(idx)), 0, ...
                'Color', [0.85, 0.33, 0.10], 'LineWidth', 1.3, 'MaxHeadSize', 0.45, ...
                'DisplayName', 'Heading \psi');

            movingIdx = idx(speed(idx) >= 1e-3);
            if ~isempty(movingIdx)
                quiver(x(movingIdx), y(movingIdx), ...
                    arrowScale * cos(chi(movingIdx)), arrowScale * sin(chi(movingIdx)), 0, ...
                    'Color', [0.00, 0.68, 0.85], 'LineWidth', 1.2, 'MaxHeadSize', 0.45, ...
                    'DisplayName', 'Course \chi');
            end

            plot(x(1), y(1), 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g', 'DisplayName', 'Start');
            plot(x(end), y(end), 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r', 'DisplayName', 'End');

            grid on;
            axis equal;
            xlabel('X [m]');
            ylabel('Y [m]');
            title('2D XY Path Following & Orientation Vectors (\psi vs. \chi)');
            legend('Location', 'best');
        end

        function plotAngleTracking(obj, ax)
            % Path tangent, LOS command, heading, and course vs. time.
            hold(ax, 'on');

            t = obj.history.t;
            psiU = unwrap(ThrustThetaController.wrapAngleToPi(obj.history.state(3, :).'));
            thetaCmdU = Simulator.unwrapAligned(obj.history.theta_cmd, psiU(1));
            chiU = Simulator.unwrapAligned(obj.history.courseAngle, psiU(1));

            if obj.useGuidance
                thetaPU = Simulator.unwrapAligned(obj.history.pathTangentAngle, psiU(1));
                plot(ax, t, rad2deg(thetaPU), 'k:', 'LineWidth', 1.6, 'DisplayName', '\theta_p (path tangent)');
            end
            plot(ax, t, rad2deg(thetaCmdU), 'r--', 'LineWidth', 1.5, 'DisplayName', '\theta_{cmd} (LOS)');
            plot(ax, t, rad2deg(psiU), 'b-', 'LineWidth', 1.7, 'DisplayName', '\psi (heading)');
            plot(ax, t, rad2deg(chiU), '-', 'Color', [0.00, 0.68, 0.85], ...
                'LineWidth', 1.4, 'DisplayName', '\chi (course)');

            grid(ax, 'on');
            xlabel(ax, 'Time [s]');
            ylabel(ax, 'Angle [deg]');
            title(ax, 'Angle Tracking');
            legend(ax, 'Location', 'best');
        end

        function plotSideslipAndCurvature(obj, ax)
            % Sideslip angle beta(t) vs. signed path curvature kappa(t).

            t = obj.history.t;
            betaDeg = rad2deg(obj.history.sideslipAngle);
            kappa = obj.history.curvature;

            yyaxis(ax, 'left');
            plot(ax, t, betaDeg, 'b-', 'LineWidth', 1.7, 'DisplayName', '\beta (sideslip)');
            yline(ax, 0.0, 'b:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
            ylabel(ax, 'Sideslip Angle \beta [deg]');

            yyaxis(ax, 'right');
            plot(ax, t, kappa, 'Color', [0.85, 0.33, 0.10], 'LineStyle', '-', ...
                'LineWidth', 1.6, 'DisplayName', '\kappa (curvature)');
            yline(ax, 0.0, '--', 'Color', [0.85, 0.33, 0.10], 'LineWidth', 0.9, 'HandleVisibility', 'off');
            ylabel(ax, 'Signed Curvature \kappa [1/m]');

            grid(ax, 'on');
            xlabel(ax, 'Time [s]');
            title(ax, {'Sideslip & Curvature', sprintf('max|\\beta|=%.2f deg, max|\\kappa|=%.2f 1/m', ...
                max(abs(betaDeg)), max(abs(kappa)))});
            legend(ax, 'Location', 'best');
        end

        function plotTrackingErrors(obj, ax)
            % Cross-track error e_y(t) and heading error e_psi(t).

            t = obj.history.t;
            ey = obj.history.crossTrackError;
            ePsiDeg = rad2deg(ThrustThetaController.wrapAngleToPi(obj.history.headingError));

            yyaxis(ax, 'left');
            plot(ax, t, ey, 'b-', 'LineWidth', 1.7, 'DisplayName', 'e_y (cross-track)');
            yline(ax, 0.0, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
            ylabel(ax, 'Cross-Track Error e_y [m]');

            yyaxis(ax, 'right');
            plot(ax, t, ePsiDeg, 'r-', 'LineWidth', 1.4, 'DisplayName', 'e_\psi (heading)');
            ylabel(ax, 'Heading Error e_\psi [deg]');

            grid(ax, 'on');
            xlabel(ax, 'Time [s]');
            title(ax, {'Cross-Track & Heading Errors', sprintf('max|e_y|=%.2f m, rms(e_y)=%.2f m', ...
                max(abs(ey)), sqrt(mean(ey.^2)))});
            legend(ax, 'Location', 'best');
        end

        function plotBodyVelocities(obj, layout)
            % Body-frame surge (u), sway (v), and yaw rate (r).
            ax = nexttile(layout);

            t = obj.history.t;
            s = obj.history.state;

            yyaxis(ax, 'left');
            plot(ax, t, s(4, :), 'b-', 'LineWidth', 1.7, 'DisplayName', 'u (surge)');
            hold(ax, 'on');
            plot(ax, t, s(5, :), 'Color', [0.00, 0.68, 0.85], 'LineStyle', '--', ...
                'LineWidth', 1.5, 'DisplayName', 'v (sway)');
            ylabel(ax, 'Linear Velocity [m/s]');

            yyaxis(ax, 'right');
            plot(ax, t, s(6, :), 'm-', 'LineWidth', 1.5, 'DisplayName', 'r (yaw rate)');
            ylabel(ax, 'Angular Rate [rad/s]');

            grid(ax, 'on');
            title(ax, 'Body-Frame Velocities (u, v, r)');
            legend(ax, 'Location', 'best');
        end

        function plotWheelThrusts(obj, layout)
            % Individual wheel thrusts F_L, F_R vs. limits & T_cmd.
            ax = nexttile(layout);
            hold(ax, 'on');

            t = obj.history.t;
            F = obj.history.wheelThrusts;

            plot(ax, t, F(1, :), 'b-', 'LineWidth', 1.6, 'DisplayName', 'F_L (left wheel)');
            plot(ax, t, F(2, :), 'Color', [0.85, 0.33, 0.10], 'LineStyle', '-', ...
                'LineWidth', 1.6, 'DisplayName', 'F_R (right wheel)');
            plot(ax, t, obj.history.T_cmd, 'k:', 'LineWidth', 1.5, 'DisplayName', 'T_{cmd} (total desired)');
            yline(ax, obj.allocator.F_max, 'k--', 'F_{max}', 'LineWidth', 1.1, ...
                'LabelHorizontalAlignment', 'left', 'DisplayName', 'Saturation limits');
            yline(ax, obj.allocator.F_min, 'k--', 'F_{min}', 'LineWidth', 1.1, ...
                'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');

            grid(ax, 'on');
            ylabel(ax, 'Thrust [N]');
            title(ax, 'Individual Wheel Thrusts vs. Saturation Limits');
            legend(ax, 'Location', 'best');
        end

        function plotKineticEnergy(obj, layout)
            % Translational, rotational, and total kinetic energy.
            ax = nexttile(layout);
            hold(ax, 'on');

            t = obj.history.t;
            plot(ax, t, obj.history.kineticEnergyTotal, 'k-', 'LineWidth', 1.8, ...
                'DisplayName', 'Total K');
            plot(ax, t, obj.history.kineticEnergyTrans, 'b--', 'LineWidth', 1.5, ...
                'DisplayName', 'Translational K_{trans}');
            plot(ax, t, obj.history.kineticEnergyRot, 'r:', 'LineWidth', 1.7, ...
                'DisplayName', 'Rotational K_{rot}');

            grid(ax, 'on');
            ylabel(ax, 'Kinetic Energy [J]');
            title(ax, 'Robot Kinetic Energy Breakdown');
            legend(ax, 'Location', 'best');
        end

        function plotTrajectoryDegradation(obj)
            % True vs. EKF-estimated trajectory and path degradation.
            Simulator.createFigure('True vs. Estimated Trajectory & Path Degradation');
            hold on;

            if obj.useGuidance
                obj.plotReferenceRoute(gca, true);
            end

            xTrue = obj.history.state(1, :);
            yTrue = obj.history.state(2, :);
            xHat = obj.history.x_hat(1, :);
            yHat = obj.history.x_hat(2, :);

            plot(xTrue, yTrue, 'b-', 'LineWidth', 1.9, ...
                'DisplayName', 'True trajectory x_{true}(t)');
            plot(xHat, yHat, 'r--', 'LineWidth', 1.6, ...
                'DisplayName', 'EKF estimate x_{hat}(t)');
            plot(xTrue(1), yTrue(1), 'go', 'MarkerSize', 8, ...
                'MarkerFaceColor', 'g', 'DisplayName', 'Start');
            plot(xTrue(end), yTrue(end), 'bs', 'MarkerSize', 7, ...
                'MarkerFaceColor', 'b', 'DisplayName', 'True End');
            plot(xHat(end), yHat(end), 'r^', 'MarkerSize', 7, ...
                'MarkerFaceColor', 'r', 'DisplayName', 'EKF End');

            grid on;
            axis equal;
            xlabel('X [m]');
            ylabel('Y [m]');
            title('True vs. Estimated Trajectory & Path Degradation (Dead Reckoning)');
            legend('Location', 'best');
        end

        function plotEstimationErrors(obj, layout)
            % Position estimation errors with +/-3-sigma bounds.
            ax = nexttile(layout);
            hold(ax, 'on');

            t = obj.history.t;
            e = obj.history.estimationError;
            ex = e(1, :).';
            ey = e(2, :).';
            drift = hypot(ex, ey);

            Pdiag = max(obj.history.covarianceDiag, 0.0);
            sigX = 3.0 * sqrt(Pdiag(1, :).');
            sigY = 3.0 * sqrt(Pdiag(2, :).');
            sigDrift = 3.0 * sqrt(Pdiag(1, :).' + Pdiag(2, :).');

            plot(ax, t, ex, 'b-', 'LineWidth', 1.5, 'DisplayName', 'e_x = x - x_{hat}');
            plot(ax, t, ey, '-', 'Color', [0.00, 0.68, 0.85], ...
                'LineWidth', 1.4, 'DisplayName', 'e_y = y - y_{hat}');
            plot(ax, t, drift, 'k-', 'LineWidth', 1.9, ...
                'DisplayName', '||p - p_{hat}||');
            plot(ax, t, +sigX, 'r--', 'LineWidth', 1.1, ...
                'DisplayName', '+/-3\sigma_x bound');
            plot(ax, t, -sigX, 'r--', 'LineWidth', 1.1, 'HandleVisibility', 'off');
            plot(ax, t, +sigY, ':', 'Color', [0.75, 0.00, 0.75], ...
                'LineWidth', 1.2, 'DisplayName', '+/-3\sigma_y bound');
            plot(ax, t, -sigY, ':', 'Color', [0.75, 0.00, 0.75], ...
                'LineWidth', 1.2, 'HandleVisibility', 'off');
            plot(ax, t, sigDrift, '-.', 'Color', [0.45, 0.45, 0.45], ...
                'LineWidth', 1.0, 'DisplayName', '3\sigma drift bound');

            grid(ax, 'on');
            ylabel(ax, 'Position Error / Bound [m]');
            title(ax, 'Estimation Errors & 3-Sigma Covariance Bounds');
            legend(ax, 'Location', 'best');
        end

        function plotHeadingAndIMU(obj, layout)
            % True vs. estimated heading and raw IMU signals.
            ax = nexttile(layout);

            t = obj.history.t;
            psiTrueU = Simulator.unwrapAligned(obj.history.state(3, :).', 0.0);
            psiHatU = Simulator.unwrapAligned(obj.history.x_hat(3, :).', psiTrueU(1));

            yyaxis(ax, 'left');
            plot(ax, t, rad2deg(psiTrueU), 'b-', 'LineWidth', 1.8, ...
                'DisplayName', '\psi_{true} [deg]');
            hold(ax, 'on');
            plot(ax, t, rad2deg(psiHatU), 'r--', 'LineWidth', 1.6, ...
                'DisplayName', '\psi_{hat} [deg]');
            ylabel(ax, 'Heading \psi [deg]');

            yyaxis(ax, 'right');
            plot(ax, t, obj.history.imuOmegaZ, '-', 'Color', [0.85, 0.33, 0.10], ...
                'LineWidth', 1.1, 'DisplayName', 'Gyro \omega_z [rad/s]');
            hold(ax, 'on');
            plot(ax, t, obj.history.imuAccel(1, :), '-', 'Color', [0.00, 0.68, 0.85], ...
                'LineWidth', 1.0, 'DisplayName', 'Accel a_x [m/s^2]');
            plot(ax, t, obj.history.imuAccel(2, :), ':', 'Color', [0.49, 0.18, 0.56], ...
                'LineWidth', 1.2, 'DisplayName', 'Accel a_y [m/s^2]');
            ylabel(ax, 'Raw IMU Signals [rad/s] or [m/s^2]');

            grid(ax, 'on');
            title(ax, 'Heading Estimation & Raw IMU Measurements');
            legend(ax, 'Location', 'best');
        end

        function plotBeaconGeometryAndFixes(obj)
            % Beacon geometry, true/estimated paths, ML fixes & 2-sigma ellipses.
            Simulator.createFigure('Beacon Geometry & Multilateration Fixes');
            hold on;

            if obj.useGuidance
                obj.plotReferenceRoute(gca, false);
            end

            xTrue = obj.history.state(1, :);
            yTrue = obj.history.state(2, :);
            xHat = obj.history.x_hat(1, :);
            yHat = obj.history.x_hat(2, :);
            plot(xTrue, yTrue, 'b-', 'LineWidth', 1.9, ...
                'DisplayName', 'True trajectory x_{true}(t)');
            plot(xHat, yHat, 'r--', 'LineWidth', 1.6, ...
                'DisplayName', 'EKF estimate x_{hat}(t)');

            bp = obj.beacons.positions;
            plot(bp(:, 1), bp(:, 2), '^', 'Color', [0.0, 0.45, 0.0], ...
                'MarkerSize', 9, 'MarkerFaceColor', [0.20, 0.80, 0.20], ...
                'LineStyle', 'none', 'DisplayName', 'Fixed Beacons');
            for i = 1:size(bp, 1)
                text(bp(i, 1) + 0.35, bp(i, 2) + 0.35, sprintf('B%d', i), ...
                    'FontWeight', 'bold', 'Color', [0.0, 0.35, 0.0], ...
                    'HandleVisibility', 'off');
            end

            validIdx = find(~isnan(obj.history.mlPosition(1, :)));
            if ~isempty(validIdx)
                mlPos = obj.history.mlPosition(:, validIdx);
                plot(mlPos(1, :), mlPos(2, :), 'mo', 'MarkerSize', 4, ...
                    'LineStyle', 'none', 'DisplayName', 'Multilateration fixes p_{ml}');

                nFixes = numel(validIdx);
                nEll = min(15, nFixes);
                ellPick = unique(round(linspace(1, nFixes, nEll)), 'stable');
                theta = linspace(0.0, 2.0 * pi, 64);
                firstEll = true;
                for j = 1:numel(ellPick)
                    colIdx = validIdx(ellPick(j));
                    c = obj.history.mlCovariance(:, colIdx);
                    Rm = [c(1), c(2); c(3), c(4)];
                    if any(~isfinite(Rm(:)))
                        continue;
                    end
                    Rm = 0.5 * (Rm + Rm');
                    [V, D] = eig(Rm);
                    radii = 2.0 * sqrt(max(diag(D), 0.0));
                    if any(radii <= 0)
                        continue;
                    end
                    center = mlPos(:, ellPick(j));
                    pts = center + V * diag(radii) * [cos(theta); sin(theta)];
                    if firstEll
                        plot(pts(1, :), pts(2, :), '-', 'Color', [0.75, 0.0, 0.75], ...
                            'LineWidth', 1.0, 'DisplayName', '2\sigma ML covariance');
                        firstEll = false;
                    else
                        plot(pts(1, :), pts(2, :), '-', 'Color', [0.75, 0.0, 0.75], ...
                            'LineWidth', 1.0, 'HandleVisibility', 'off');
                    end
                end
            end

            grid on;
            axis equal;
            xlabel('X [m]');
            ylabel('Y [m]');
            title('Beacon Geometry, Multilateration Fixes & 2\sigma Covariance Ellipses');
            legend('Location', 'best');
        end

        function plotMultilaterationErrorVsEKF(obj, layout)
            % Actual ML fix error, propagated bound, and EKF position error.
            ax = nexttile(layout);
            hold(ax, 'on');

            t = obj.history.t;
            e = obj.history.estimationError;
            ekfPosErr = hypot(e(1, :).', e(2, :).');
            plot(ax, t, ekfPosErr, 'b-', 'LineWidth', 1.7, ...
                'DisplayName', 'EKF position error ||p_{hat} - p_{true}||');

            validIdx = find(~isnan(obj.history.mlPosition(1, :)));
            if ~isempty(validIdx)
                tFix = t(validIdx);
                pMl = obj.history.mlPosition(:, validIdx);
                pTrue = obj.history.state(1:2, validIdx);
                errMl = hypot(pMl(1, :).' - pTrue(1, :).', pMl(2, :).' - pTrue(2, :).');
                traceR = sum(obj.history.mlCovarianceDiag(:, validIdx), 1).';
                traceR = max(traceR, 0.0);
                sigBound = sqrt(traceR);

                plot(ax, tFix, errMl, 'mo-', 'MarkerSize', 4, 'LineWidth', 1.0, ...
                    'DisplayName', 'Actual ML error ||p_{ml} - p_{true}||');
                plot(ax, tFix, sigBound, 'm--', 'LineWidth', 1.4, ...
                    'DisplayName', 'Propagated 1\sigma bound sqrt(trace(R_{pos}))');
                plot(ax, tFix, 2.0 * sigBound, 'm:', 'LineWidth', 1.4, ...
                    'DisplayName', 'Propagated 2\sigma bound');
            end

            grid(ax, 'on');
            ylabel(ax, 'Position Error / Bound [m]');
            title(ax, 'Multilateration Error, Covariance Bounds & EKF Error');
            legend(ax, 'Location', 'best');
        end

        function plotObstacleAvoidance(obj)
            % 2D XY obstacle avoidance with initial/final obstacles,
            % travel segments, inflated safety rings, and collision-free marker.
            Simulator.createFigure('2D XY Obstacle Avoidance Trajectory');
            hold on;

            if obj.useGuidance
                obj.plotReferenceRoute(gca, false);
            end

            xTrue = obj.history.state(1, :);
            yTrue = obj.history.state(2, :);
            xHat = obj.history.x_hat(1, :);
            yHat = obj.history.x_hat(2, :);
            plot(xTrue, yTrue, 'b-', 'LineWidth', 1.9, ...
                'DisplayName', 'True trajectory x_{true}(t)');
            plot(xHat, yHat, 'r--', 'LineWidth', 1.5, ...
                'DisplayName', 'Estimated trajectory x_{hat}(t)');

            snap = obj.obstacles.getSnapshot();
            radii = snap.radii;
            finalCenters = snap.centers;
            initialCenters = obj.history.obstacleCenters(:, :, 1);
            segments = obj.obstacles.getTravelSegments();
            phi = linspace(0.0, 2.0 * pi, 80);

            firstTravel = true;
            firstInit = true;
            firstFinal = true;
            firstInflated = true;
            for i = 1:numel(radii)
                if segments.isMoving(i)
                    if firstTravel
                        plot([segments.startPoints(1, i), segments.endPoints(1, i)], ...
                            [segments.startPoints(2, i), segments.endPoints(2, i)], ...
                            '-', 'Color', [0.72, 0.72, 0.72], 'LineWidth', 0.9, ...
                            'DisplayName', 'Obstacle travel segment');
                        firstTravel = false;
                    else
                        plot([segments.startPoints(1, i), segments.endPoints(1, i)], ...
                            [segments.startPoints(2, i), segments.endPoints(2, i)], ...
                            '-', 'Color', [0.72, 0.72, 0.72], 'LineWidth', 0.9, ...
                            'HandleVisibility', 'off');
                    end
                end

                if firstInit
                    plot(initialCenters(1, i) + radii(i) * cos(phi), ...
                        initialCenters(2, i) + radii(i) * sin(phi), '--', ...
                        'Color', [0.65, 0.65, 0.65], 'LineWidth', 1.0, ...
                        'DisplayName', 'Initial obstacle boundary (t=0)');
                    firstInit = false;
                else
                    plot(initialCenters(1, i) + radii(i) * cos(phi), ...
                        initialCenters(2, i) + radii(i) * sin(phi), '--', ...
                        'Color', [0.65, 0.65, 0.65], 'LineWidth', 1.0, ...
                        'HandleVisibility', 'off');
                end

                if firstFinal
                    plot(finalCenters(1, i) + radii(i) * cos(phi), ...
                        finalCenters(2, i) + radii(i) * sin(phi), '-', ...
                        'Color', [0.15, 0.15, 0.15], 'LineWidth', 1.5, ...
                        'DisplayName', 'Final obstacle boundary');
                    firstFinal = false;
                else
                    plot(finalCenters(1, i) + radii(i) * cos(phi), ...
                        finalCenters(2, i) + radii(i) * sin(phi), '-', ...
                        'Color', [0.15, 0.15, 0.15], 'LineWidth', 1.5, ...
                        'HandleVisibility', 'off');
                end

                rEff = radii(i) + obj.obstacles.robotRadius + obj.obstacles.safetyMargin;
                if firstInflated
                    plot(finalCenters(1, i) + rEff * cos(phi), ...
                        finalCenters(2, i) + rEff * sin(phi), ':', ...
                        'Color', [0.85, 0.33, 0.10], 'LineWidth', 1.3, ...
                        'DisplayName', 'Inflated safety ring R_{eff}');
                    firstInflated = false;
                else
                    plot(finalCenters(1, i) + rEff * cos(phi), ...
                        finalCenters(2, i) + rEff * sin(phi), ':', ...
                        'Color', [0.85, 0.33, 0.10], 'LineWidth', 1.3, ...
                        'HandleVisibility', 'off');
                end
            end

            [minClearance, idxMin] = min(obj.history.minClearance);
            if isfinite(minClearance)
                if minClearance >= 0.0
                    plot(xTrue(idxMin), yTrue(idxMin), 'gp', 'MarkerSize', 12, ...
                        'MarkerFaceColor', [0.10, 0.80, 0.20], ...
                        'DisplayName', sprintf('Closest approach (%.2f m)', minClearance));
                else
                    plot(xTrue(idxMin), yTrue(idxMin), 'rx', 'MarkerSize', 12, ...
                        'LineWidth', 2.0, ...
                        'DisplayName', sprintf('Collision (%.2f m)', minClearance));
                end
            end
            plot(xTrue(1), yTrue(1), 'go', 'MarkerSize', 8, ...
                'MarkerFaceColor', 'g', 'DisplayName', 'Start');
            plot(xTrue(end), yTrue(end), 'rs', 'MarkerSize', 8, ...
                'MarkerFaceColor', 'r', 'DisplayName', 'End');

            grid on;
            axis equal;
            xlabel('X [m]');
            ylabel('Y [m]');
            if any(obj.history.collision)
                title('2D XY Obstacle Avoidance Trajectory (Collision Detected)');
            else
                title('2D XY Obstacle Avoidance Trajectory (Collision-Free)');
            end
            legend('Location', 'best');
        end

        function plotMinimumClearance(obj, ax)
            % Minimum true obstacle clearance vs. time [m].
            hold(ax, 'on');

            t = obj.history.t;
            clearance = obj.history.minClearance;
            plot(ax, t, clearance, 'b-', 'LineWidth', 1.8, ...
                'DisplayName', 'True clearance');
            yline(ax, 0.0, 'r--', 'Zero clearance', 'LineWidth', 1.2, ...
                'DisplayName', 'Zero clearance');
            yline(ax, obj.obstacles.safetyMargin, 'k:', 'Safety margin', ...
                'LineWidth', 1.2, 'DisplayName', 'Safety margin');

            grid(ax, 'on');
            xlabel(ax, 'Time [s]');
            ylabel(ax, 'Minimum Clearance [m]');
            title(ax, {'Minimum Clearance', sprintf('min=%.2f m, collisions=%d', ...
                min(clearance), nnz(obj.history.collision))});
            legend(ax, 'Location', 'best');
        end
    end

    methods (Static, Access = private)
        function cfg = parseAnimationConfig(config)
            % parseAnimationConfig Validates config.animation with safe defaults.
            defaults = struct( ...
                'enabled', false, ...
                'frame_stride', 10, ...
                'pause_dt', 0.02, ...
                'save_gif', false, ...
                'gif_filename', 'obstacle_avoidance_guidance.gif', ...
                'trail_length', 150);
            if ~isfield(config, 'animation')
                cfg = defaults;
                return;
            end

            raw = config.animation;
            if ~(isstruct(raw) && isscalar(raw))
                error('PIDProject:Simulator:InvalidAnimationConfig', ...
                    'config.animation must be a scalar struct.');
            end
            requiredFields = fieldnames(defaults);
            for i = 1:numel(requiredFields)
                if ~isfield(raw, requiredFields{i})
                    error('PIDProject:Simulator:InvalidAnimationConfig', ...
                        'config.animation is missing required field: %s', ...
                        requiredFields{i});
                end
            end

            enabled = raw.enabled;
            if ~(isscalar(enabled) && (islogical(enabled) || isnumeric(enabled)) && ...
                    ismember(double(enabled), [0.0, 1.0]))
                error('PIDProject:Simulator:InvalidAnimationConfig', ...
                    'config.animation.enabled must be a logical scalar.');
            end
            frameStride = raw.frame_stride;
            if ~(isnumeric(frameStride) && isreal(frameStride) && ...
                    isscalar(frameStride) && isfinite(frameStride) && ...
                    frameStride >= 1 && frameStride == floor(frameStride))
                error('PIDProject:Simulator:InvalidAnimationConfig', ...
                    'config.animation.frame_stride must be a positive integer.');
            end
            pauseDt = raw.pause_dt;
            if ~(isnumeric(pauseDt) && isreal(pauseDt) && isscalar(pauseDt) && ...
                    isfinite(pauseDt) && pauseDt >= 0)
                error('PIDProject:Simulator:InvalidAnimationConfig', ...
                    'config.animation.pause_dt must be a finite non-negative scalar [s].');
            end
            saveGif = raw.save_gif;
            if ~(isscalar(saveGif) && (islogical(saveGif) || isnumeric(saveGif)) && ...
                    ismember(double(saveGif), [0.0, 1.0]))
                error('PIDProject:Simulator:InvalidAnimationConfig', ...
                    'config.animation.save_gif must be a logical scalar.');
            end
            gifFilename = raw.gif_filename;
            if ~((ischar(gifFilename) && isrow(gifFilename)) || ...
                    (isstring(gifFilename) && isscalar(gifFilename)))
                error('PIDProject:Simulator:InvalidAnimationConfig', ...
                    'config.animation.gif_filename must be a char row vector or string scalar.');
            end
            gifFilename = char(gifFilename);
            if isempty(strtrim(gifFilename))
                error('PIDProject:Simulator:InvalidAnimationConfig', ...
                    'config.animation.gif_filename must be non-empty.');
            end
            trailLength = raw.trail_length;
            if ~(isnumeric(trailLength) && isreal(trailLength) && ...
                    isscalar(trailLength) && isfinite(trailLength) && ...
                    trailLength >= 1 && trailLength == floor(trailLength))
                error('PIDProject:Simulator:InvalidAnimationConfig', ...
                    'config.animation.trail_length must be a positive integer.');
            end

            cfg = struct( ...
                'enabled', logical(enabled), ...
                'frame_stride', double(frameStride), ...
                'pause_dt', double(pauseDt), ...
                'save_gif', logical(saveGif), ...
                'gif_filename', gifFilename, ...
                'trail_length', double(trailLength));
        end

        function rgb = fadingTrailColors(baseColor, n)
            % fadingTrailColors Returns n RGB rows fading from light to baseColor.
            alpha = linspace(0.08, 0.95, n).';
            rgb = 1.0 - alpha .* (1.0 - baseColor(:).');
        end

        function layout = createTimeSeriesLayout(figTitle, panelCount)
            fig = Simulator.createFigure(figTitle);
            layout = tiledlayout(fig, panelCount, 1, ...
                'TileSpacing', 'compact', 'Padding', 'compact');
            xlabel(layout, 'Time [s]');
        end

        function fig = createFigure(figTitle)
            % Use one window size and let MATLAB number figures as they open.
            fig = figure('Name', figTitle, 'NumberTitle', 'on', 'Color', 'w', ...
                'WindowStyle', 'normal', 'Units', 'pixels', 'Position', [70, 40, 832, 560]);
        end

        function unwrapped = unwrapAligned(angles, refStart)
            % unwrapAligned Wraps, unwraps, and shifts angles [rad] to align with refStart.
            wrapped = ThrustThetaController.wrapAngleToPi(angles(:));
            unwrapped = unwrap(wrapped);
            shift = 2.0 * pi * round((refStart - unwrapped(1)) / (2.0 * pi));
            unwrapped = unwrapped + shift;
        end
    end
end
