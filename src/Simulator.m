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
    % dt and ONLY its instantaneous snapshot (centers, radii) is passed to
    % GuidanceController, keeping guidance completely agnostic to the obstacle
    % motion law.
    %
    % Logs pose, velocities, EKF estimate x_hat, estimation error e_est,
    % covariance diagonal diag(P), raw IMU measurements, multilateration fixes
    % p_ml, propagated covariance diag(R_pos), position innovations, obstacle
    % center history (2xMxN), minimum true obstacle clearance [m], and
    % collision flags, plus commands, course angle (chi), sideslip angle (beta),
    % path tangent angle (theta_p), cross-track error (e_y), heading error
    % (e_psi), arc-length progress, look-ahead targets, signed curvature
    % (kappa), wrenches, wheel thrusts, and kinetic energy. Generates 14
    % dedicated standalone diagnostic figures gated behind config.terminal.plot.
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
        robot InWheelRobot2D
        allocator ControlAllocator
        controller ThrustThetaController
        path SplinePath2D = SplinePath2D.empty(0, 0)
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
        history struct = struct()
    end

    methods
        function obj = Simulator(config, robot, allocator, controller, path, guidance, imu, ekf, beacons, mlEstimator, obstacles)
            % Simulator Constructor.
            % Optional arguments path (SplinePath2D) and guidance (GuidanceController)
            % enable closed-loop spline path following when both are supplied.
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
                path SplinePath2D = SplinePath2D.empty(0, 0)
                guidance GuidanceController = GuidanceController.empty(0, 0)
                imu IMUSensor2D = IMUSensor2D.empty(0, 0)
                ekf KalmanFilter2D = KalmanFilter2D.empty(0, 0)
                beacons RangeBearingSensor2D = RangeBearingSensor2D.empty(0, 0)
                mlEstimator MultilaterationEstimator = MultilaterationEstimator.empty(0, 0)
                obstacles ObstacleField2D = ObstacleField2D.empty(0, 0)
            end

            hasPath = ~isempty(path);
            hasGuidance = ~isempty(guidance);
            if hasPath ~= hasGuidance
                error('PIDProject:Simulator:InvalidGuidanceConfig', ...
                    'Both path (SplinePath2D) and guidance (GuidanceController) must be provided together.');
            end
            if hasPath && (~isscalar(path) || ~isscalar(guidance))
                error('PIDProject:Simulator:InvalidGuidanceConfig', ...
                    'path and guidance must each be scalar objects.');
            end
            obj.useGuidance = hasPath && hasGuidance;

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
            obj.robot = robot;
            obj.allocator = allocator;
            obj.controller = controller;
            obj.path = path;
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

            if debugEnabled
                if obj.useGuidance
                    fprintf('[Simulator] Starting guided simulation: path=%.2f m, L_d=%.2f m, t_end=%.2f s, dt=%.3f s\n', ...
                        obj.path.totalLength, obj.guidance.L_d, tEnd, dt);
                else
                    fprintf('[Simulator] Starting 2D robot simulation: t_end=%.2f s, dt=%.3f s, steps=%d\n', ...
                        tEnd, dt, nSteps);
                end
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

                % High-level command source (consumes x_hat, not x_true)
                if obj.useGuidance
                    [guidCmd, goalNow, gDiag] = obj.guidance.compute( ...
                        xFeedback, obj.path, obsSnapshot);
                    TCmd = guidCmd(1);
                    thetaCmd = guidCmd(2);

                    obj.history.pathTangentAngle(stepIdx) = gDiag.theta_p;
                    obj.history.crossTrackError(stepIdx) = gDiag.e_y;
                    obj.history.arcLength(stepIdx) = gDiag.s_closest;
                    obj.history.curvature(stepIdx) = gDiag.kappa;
                    obj.history.closestPoints(:, stepIdx) = gDiag.p_closest;
                    obj.history.lookaheadPoints(:, stepIdx) = gDiag.p_la;
                    obj.history.goalReached(stepIdx) = goalNow;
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
    end

    methods (Access = private)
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
            % plotDiagnosticFigures Generates 14 dedicated standalone figures.
            obj.plotFigure1TrajectoryAndVectors();
            obj.plotFigure2AngleTracking();
            if obj.useGuidance
                obj.plotFigure3SideslipAndCurvature();
                obj.plotFigure4TrackingErrors();
            end
            obj.plotFigure5BodyVelocities();
            obj.plotFigure6WheelThrusts();
            obj.plotFigure7KineticEnergy();
            if obj.hasEKF
                obj.plotFigure8TrajectoryDegradation();
                obj.plotFigure9EstimationErrors();
                obj.plotFigure10HeadingAndIMU();
            end
            if obj.beaconUpdatesEnabled() && ...
                    any(~isnan(obj.history.mlPosition(1, :)))
                obj.plotFigure11BeaconGeometryAndFixes();
                obj.plotFigure12MultilaterationErrorVsEKF();
            end
            if obj.hasObstacles && size(obj.history.obstacleCenters, 2) > 0
                obj.plotFigure13ObstacleAvoidance();
                obj.plotFigure14MinimumClearance();
            end
        end

        function plotFigure1TrajectoryAndVectors(obj)
            % Figure 1: 2D XY path following with heading (psi) & course (chi) arrows.
            Simulator.createFigure('Fig 1: 2D XY Path Following & Orientation Vectors', 1);
            hold on;

            s = obj.history.state;
            x = s(1, :);
            y = s(2, :);
            psi = s(3, :);
            chi = obj.history.courseAngle.';
            speed = hypot(s(4, :), s(5, :));

            if obj.useGuidance
                samples = obj.path.getSampledPath();
                wps = obj.path.waypoints;
                plot(samples.points(1, :), samples.points(2, :), 'k--', ...
                    'LineWidth', 1.4, 'DisplayName', 'Spline Path');
                plot(wps(:, 1), wps(:, 2), 'ko', 'MarkerSize', 6, ...
                    'MarkerFaceColor', [0.95, 0.80, 0.20], 'DisplayName', 'Waypoints');

                phi = linspace(0.0, 2.0 * pi, 80);
                rGoal = obj.guidance.r_goal;
                plot(wps(end, 1) + rGoal * cos(phi), wps(end, 2) + rGoal * sin(phi), ...
                    'r:', 'LineWidth', 1.3, 'DisplayName', 'Goal Zone');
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

        function plotFigure2AngleTracking(obj)
            % Figure 2: Path tangent, LOS command, heading, and course vs. time.
            Simulator.createFigure('Fig 2: Angle Tracking', 2);
            hold on;

            t = obj.history.t;
            psiU = unwrap(ThrustThetaController.wrapAngleToPi(obj.history.state(3, :).'));
            thetaCmdU = Simulator.unwrapAligned(obj.history.theta_cmd, psiU(1));
            chiU = Simulator.unwrapAligned(obj.history.courseAngle, psiU(1));

            if obj.useGuidance
                thetaPU = Simulator.unwrapAligned(obj.history.pathTangentAngle, psiU(1));
                plot(t, rad2deg(thetaPU), 'k:', 'LineWidth', 1.6, 'DisplayName', '\theta_p (path tangent)');
            end
            plot(t, rad2deg(thetaCmdU), 'r--', 'LineWidth', 1.5, 'DisplayName', '\theta_{cmd} (LOS)');
            plot(t, rad2deg(psiU), 'b-', 'LineWidth', 1.7, 'DisplayName', '\psi (heading)');
            plot(t, rad2deg(chiU), '-', 'Color', [0.00, 0.68, 0.85], ...
                'LineWidth', 1.4, 'DisplayName', '\chi (course)');

            grid on;
            xlabel('Time [s]');
            ylabel('Angle [deg]');
            title('Angle Tracking: Path Tangent, LOS Command, Heading & Course');
            legend('Location', 'best');
        end

        function plotFigure3SideslipAndCurvature(obj)
            % Figure 3: Sideslip angle beta(t) vs. signed path curvature kappa(t).
            Simulator.createFigure('Fig 3: Sideslip Angle & Curvature Coupling', 3);

            t = obj.history.t;
            betaDeg = rad2deg(obj.history.sideslipAngle);
            kappa = obj.history.curvature;

            yyaxis left;
            plot(t, betaDeg, 'b-', 'LineWidth', 1.7, 'DisplayName', '\beta (sideslip)');
            yline(0.0, 'b:', 'LineWidth', 0.9, 'HandleVisibility', 'off');
            ylabel('Sideslip Angle \beta [deg]');

            yyaxis right;
            plot(t, kappa, 'Color', [0.85, 0.33, 0.10], 'LineStyle', '-', ...
                'LineWidth', 1.6, 'DisplayName', '\kappa (curvature)');
            yline(0.0, '--', 'Color', [0.85, 0.33, 0.10], 'LineWidth', 0.9, 'HandleVisibility', 'off');
            ylabel('Signed Curvature \kappa [1/m]');

            grid on;
            xlabel('Time [s]');
            title(sprintf('Sideslip Angle & Path Curvature Coupling (max|\\beta|=%.2f deg, max|\\kappa|=%.2f 1/m)', ...
                max(abs(betaDeg)), max(abs(kappa))));
            legend('Location', 'best');
        end

        function plotFigure4TrackingErrors(obj)
            % Figure 4: Cross-track error e_y(t) and heading error e_psi(t).
            Simulator.createFigure('Fig 4: Cross-Track & Heading Errors', 4);

            t = obj.history.t;
            ey = obj.history.crossTrackError;
            ePsiDeg = rad2deg(ThrustThetaController.wrapAngleToPi(obj.history.headingError));

            yyaxis left;
            plot(t, ey, 'b-', 'LineWidth', 1.7, 'DisplayName', 'e_y (cross-track)');
            yline(0.0, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
            ylabel('Cross-Track Error e_y [m]');

            yyaxis right;
            plot(t, ePsiDeg, 'r-', 'LineWidth', 1.4, 'DisplayName', 'e_\psi (heading)');
            ylabel('Heading Error e_\psi [deg]');

            grid on;
            xlabel('Time [s]');
            title(sprintf('Cross-Track & Heading Errors (max|e_y|=%.2f m, rms(e_y)=%.2f m)', ...
                max(abs(ey)), sqrt(mean(ey.^2))));
            legend('Location', 'best');
        end

        function plotFigure5BodyVelocities(obj)
            % Figure 5: Body-frame surge (u), sway (v), and yaw rate (r).
            Simulator.createFigure('Fig 5: Body-Frame Velocities', 5);

            t = obj.history.t;
            s = obj.history.state;

            yyaxis left;
            plot(t, s(4, :), 'b-', 'LineWidth', 1.7, 'DisplayName', 'u (surge)');
            hold on;
            plot(t, s(5, :), 'Color', [0.00, 0.68, 0.85], 'LineStyle', '--', ...
                'LineWidth', 1.5, 'DisplayName', 'v (sway)');
            ylabel('Linear Velocity [m/s]');

            yyaxis right;
            plot(t, s(6, :), 'm-', 'LineWidth', 1.5, 'DisplayName', 'r (yaw rate)');
            ylabel('Angular Rate [rad/s]');

            grid on;
            xlabel('Time [s]');
            title('Body-Frame Velocities (u, v, r)');
            legend('Location', 'best');
        end

        function plotFigure6WheelThrusts(obj)
            % Figure 6: Individual wheel thrusts F_L, F_R vs. limits & T_cmd.
            Simulator.createFigure('Fig 6: Wheel Thrusts & Saturation Limits', 6);
            hold on;

            t = obj.history.t;
            F = obj.history.wheelThrusts;

            plot(t, F(1, :), 'b-', 'LineWidth', 1.6, 'DisplayName', 'F_L (left wheel)');
            plot(t, F(2, :), 'Color', [0.85, 0.33, 0.10], 'LineStyle', '-', ...
                'LineWidth', 1.6, 'DisplayName', 'F_R (right wheel)');
            plot(t, obj.history.T_cmd, 'k:', 'LineWidth', 1.5, 'DisplayName', 'T_{cmd} (total desired)');
            yline(obj.allocator.F_max, 'k--', 'F_{max}', 'LineWidth', 1.1, ...
                'LabelHorizontalAlignment', 'left', 'DisplayName', 'Saturation limits');
            yline(obj.allocator.F_min, 'k--', 'F_{min}', 'LineWidth', 1.1, ...
                'LabelHorizontalAlignment', 'left', 'HandleVisibility', 'off');

            grid on;
            xlabel('Time [s]');
            ylabel('Thrust [N]');
            title('Individual Wheel Thrusts vs. Saturation Limits');
            legend('Location', 'best');
        end

        function plotFigure7KineticEnergy(obj)
            % Figure 7: Translational, rotational, and total kinetic energy.
            Simulator.createFigure('Fig 7: Kinetic Energy Breakdown', 7);
            hold on;

            t = obj.history.t;
            plot(t, obj.history.kineticEnergyTotal, 'k-', 'LineWidth', 1.8, ...
                'DisplayName', 'Total K');
            plot(t, obj.history.kineticEnergyTrans, 'b--', 'LineWidth', 1.5, ...
                'DisplayName', 'Translational K_{trans}');
            plot(t, obj.history.kineticEnergyRot, 'r:', 'LineWidth', 1.7, ...
                'DisplayName', 'Rotational K_{rot}');

            grid on;
            xlabel('Time [s]');
            ylabel('Kinetic Energy [J]');
            title('Robot Kinetic Energy Breakdown');
            legend('Location', 'best');
        end

        function plotFigure8TrajectoryDegradation(obj)
            % Figure 8: True vs. EKF-estimated trajectory and path degradation.
            Simulator.createFigure('Fig 8: True vs. Estimated Trajectory & Path Degradation', 8);
            hold on;

            if obj.useGuidance
                samples = obj.path.getSampledPath();
                wps = obj.path.waypoints;
                plot(samples.points(1, :), samples.points(2, :), 'k--', ...
                    'LineWidth', 1.4, 'DisplayName', 'Spline Path');
                plot(wps(:, 1), wps(:, 2), 'ko', 'MarkerSize', 6, ...
                    'MarkerFaceColor', [0.95, 0.80, 0.20], 'DisplayName', 'Waypoints');

                phi = linspace(0.0, 2.0 * pi, 80);
                rGoal = obj.guidance.r_goal;
                plot(wps(end, 1) + rGoal * cos(phi), wps(end, 2) + rGoal * sin(phi), ...
                    'r:', 'LineWidth', 1.3, 'DisplayName', 'Goal Zone');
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

        function plotFigure9EstimationErrors(obj)
            % Figure 9: Position estimation errors with +/-3-sigma bounds.
            Simulator.createFigure('Fig 9: Estimation Errors & 3-Sigma Covariance Bounds', 9);
            hold on;

            t = obj.history.t;
            e = obj.history.estimationError;
            ex = e(1, :).';
            ey = e(2, :).';
            drift = hypot(ex, ey);

            Pdiag = max(obj.history.covarianceDiag, 0.0);
            sigX = 3.0 * sqrt(Pdiag(1, :).');
            sigY = 3.0 * sqrt(Pdiag(2, :).');
            sigDrift = 3.0 * sqrt(Pdiag(1, :).' + Pdiag(2, :).');

            plot(t, ex, 'b-', 'LineWidth', 1.5, 'DisplayName', 'e_x = x - x_{hat}');
            plot(t, ey, '-', 'Color', [0.00, 0.68, 0.85], ...
                'LineWidth', 1.4, 'DisplayName', 'e_y = y - y_{hat}');
            plot(t, drift, 'k-', 'LineWidth', 1.9, ...
                'DisplayName', '||p - p_{hat}||');
            plot(t, +sigX, 'r--', 'LineWidth', 1.1, ...
                'DisplayName', '+/-3\sigma_x bound');
            plot(t, -sigX, 'r--', 'LineWidth', 1.1, 'HandleVisibility', 'off');
            plot(t, +sigY, ':', 'Color', [0.75, 0.00, 0.75], ...
                'LineWidth', 1.2, 'DisplayName', '+/-3\sigma_y bound');
            plot(t, -sigY, ':', 'Color', [0.75, 0.00, 0.75], ...
                'LineWidth', 1.2, 'HandleVisibility', 'off');
            plot(t, sigDrift, '-.', 'Color', [0.45, 0.45, 0.45], ...
                'LineWidth', 1.0, 'DisplayName', '3\sigma drift bound');

            grid on;
            xlabel('Time [s]');
            ylabel('Position Error / Bound [m]');
            title('Estimation Errors & 3-Sigma Covariance Bounds');
            legend('Location', 'best');
        end

        function plotFigure10HeadingAndIMU(obj)
            % Figure 10: True vs. estimated heading and raw IMU signals.
            Simulator.createFigure('Fig 10: Heading Estimation & IMU Measurements', 10);

            t = obj.history.t;
            psiTrueU = Simulator.unwrapAligned(obj.history.state(3, :).', 0.0);
            psiHatU = Simulator.unwrapAligned(obj.history.x_hat(3, :).', psiTrueU(1));

            yyaxis left;
            plot(t, rad2deg(psiTrueU), 'b-', 'LineWidth', 1.8, ...
                'DisplayName', '\psi_{true} [deg]');
            hold on;
            plot(t, rad2deg(psiHatU), 'r--', 'LineWidth', 1.6, ...
                'DisplayName', '\psi_{hat} [deg]');
            ylabel('Heading \psi [deg]');

            yyaxis right;
            plot(t, obj.history.imuOmegaZ, '-', 'Color', [0.85, 0.33, 0.10], ...
                'LineWidth', 1.1, 'DisplayName', 'Gyro \omega_z [rad/s]');
            hold on;
            plot(t, obj.history.imuAccel(1, :), '-', 'Color', [0.00, 0.68, 0.85], ...
                'LineWidth', 1.0, 'DisplayName', 'Accel a_x [m/s^2]');
            plot(t, obj.history.imuAccel(2, :), ':', 'Color', [0.49, 0.18, 0.56], ...
                'LineWidth', 1.2, 'DisplayName', 'Accel a_y [m/s^2]');
            ylabel('Raw IMU Signals [rad/s] or [m/s^2]');

            grid on;
            xlabel('Time [s]');
            title('Heading Estimation & Raw IMU Measurements');
            legend('Location', 'best');
        end

        function plotFigure11BeaconGeometryAndFixes(obj)
            % Figure 11: Beacon geometry, true/estimated paths, ML fixes & 2-sigma ellipses.
            Simulator.createFigure('Fig 11: Beacon Geometry & Multilateration Fixes', 11);
            hold on;

            if obj.useGuidance
                samples = obj.path.getSampledPath();
                wps = obj.path.waypoints;
                plot(samples.points(1, :), samples.points(2, :), 'k--', ...
                    'LineWidth', 1.4, 'DisplayName', 'Spline Path');
                plot(wps(:, 1), wps(:, 2), 'ko', 'MarkerSize', 6, ...
                    'MarkerFaceColor', [0.95, 0.80, 0.20], 'DisplayName', 'Waypoints');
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

        function plotFigure12MultilaterationErrorVsEKF(obj)
            % Figure 12: Actual ML fix error, propagated bound, and EKF position error.
            Simulator.createFigure('Fig 12: Multilateration Error vs. EKF Position Uncertainty', 12);
            hold on;

            t = obj.history.t;
            e = obj.history.estimationError;
            ekfPosErr = hypot(e(1, :).', e(2, :).');
            plot(t, ekfPosErr, 'b-', 'LineWidth', 1.7, ...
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

                plot(tFix, errMl, 'mo-', 'MarkerSize', 4, 'LineWidth', 1.0, ...
                    'DisplayName', 'Actual ML error ||p_{ml} - p_{true}||');
                plot(tFix, sigBound, 'm--', 'LineWidth', 1.4, ...
                    'DisplayName', 'Propagated 1\sigma bound sqrt(trace(R_{pos}))');
                plot(tFix, 2.0 * sigBound, 'm:', 'LineWidth', 1.4, ...
                    'DisplayName', 'Propagated 2\sigma bound');
            end

            grid on;
            xlabel('Time [s]');
            ylabel('Position Error / Bound [m]');
            title('Multilateration Error vs. Propagated Covariance Bound & EKF Position Error');
            legend('Location', 'best');
        end

        function plotFigure13ObstacleAvoidance(obj)
            % Figure 13: 2D XY obstacle avoidance with initial/final obstacles,
            % travel segments, inflated safety rings, and collision-free marker.
            Simulator.createFigure('Fig 13: 2D XY Obstacle Avoidance Trajectory', 13);
            hold on;

            if obj.useGuidance
                samples = obj.path.getSampledPath();
                wps = obj.path.waypoints;
                plot(samples.points(1, :), samples.points(2, :), 'k--', ...
                    'LineWidth', 1.4, 'DisplayName', 'Spline Path');
                plot(wps(:, 1), wps(:, 2), 'ko', 'MarkerSize', 6, ...
                    'MarkerFaceColor', [0.95, 0.80, 0.20], 'DisplayName', 'Waypoints');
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

        function plotFigure14MinimumClearance(obj)
            % Figure 14: Minimum true obstacle clearance vs. time [m].
            Simulator.createFigure('Fig 14: Minimum Obstacle Clearance vs. Time', 14);
            hold on;

            t = obj.history.t;
            clearance = obj.history.minClearance;
            plot(t, clearance, 'b-', 'LineWidth', 1.8, ...
                'DisplayName', 'min_i (||p_{true} - c_i|| - r_i - r_{robot})');
            yline(0.0, 'r--', 'Zero clearance', 'LineWidth', 1.2, ...
                'DisplayName', 'Zero clearance');
            yline(obj.obstacles.safetyMargin, 'k:', 'Safety margin', ...
                'LineWidth', 1.2, 'DisplayName', 'Safety margin');

            grid on;
            xlabel('Time [s]');
            ylabel('Minimum Clearance [m]');
            title(sprintf('Minimum Obstacle Clearance vs. Time (min=%.2f m, collisions=%d)', ...
                min(clearance), nnz(obj.history.collision)));
            legend('Location', 'best');
        end
    end

    methods (Static, Access = private)
        function fig = createFigure(figTitle, figIdx)
            % createFigure Creates a consistently styled standalone figure window.
            offset = 30 * (figIdx - 1);
            fig = figure('Name', figTitle, 'Color', 'w', ...
                'Position', [80 + offset, 120 - min(offset, 80), 860, 520]);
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
