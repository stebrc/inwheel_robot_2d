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
    % Logs pose, velocities, commands, course angle (chi), sideslip angle (beta),
    % path tangent angle (theta_p), cross-track error (e_y), heading error (e_psi),
    % arc-length progress, look-ahead targets, signed curvature (kappa), wrenches,
    % wheel thrusts, and kinetic energy. Generates dedicated standalone diagnostic
    % figures gated behind config.terminal.plot.
    %
    % References:
    %   Fossen, T. I. (2021). Handbook of Marine Craft Hydrodynamics and
    %       Motion Control (2nd ed.). Wiley.
    %   Coulter, R. C. (1992). Implementation of the Pure Pursuit Path
    %       Tracking Algorithm. CMU-RI-TR-92-01, Carnegie Mellon University.
    %   Siegwart, R., Nourbakhsh, I. R., & Scaramuzza, D. (2011).
    %       Introduction to Autonomous Mobile Robots (2nd ed.). MIT Press.

    properties (Access = private)
        config struct = struct()
        robot InWheelRobot2D
        allocator ControlAllocator
        controller ThrustThetaController
        path SplinePath2D = SplinePath2D.empty(0, 0)
        guidance GuidanceController = GuidanceController.empty(0, 0)
        useGuidance (1,1) logical = false
        history struct = struct()
    end

    methods
        function obj = Simulator(config, robot, allocator, controller, path, guidance)
            % Simulator Constructor.
            % Optional arguments path (SplinePath2D) and guidance (GuidanceController)
            % enable closed-loop spline path following when both are supplied.
            arguments
                config (1,1) struct
                robot (1,1) InWheelRobot2D
                allocator (1,1) ControlAllocator
                controller (1,1) ThrustThetaController
                path SplinePath2D = SplinePath2D.empty(0, 0)
                guidance GuidanceController = GuidanceController.empty(0, 0)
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
            obj.history = struct( ...
                't', zeros(nSteps, 1), ...
                'state', zeros(6, nSteps), ...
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

            recordedSteps = 0;
            reachedGoal = false;

            for stepIdx = 1:nSteps
                t = (stepIdx - 1) * dt;
                x = obj.robot.state;
                energy = obj.robot.computeKineticEnergy();

                % Sideslip angle beta [rad] and inertial course angle chi [rad]
                psi = x(3);
                u = x(4);
                v = x(5);
                if hypot(u, v) < 1e-3
                    beta = 0.0;
                else
                    beta = atan2(v, u);
                end
                chi = ThrustThetaController.wrapAngleToPi(psi + beta);

                % High-level command source
                if obj.useGuidance
                    [guidCmd, goalNow, gDiag] = obj.guidance.compute(x, obj.path);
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

                % Control law: (state, T_cmd, theta_cmd) -> [Fx_cmd; tau_z_cmd]
                [wrenchCmd, ctrlDiag] = obj.controller.compute(x, TCmd, thetaCmd, dt);

                % Control allocation: [Fx_cmd; tau_z_cmd] -> saturated [F_L; F_R]
                [wheelThrusts, isSat] = obj.allocator.allocate(wrenchCmd);
                wrenchActual = obj.allocator.invert(wheelThrusts);

                % Log signals
                obj.history.t(stepIdx) = t;
                obj.history.state(:, stepIdx) = x;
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

                % Integrate planar rigid-body dynamics
                obj.robot.step(wheelThrusts, dt);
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
                if size(data, 2) == 1
                    obj.history.(name) = data(1:nKeep, 1);
                else
                    obj.history.(name) = data(:, 1:nKeep);
                end
            end
        end

        function plotDiagnosticFigures(obj)
            % plotDiagnosticFigures Generates 7 dedicated standalone figures.
            obj.plotFigure1TrajectoryAndVectors();
            obj.plotFigure2AngleTracking();
            if obj.useGuidance
                obj.plotFigure3SideslipAndCurvature();
                obj.plotFigure4TrackingErrors();
            end
            obj.plotFigure5BodyVelocities();
            obj.plotFigure6WheelThrusts();
            obj.plotFigure7KineticEnergy();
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
