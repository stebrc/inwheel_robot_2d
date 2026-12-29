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
    % Logs pose, velocities, commands, cross-track error, arc-length progress,
    % look-ahead targets, curvature, wrenches, wheel thrusts, and kinetic energy.
    % Generates diagnostic plots gated behind config.terminal.plot.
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

                % High-level command source
                if obj.useGuidance
                    [guidCmd, goalNow, gDiag] = obj.guidance.compute(x, obj.path);
                    TCmd = guidCmd(1);
                    thetaCmd = guidCmd(2);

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
                    fprintf('[Simulator] Complete: goal=%d at t=%.2f s, pose=[%.2f m, %.2f m, %.2f deg], max|e_y|=%.3f m, rms(e_y)=%.3f m, sat=%d/%d\n', ...
                        reachedGoal, obj.history.t(end), xf(1), xf(2), ...
                        rad2deg(ThrustThetaController.wrapAngleToPi(xf(3))), ...
                        max(abs(ey)), sqrt(mean(ey.^2)), ...
                        nnz(obj.history.isSaturated), recordedSteps);
                else
                    fprintf('[Simulator] Complete: pose=[%.2f m, %.2f m, %.2f deg], sat steps=%d/%d, final KE=%.2f J\n', ...
                        xf(1), xf(2), rad2deg(ThrustThetaController.wrapAngleToPi(xf(3))), ...
                        nnz(obj.history.isSaturated), recordedSteps, obj.history.kineticEnergyTotal(end));
                end
            end

            if isfield(obj.config, 'terminal') && isstruct(obj.config.terminal) && ...
                    isfield(obj.config.terminal, 'plot') && obj.config.terminal.plot
                if obj.useGuidance
                    obj.plotGuidanceResults();
                else
                    obj.plotResults();
                end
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

        function plotGuidanceResults(obj)
            % plotGuidanceResults Generates path-following diagnostic plots.
            t = obj.history.t;
            s = obj.history.state;
            x = s(1, :);
            y = s(2, :);
            psiWrapped = ThrustThetaController.wrapAngleToPi(s(3, :));
            thetaCmdWrapped = ThrustThetaController.wrapAngleToPi(obj.history.theta_cmd');
            ey = obj.history.crossTrackError;
            u = s(4, :);
            v = s(5, :);
            r = s(6, :);
            F = obj.history.wheelThrusts;
            samples = obj.path.getSampledPath();
            wps = obj.path.waypoints;

            figure('Name', '2D Differential-Drive Spline Path Following', ...
                'Color', 'w', 'Position', [80, 80, 1380, 780]);
            tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

            % 1. 2D XY Path, Waypoints, Trajectory & Heading Arrows
            nexttile;
            plot(samples.points(1, :), samples.points(2, :), 'k--', ...
                'LineWidth', 1.4, 'DisplayName', 'Spline Path');
            hold on;
            plot(wps(:, 1), wps(:, 2), 'ko', 'MarkerSize', 6, ...
                'MarkerFaceColor', [0.95, 0.80, 0.20], 'DisplayName', 'Waypoints');
            plot(x, y, 'b-', 'LineWidth', 1.8, 'DisplayName', 'Robot Trajectory');
            arrowStep = max(1, floor(numel(t) / 18));
            idx = 1:arrowStep:numel(t);
            quiver(x(idx), y(idx), cos(s(3, idx)), sin(s(3, idx)), 0.35, ...
                'Color', [0.85, 0.33, 0.10], 'LineWidth', 1.1, 'DisplayName', 'Heading');
            % Goal tolerance circle
            phi = linspace(0.0, 2.0 * pi, 60);
            rGoal = obj.guidance.r_goal;
            plot(wps(end, 1) + rGoal * cos(phi), wps(end, 2) + rGoal * sin(phi), ...
                'r:', 'LineWidth', 1.2, 'DisplayName', 'Goal Zone');
            plot(x(1), y(1), 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g', 'DisplayName', 'Start');
            plot(x(end), y(end), 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r', 'DisplayName', 'End');
            grid on;
            axis equal;
            xlabel('X [m]');
            ylabel('Y [m]');
            title('2D XY Path Following & Heading');
            legend('Location', 'best');

            % 2. Cross-Track Error e_y(t)
            nexttile;
            plot(t, ey, 'b-', 'LineWidth', 1.6, 'DisplayName', 'e_y(t)');
            hold on;
            yline(0.0, 'k--', 'LineWidth', 1.0, 'HandleVisibility', 'off');
            grid on;
            xlabel('Time [s]');
            ylabel('Cross-Track Error [m]');
            title(sprintf('Cross-Track Error (max=%.2f m, rms=%.2f m)', ...
                max(abs(ey)), sqrt(mean(ey.^2))));
            legend('Location', 'best');

            % 3. Heading Tracking: theta_cmd vs psi
            nexttile;
            plot(t, rad2deg(psiWrapped), 'b-', 'LineWidth', 1.6, 'DisplayName', '\psi(t)');
            hold on;
            plot(t, rad2deg(thetaCmdWrapped), 'r--', 'LineWidth', 1.4, 'DisplayName', '\theta_{cmd}(t)');
            grid on;
            ylim([-195, 195]);
            xlabel('Time [s]');
            ylabel('Angle [deg]');
            title('Heading Tracking (Wrapped)');
            legend('Location', 'best');

            % 4. Wheel Thrusts F_L, F_R vs Saturation Limits
            nexttile;
            plot(t, F(1, :), 'LineWidth', 1.6, 'DisplayName', 'F_L');
            hold on;
            plot(t, F(2, :), 'LineWidth', 1.6, 'DisplayName', 'F_R');
            yline(obj.allocator.F_max, '--k', 'F_{max}', 'LineWidth', 1.1, 'HandleVisibility', 'off');
            yline(obj.allocator.F_min, '--k', 'F_{min}', 'LineWidth', 1.1, 'HandleVisibility', 'off');
            grid on;
            xlabel('Time [s]');
            ylabel('Wheel Thrust [N]');
            title('In-Wheel Motor Thrusts vs. Limits');
            legend('Location', 'best');

            % 5. Arc-Length Progress & Guidance Thrust Command
            nexttile;
            yyaxis left;
            plot(t, obj.history.arcLength, 'b-', 'LineWidth', 1.6, 'DisplayName', 's(t)');
            yline(obj.path.totalLength, 'b:', 's_{total}', 'HandleVisibility', 'off');
            ylabel('Arc Length [m]');
            yyaxis right;
            plot(t, obj.history.T_cmd, 'r-', 'LineWidth', 1.4, 'DisplayName', 'T_{cmd}(t)');
            ylabel('Thrust Command [N]');
            grid on;
            xlabel('Time [s]');
            title('Path Progress & Thrust Command');
            legend('Location', 'best');

            % 6. Body Velocities (u, v, r)
            nexttile;
            yyaxis left;
            plot(t, u, 'b-', 'LineWidth', 1.6, 'DisplayName', 'u (surge)');
            hold on;
            plot(t, v, 'c--', 'LineWidth', 1.4, 'DisplayName', 'v (sway)');
            ylabel('Linear Velocity [m/s]');
            yyaxis right;
            plot(t, r, 'm-', 'LineWidth', 1.4, 'DisplayName', 'r (yaw rate)');
            ylabel('Angular Rate [rad/s]');
            grid on;
            xlabel('Time [s]');
            title('Body-Frame Velocities');
            legend('Location', 'best');
        end

        function plotResults(obj)
            % plotResults Generates legacy command-schedule diagnostic plots.
            t = obj.history.t;
            s = obj.history.state;
            x = s(1, :);
            y = s(2, :);
            psiWrapped = ThrustThetaController.wrapAngleToPi(s(3, :));
            thetaRefWrapped = ThrustThetaController.wrapAngleToPi(obj.history.theta_ref');
            u = s(4, :);
            v = s(5, :);
            r = s(6, :);
            F = obj.history.wheelThrusts;

            figure('Name', '2D Differential-Drive Robot Simulation', ...
                'Color', 'w', 'Position', [100, 100, 1320, 760]);
            tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

            % 1. 2D XY Trajectory with heading arrows
            nexttile;
            plot(x, y, 'b-', 'LineWidth', 1.8, 'DisplayName', 'Path');
            hold on;
            arrowStep = max(1, floor(numel(t) / 18));
            idx = 1:arrowStep:numel(t);
            quiver(x(idx), y(idx), cos(s(3, idx)), sin(s(3, idx)), 0.35, ...
                'Color', [0.85, 0.33, 0.10], 'LineWidth', 1.2, 'DisplayName', 'Heading');
            plot(x(1), y(1), 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g', 'DisplayName', 'Start');
            plot(x(end), y(end), 'rs', 'MarkerSize', 8, 'MarkerFaceColor', 'r', 'DisplayName', 'End');
            grid on;
            axis equal;
            xlabel('X [m]');
            ylabel('Y [m]');
            title('2D XY Trajectory & Heading');
            legend('Location', 'best');

            % 2. Heading psi(t) vs Reference theta_ref(t)
            nexttile;
            plot(t, rad2deg(psiWrapped), 'b-', 'LineWidth', 1.6, 'DisplayName', '\psi(t)');
            hold on;
            stairs(t, rad2deg(thetaRefWrapped), 'r--', 'LineWidth', 1.4, 'DisplayName', '\theta_{ref}');
            grid on;
            ylim([-195, 195]);
            xlabel('Time [s]');
            ylabel('Angle [deg]');
            title('Heading vs. Reference (Wrapped)');
            legend('Location', 'best');

            % 3. Individual Wheel Thrusts F_L, F_R vs Saturation Limits
            nexttile;
            plot(t, F(1, :), 'LineWidth', 1.6, 'DisplayName', 'F_L');
            hold on;
            plot(t, F(2, :), 'LineWidth', 1.6, 'DisplayName', 'F_R');
            yline(obj.allocator.F_max, '--k', 'F_{max}', 'LineWidth', 1.1, 'HandleVisibility', 'off');
            yline(obj.allocator.F_min, '--k', 'F_{min}', 'LineWidth', 1.1, 'HandleVisibility', 'off');
            grid on;
            xlabel('Time [s]');
            ylabel('Wheel Thrust [N]');
            title('In-Wheel Motor Thrusts');
            legend('Location', 'best');

            % 4. Body Velocities (u, v, r)
            nexttile;
            yyaxis left;
            plot(t, u, 'b-', 'LineWidth', 1.6, 'DisplayName', 'u (surge)');
            hold on;
            plot(t, v, 'c--', 'LineWidth', 1.4, 'DisplayName', 'v (sway)');
            ylabel('Linear Velocity [m/s]');
            yyaxis right;
            plot(t, r, 'm-', 'LineWidth', 1.4, 'DisplayName', 'r (yaw rate)');
            ylabel('Angular Rate [rad/s]');
            grid on;
            xlabel('Time [s]');
            title('Body-Frame Velocities');
            legend('Location', 'best');

            % 5. Commanded vs Actual Wrench (F_x and tau_z)
            nexttile;
            yyaxis left;
            plot(t, obj.history.wrenchCmd(1, :), 'b--', 'LineWidth', 1.2, 'DisplayName', 'F_{x,cmd}');
            hold on;
            plot(t, obj.history.wrenchActual(1, :), 'b-', 'LineWidth', 1.6, 'DisplayName', 'F_{x,act}');
            ylabel('Force [N]');
            yyaxis right;
            plot(t, obj.history.wrenchCmd(2, :), 'r--', 'LineWidth', 1.2, 'DisplayName', '\tau_{z,cmd}');
            plot(t, obj.history.wrenchActual(2, :), 'r-', 'LineWidth', 1.6, 'DisplayName', '\tau_{z,act}');
            ylabel('Torque [N\cdotm]');
            grid on;
            xlabel('Time [s]');
            title('Desired vs. Actual Wrench');
            legend('Location', 'best');

            % 6. Kinetic Energy History
            nexttile;
            plot(t, obj.history.kineticEnergyTotal, 'k-', 'LineWidth', 1.8, 'DisplayName', 'Total K');
            hold on;
            plot(t, obj.history.kineticEnergyTrans, '--', 'LineWidth', 1.3, 'DisplayName', 'Translational');
            plot(t, obj.history.kineticEnergyRot, ':', 'LineWidth', 1.5, 'DisplayName', 'Rotational');
            grid on;
            xlabel('Time [s]');
            ylabel('Kinetic Energy [J]');
            title('Robot Kinetic Energy');
            legend('Location', 'best');
        end
    end
end
