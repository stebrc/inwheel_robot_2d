function config = init_robot_params()
    % INIT_ROBOT_PARAMS Structured configuration for the 2D differential-drive
    % in-wheel-motor robot simulation.
    %
    % Coordinate convention (right-handed, Fossen 2011):
    %   Inertial frame: X forward, Y left, Z up, yaw psi positive CCW [rad]
    %   Body frame:     u surge (forward), v sway (left), r yaw rate (CCW)
    %   State vector:   [x; y; psi; u; v; r]
    %
    % References:
    %   Siegwart, R., Nourbakhsh, I. R., & Scaramuzza, D. (2011).
    %       Introduction to Autonomous Mobile Robots (2nd ed.). MIT Press.
    %   Fossen, T. I. (2011). Handbook of Marine Craft Hydrodynamics and
    %       Motion Control. Wiley.
    %   Fossen, T. I. (2021). Handbook of Marine Craft Hydrodynamics and
    %       Motion Control (2nd ed.). Wiley.
    %   Coulter, R. C. (1992). Implementation of the Pure Pursuit Path
    %       Tracking Algorithm. CMU-RI-TR-92-01, Carnegie Mellon University.
    %   Astrom, K. J., & Murray, R. M. (2008). Feedback Systems: An
    %       Introduction for Scientists and Engineers. Princeton University Press.
    %   Groves, P. D. (2013). Principles of GNSS, Inertial, and Multisensor
    %       Integrated Navigation Systems (2nd ed.). Artech House.
    %   Maybeck, P. S. (1979). Stochastic Models, Estimation, and Control,
    %       Vol. 1. Academic Press.

    % Robot Physical Parameters & Actuation Limits
    config.robot.m = 15.0;             % Robot mass [kg]
    config.robot.I_z = 0.75;           % Yaw moment of inertia [kg*m^2]
    config.robot.L = 0.50;             % Track width between wheels [m]
    config.robot.c_u = 4.0;            % Longitudinal (surge) damping [N*s/m]
    config.robot.c_v = 375.0;          % Lateral (sway) viscous friction [N*s/m] (15x grip -> realistic ~2.4 deg max slip)
    config.robot.c_r = 1.5;            % Rotational (yaw) damping [N*m*s/rad]
    config.robot.F_min = -40.0;        % Minimum wheel thrust per motor [N]
    config.robot.F_max = 40.0;         % Maximum wheel thrust per motor [N]
    config.robot.x0 = [0.0; 0.0; 0.0; 0.0; 0.0; 0.0]; % [x; y; psi; u; v; r]
    config.robot.debug = false;        % Per-step robot logging flag

    % Controller Parameters (Heading & Longitudinal Speed PID + Anti-Windup)
    % Note: Heading error is wrapped to [-pi, pi] using atan2(sin(e), cos(e))
    %       (equivalent to wrapToPi, without requiring Mapping Toolbox).
    config.control.Kp_psi = 18.0;            % Heading P gain [N*m/rad]
    config.control.Ki_psi = 0.5;             % Heading I gain [N*m/(rad*s)]
    config.control.Kd_psi = 6.0;             % Heading D gain [N*m*s/rad]
    config.control.Kp_u = 15.0;              % Speed P gain [N*s/m] (speed mode)
    config.control.Ki_u = 2.0;               % Speed I gain [N/m] (speed mode)
    config.control.Kd_u = 0.5;               % Speed D gain [N*s^2/m] (speed mode)
    config.control.Fx_limit = 80.0;          % Max longitudinal force command [N]
    config.control.tau_limit = 18.0;         % Max yaw torque command [N*m]
    config.control.integral_limit_psi = 2.0; % Heading integral clamp [rad*s]
    config.control.integral_limit_u = 10.0;  % Speed integral clamp [m]
    config.control.enableAntiWindup = true;  % Enable anti-windup clamping
    config.control.debug = false;            % Per-step controller logging flag

    % Snapshot-based A* planner and terminal pose.
    config.planner.enabled = true;
    config.planner.mode = 'online';
    config.planner.start_pos = [0.0; 0.0];
    config.planner.end_pose = [24.0; 4.0; 0.0];
    config.planner.grid_bounds = [-4.0; 28.0; -4.0; 12.0];
    config.planner.resolution = 0.40;
    config.planner.replan_period = 0.50;
    config.planner.smooth_path = true;
    config.planner.goal_pos_tol = 0.35;     % Strict goal distance threshold [m]
    config.planner.require_goal_yaw = false; % Optionally wait for goal heading
    config.planner.goal_yaw_tol = deg2rad(5);
    config.planner.inflate_margin = 0.60;

    % Path Generation Parameters (Smooth C^2 Arc-Length Cubic Spline)
    % Nx2 waypoint matrix [x_w, y_w] [m] defining an S-curve maneuver.
    config.path.waypoints = [
         0.0,  0.0;
         4.0,  0.0;
         8.0,  2.5;
        12.0,  6.5;
        16.0,  5.0;
        20.0,  2.0;
        24.0,  4.0
    ];                                 % Waypoints [x_w, y_w] [m]
    config.path.ds = 0.05;             % Spline sampling resolution [m]
    config.path.T_nom = 16.0;          % Nominal cruise thrust [N]

    % Guidance Parameters (Look-Ahead / Line-of-Sight Path Following)
    config.guidance.L_d = 1.5;                   % Look-ahead distance [m]
    config.guidance.T_nom = config.path.T_nom;   % Nominal cruise thrust [N]
    config.guidance.v_cruise = config.guidance.T_nom / config.robot.c_u; % Nominal forward speed for VO [m/s]
    config.guidance.r_goal = 0.50;               % Goal tolerance & slowdown radius [m]
    config.guidance.k_kappa = 2.0;               % Curvature thrust slowdown gain [m]
    config.guidance.k_ey = 0.25;                 % Cross-track thrust scaling gain [1/m]
    config.guidance.useCrossTrackScaling = false;% Optional cross-track thrust taper
    config.guidance.debug = false;               % Per-step guidance logging flag

    % Simulation Settings & Command Sequence (T_ref [N], theta_ref [rad])
    % Command sequence is used in legacy schedule mode when no path/guidance
    % objects are passed to Simulator (exercises straight accel, +90 deg CCW
    % turn, wrap-around across +-pi to -135 deg, and coast deceleration).
    % Time step satisfies dt <= 0.2 * tau_v (tau_v = m/c_v = 0.04 s) for accurate
    % lateral slip transient resolution alongside RK4 integration.
    config.sim.dt = 0.005;                                       % Time step [s]
    config.sim.t_end = 20.0;                                     % Duration [s]
    config.sim.times = [0.0, 5.0, 10.0, 15.0];                   % Switch times [s]
    config.sim.T_ref = [20.0, 20.0, 15.0, 0.0];                  % Thrust cmd [N]
    config.sim.theta_ref = [0.0, pi/2, -3*pi/4, -3*pi/4];        % Heading cmd [rad]

    % IMU Sensor Noise Model (body-frame strapdown measurements)
    config.imu.accel_noise_std = 0.15;                    % Accelerometer white noise std [m/s^2]
    config.imu.gyro_noise_std = 0.01;                     % Gyro white noise std [rad/s]
    config.imu.accel_bias = [0.02; -0.015];               % Constant accelerometer bias [m/s^2]
    config.imu.gyro_bias = 0.002;                         % Constant gyro bias [rad/s]
    config.imu.seed = 42;                                 % Deterministic RNG seed (integer)
    config.imu.debug = false;                             % Per-sample IMU logging flag

    % Dead-Reckoning / Beacon-Aided Extended Kalman Filter
    % IMU prediction runs every dt; when config.beacons.enabled is true, a
    % global 2D position update is applied from multilateration fixes.
    config.ekf.x0_hat = config.robot.x0;                  % Initial EKF state estimate (6x1)
    config.ekf.P0 = diag([1e-4, 1e-4, 1e-5, 1e-4, 1e-4, 1e-5]); % Initial covariance (6x6 SPD)
    % State process noise (6x6 PSD); a 3x3 IMU input covariance is also accepted
    config.ekf.Q = diag([1e-9, 1e-9, 1e-8, 1e-6, 1e-6, 1e-4]);
    config.ekf.R_gyro = config.imu.gyro_noise_std^2;      % Gyro yaw-rate variance [rad^2/s^2]
    config.ekf.enabled = true;                            % true: feedback x_hat; false: feedback x_true
    config.ekf.debug = false;                             % Per-step EKF logging flag

    % Fixed Range-Bearing Beacon Array & Multilateration Global Position Aid
    % true: beacon-aided EKF (bounded global error); false: IMU-only dead reckoning
    config.beacons.enabled = true;
    config.beacons.positions = [
        -2.0,  -3.0;
        10.0,  12.0;
        22.0,  -4.0;
        28.0,  10.0
    ];                                                % Fixed beacon [x_b, y_b] [m] (Mx2, M >= 2)
    config.beacons.range_noise_std = 0.15;            % Range white-noise std [m]
    config.beacons.bearing_noise_std = deg2rad(2.0);  % Bearing white-noise std [rad] (2 deg)
    config.beacons.update_period = 0.2;               % Global position update period [s] (5 Hz)
    config.beacons.max_range = Inf;                   % Visibility range limit [m] (Inf = all visible)
    config.beacons.seed = 101;                        % Deterministic RNG seed (integer)
    config.beacons.debug = false;                     % Per-measurement beacon logging flag

    % Static and Factory-Like Repetitive Moving Circular Obstacles
    % Each list entry defines a circular obstacle with fields:
    %   center           [x_c; y_c] initial center [m] (2x1)
    %   radius           > 0 circle radius [m]
    %   speed            >= 0 constant speed magnitude [m/s] (0 = static)
    %   direction        fixed line-of-motion vector (normalized internally, 2x1)
    %   travel_half_span distance from initial center before reversing [m] (> 0)
    %   initial_sign     +1 or -1 initial direction sign along direction
    % Motion law lives strictly inside ObstacleField2D; GuidanceController sees
    % only the instantaneous snapshot of centers and radii (law-agnostic).
    config.obstacles.enabled = true;           % Enable obstacle avoidance
    config.obstacles.method = 'apf';           % Reactive safety between plans
    config.obstacles.vo_time_horizon = 5.0;    % Closest-approach prediction horizon [s]
    config.obstacles.vo_num_angles = 37;        % Heading samples across [-pi, pi]
    config.obstacles.vo_speed_scales = [0.0, 0.35, 0.65, 1.0]; % Fractions of cruise speed
    config.obstacles.vo_w_heading = 1.0;       % Squared nominal velocity deviation weight
    config.obstacles.vo_w_speed = 0.15;        % Squared speed reduction weight
    config.obstacles.vo_planner_buffer = 0.30; % Extra radius for VO prediction only [m]
    % Optional vo_dt_fd [s] supplies a fallback when compute omits dt.
    config.obstacles.robot_radius = 0.35;      % Robot radius [m]
    config.obstacles.safety_margin = 0.60;     % Additional safety margin [m] (absorbs EKF error + yaw lag)
    config.obstacles.influence_dist = 3.5;     % Repulsion/steering range beyond R_eff [m]
    config.obstacles.k_rep = 2.5;              % Repulsive/detour gain [-] (dominates LOS near R_eff)
    config.obstacles.emergency_clearance = 0.50; % Strong thrust taper below this clearance [m]
    config.obstacles.pivot_clearance = 0.30;     % Pivot-before-drive clearance band [m]
    config.obstacles.closing_speed_gain = 1.0;   % Repulsive boost per closing speed [s/m]
    config.obstacles.max_closing_boost = 3.0;    % Maximum closing-speed boost cap [-]
    config.obstacles.radial_behind_factor = 0.20;% Radial repulsion retained behind LOS [-]
    config.obstacles.debug = false;            % Per-step obstacle logging flag
    config.obstacles.list = struct( ...
        'center', {[8.0; 2.5], [13.0; 6.5], [22.0; 3.0]}, ...
        'radius', {0.50, 0.45, 0.45}, ...
        'speed', {0.0, 1.4, 1.2}, ...
        'direction', {[1.0; 0.0], [0.0; 1.0], [0.0; 1.0]}, ...
        'travel_half_span', {1.0, 2.0, 2.0}, ...
        'initial_sign', {1.0, 1.0, -1.0});
    % Default list: 1 static obstacle directly on the spline (waypoint [8; 2.5])
    % plus 2 faster factory-agent obstacles (AGV/forklift-like agents) cycling
    % back-and-forth across the S-curve at 1.4 m/s and 1.2 m/s.

    % Real-Time Guidance Thought-Process Animation
    config.animation.enabled = true;                       % Enable live guidance animation
    config.animation.frame_stride = 10;                    % Render every N-th simulation step
    config.animation.pause_dt = 0.02;                      % Per-frame pause [s]
    config.animation.save_gif = false;                     % Export animation to animated GIF
    config.animation.gif_filename = 'obstacle_avoidance_guidance.gif'; % GIF output path
    config.animation.trail_length = 150;                   % Past steps kept in fading trails

    % Global Debug and Visualization Flags
    config.debug = true;               % High-level simulation progress logging
    config.terminal.plot = true;       % Enable post-run diagnostics and live guidance animation
end
