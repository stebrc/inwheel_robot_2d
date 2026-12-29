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

    % Global Debug and Visualization Flags
    config.debug = true;               % High-level simulation progress logging
    config.terminal.plot = true;       % Enable post-simulation diagnostic plots
end
