classdef RangeBearingSensor2D < handle
    % RangeBearingSensor2D Noisy 2D range-bearing beacon sensor model.
    %
    % Models M >= 1 fixed beacons at [x_b,i, y_b,i] [m] observed from the true
    % robot pose x_true = [x; y; psi; u; v; r]:
    %
    %   r_i     = hypot(x_b,i - x, y_b,i - y) + n_r,i                 [m]
    %   alpha_i = wrapToPi(atan2(y_b,i - y, x_b,i - x) - psi) + n_a,i [rad]
    %
    % where n_r,i ~ N(0, range_noise_std^2) and n_a,i ~ N(0,
    % bearing_noise_std^2), and wrapping is implemented without toolboxes via
    % atan2(sin(.), cos(.)). Beacons beyond max_range are marked invisible and
    % their range/bearing entries are returned as NaN. Noise is drawn from a
    % private, explicitly seeded Mersenne Twister stream so runs are
    % reproducible and the global MATLAB RNG state is never modified.
    %
    % References:
    %   Groves, P. D. (2013). Principles of GNSS, Inertial, and Multisensor
    %       Integrated Navigation Systems (2nd ed.). Artech House.
    %   Farrell, J. A. (2008). Aided Navigation: GPS with High Rate Sensors.
    %       McGraw-Hill.

    properties (SetAccess = private)
        positions double {mustBeFinite} = [ ...
            -2.0,  -3.0; ...
            10.0,  12.0; ...
            22.0,  -4.0; ...
            28.0,  10.0]                                   % [x_b, y_b] [m] (Mx2)
        range_noise_std (1,1) double {mustBeFinite, mustBeNonnegative} = 0.15  % [m]
        bearing_noise_std (1,1) double {mustBeFinite, mustBeNonnegative} = pi / 90 % [rad]
        max_range (1,1) double {mustBePositive} = Inf          % Visibility limit [m]
        seed (1,1) double {mustBeFinite, mustBeInteger, mustBeNonnegative} = 101
        debug (1,1) logical = false
    end

    properties (Access = private)
        stream = RandStream('mt19937ar', 'Seed', 101);
    end

    methods
        function obj = RangeBearingSensor2D(config)
            % RangeBearingSensor2D Constructor.
            % Required fields: positions (Mx2) [m], range_noise_std [m],
            %                  bearing_noise_std [rad], max_range [m], seed.
            % Optional fields: debug (logical).
            arguments
                config (1,1) struct
            end

            requiredFields = {'positions', 'range_noise_std', ...
                'bearing_noise_std', 'max_range', 'seed'};
            for i = 1:numel(requiredFields)
                if ~isfield(config, requiredFields{i})
                    error('RobotProject:Beacons:MissingConfig', ...
                        'Config struct is missing required field: %s', requiredFields{i});
                end
            end

            pos = config.positions;
            if ~(isnumeric(pos) && isreal(pos) && ndims(pos) == 2 && ...
                    size(pos, 2) == 2 && size(pos, 1) >= 1 && all(isfinite(pos(:))))
                error('RobotProject:Beacons:InvalidPositions', ...
                    'positions must be a finite real Mx2 matrix with M >= 1 beacon rows [m].');
            end

            obj.range_noise_std = RangeBearingSensor2D.validateNonnegativeScalar( ...
                config.range_noise_std, 'range_noise_std');
            obj.bearing_noise_std = RangeBearingSensor2D.validateNonnegativeScalar( ...
                config.bearing_noise_std, 'bearing_noise_std');

            maxRange = config.max_range;
            if ~(isnumeric(maxRange) && isreal(maxRange) && isscalar(maxRange) && ...
                    ~isnan(maxRange) && maxRange > 0)
                error('RobotProject:Beacons:InvalidParameter', ...
                    'max_range must be a positive real scalar [m] (Inf allowed).');
            end

            seed = config.seed;
            if ~(isnumeric(seed) && isreal(seed) && isscalar(seed) && ...
                    isfinite(seed) && seed >= 0 && seed == fix(seed))
                error('RobotProject:Beacons:InvalidParameter', ...
                    'seed must be a finite non-negative integer.');
            end

            obj.positions = double(pos);
            obj.max_range = double(maxRange);
            obj.seed = double(seed);

            if isfield(config, 'debug')
                obj.debug = logical(config.debug);
            end

            obj.stream = RandStream('mt19937ar', 'Seed', obj.seed);

            if obj.debug
                fprintf(['[RangeBearingSensor2D] Initialized: M=%d beacons, ', ...
                    'sigma_r=%.4f m, sigma_alpha=%.4f rad, max_range=%.2f m, seed=%d\n'], ...
                    size(obj.positions, 1), obj.range_noise_std, ...
                    obj.bearing_noise_std, obj.max_range, obj.seed);
            end
        end

        function meas = measure(obj, xTrue)
            % measure Produces noisy range-bearing measurements to all beacons.
            % Input:
            %   xTrue (6x1) true robot state [x; y; psi; u; v; r]
            % Output struct fields:
            %   ranges        (Mx1) noisy range [m] (NaN if not visible)
            %   bearings      (Mx1) wrapped body-frame bearing [rad] (NaN if not visible)
            %   visibleMask   (Mx1) logical visibility mask (range <= max_range)
            %   beaconPositions (Mx2) fixed beacon [x_b, y_b] [m]
            %   trueRanges    (Mx1) noise-free range [m]
            %   trueBearings  (Mx1) wrapped noise-free body bearing [rad]
            arguments
                obj
                xTrue double {mustBeReal, mustBeFinite}
            end

            if ~isequal(size(xTrue), [6, 1])
                error('RobotProject:Beacons:InvalidDimension', ...
                    'State vector xTrue must be a 6x1 column vector [x; y; psi; u; v; r].');
            end

            bp = obj.positions;
            M = size(bp, 1);
            dx = bp(:, 1) - xTrue(1);
            dy = bp(:, 2) - xTrue(2);
            trueRanges = hypot(dx, dy);
            rawBearings = atan2(dy, dx) - xTrue(3);
            trueBearings = atan2(sin(rawBearings), cos(rawBearings));

            rangeNoise = obj.range_noise_std * randn(obj.stream, M, 1);
            bearingNoise = obj.bearing_noise_std * randn(obj.stream, M, 1);

            ranges = trueRanges + rangeNoise;
            rawMeas = trueBearings + bearingNoise;
            bearings = atan2(sin(rawMeas), cos(rawMeas));
            visibleMask = (ranges <= obj.max_range) & isfinite(ranges);

            ranges(~visibleMask) = NaN;
            bearings(~visibleMask) = NaN;

            meas = struct( ...
                'ranges', ranges, ...
                'bearings', bearings, ...
                'visibleMask', visibleMask, ...
                'beaconPositions', bp, ...
                'trueRanges', trueRanges, ...
                'trueBearings', trueBearings);

            if obj.debug
                fprintf('[RangeBearingSensor2D] visible=%d/%d, first range=%.3f m, first bearing=%.2f deg\n', ...
                    nnz(visibleMask), M, ranges(1), rad2deg(bearings(1)));
            end
        end

        function reset(obj)
            % reset Re-seeds the private RNG stream for reproducible runs.
            arguments
                obj
            end
            obj.stream = RandStream('mt19937ar', 'Seed', obj.seed);
        end

        function cov = getNoiseCovariance(obj)
            % getNoiseCovariance Returns scalar per-beacon noise variances.
            arguments
                obj
            end
            cov = struct( ...
                'range', obj.range_noise_std^2, ...
                'bearing', obj.bearing_noise_std^2);
        end
    end

    methods (Static, Access = private)
        function val = validateNonnegativeScalar(raw, name)
            if ~(isnumeric(raw) && isreal(raw) && isscalar(raw) && ...
                    isfinite(raw) && raw >= 0)
                error('RobotProject:Beacons:InvalidParameter', ...
                    'Parameter %s must be a finite non-negative real scalar.', name);
            end
            val = double(raw);
        end
    end
end
