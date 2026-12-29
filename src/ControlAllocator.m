classdef ControlAllocator < handle
    % ControlAllocator Differential-drive control allocation (mixer) matrix.
    %
    % Maps desired planar body wrench [F_x; tau_z] (longitudinal force [N]
    % and yaw torque [N*m]) to left/right in-wheel motor thrusts [F_L; F_R] [N]
    % and enforces symmetric or asymmetric actuator saturation [F_min, F_max]:
    %
    %   F_L = 0.5 * (F_x - tau_z / (L/2))
    %   F_R = 0.5 * (F_x + tau_z / (L/2))
    %
    % Inverse mapping recovers actual applied wrench from wheel thrusts:
    %
    %   F_x   = F_L + F_R
    %   tau_z = (L/2) * (F_R - F_L)
    %
    % Reference:
    %   Siegwart, R., Nourbakhsh, I. R., & Scaramuzza, D. (2011).
    %       Introduction to Autonomous Mobile Robots (2nd ed.). MIT Press.

    properties (SetAccess = private)
        L (1,1) double {mustBeFinite, mustBePositive} = 0.50 % Track width [m]
        F_min (1,1) double {mustBeFinite} = -40.0            % Min wheel thrust [N]
        F_max (1,1) double {mustBeFinite} = 40.0             % Max wheel thrust [N]
        debug (1,1) logical = false                          % Debug logging flag
    end

    properties (Access = private)
        B (2,2) double {mustBeFinite} = [1.0, 1.0; -0.25, 0.25]   % Wrench = B * F_w
        Binv (2,2) double {mustBeFinite} = [0.5, -2.0; 0.5, 2.0]  % F_w = Binv * Wrench
    end

    methods
        function obj = ControlAllocator(config)
            % ControlAllocator Constructor.
            % Required fields: L [m], F_min [N], F_max [N]. Optional: debug.
            arguments
                config (1,1) struct
            end

            requiredFields = {'L', 'F_min', 'F_max'};
            for i = 1:numel(requiredFields)
                if ~isfield(config, requiredFields{i})
                    error('PIDProject:Allocator:MissingConfig', ...
                        'Config struct is missing required field: %s', requiredFields{i});
                end
            end

            L = config.L;
            if ~(isnumeric(L) && isreal(L) && isscalar(L) && isfinite(L) && L > 0)
                error('PIDProject:Allocator:InvalidTrackWidth', ...
                    'Track width L must be a finite positive real scalar [m].');
            end

            fMin = config.F_min;
            fMax = config.F_max;
            if ~(isnumeric(fMin) && isreal(fMin) && isscalar(fMin) && isfinite(fMin) && ...
                    isnumeric(fMax) && isreal(fMax) && isscalar(fMax) && isfinite(fMax) && ...
                    fMin < fMax)
                error('PIDProject:Allocator:InvalidLimits', ...
                    'Wheel thrust limits must satisfy finite F_min < F_max [N].');
            end

            obj.L = double(L);
            obj.F_min = double(fMin);
            obj.F_max = double(fMax);

            halfL = 0.5 * obj.L;
            obj.B = [1.0, 1.0; -halfL, halfL];
            obj.Binv = [0.5, -1.0 / obj.L; 0.5, 1.0 / obj.L];

            if isfield(config, 'debug')
                obj.debug = logical(config.debug);
            end

            if obj.debug
                fprintf('[ControlAllocator] Initialized: L=%.3f m, limits=[%.1f, %.1f] N\n', ...
                    obj.L, obj.F_min, obj.F_max);
            end
        end

        function [wheelThrusts, isSaturated] = allocate(obj, wrenchCmd)
            % allocate Maps desired [F_x; tau_z] to saturated [F_L; F_R] [N].
            arguments
                obj
                wrenchCmd double {mustBeReal, mustBeFinite}
            end

            if ~isequal(size(wrenchCmd), [2, 1])
                error('PIDProject:Allocator:InvalidDimension', ...
                    'Command wrench must be a 2x1 column vector [F_x; tau_z].');
            end

            rawThrusts = obj.Binv * wrenchCmd;
            wheelThrusts = min(max(rawThrusts, obj.F_min), obj.F_max);
            isSaturated = any(wheelThrusts ~= rawThrusts);

            if obj.debug
                fprintf('[ControlAllocator] cmd=[%.2f N, %.2f N*m] -> F=[%.2f; %.2f] N (sat=%d)\n', ...
                    wrenchCmd(1), wrenchCmd(2), wheelThrusts(1), wheelThrusts(2), isSaturated);
            end
        end

        function wrenchActual = invert(obj, wheelThrusts)
            % invert Recovers actual [F_x; tau_z] from wheel thrusts [F_L; F_R].
            arguments
                obj
                wheelThrusts double {mustBeReal, mustBeFinite}
            end

            if ~isequal(size(wheelThrusts), [2, 1])
                error('PIDProject:Allocator:InvalidDimension', ...
                    'Wheel thrusts must be a 2x1 column vector [F_L; F_R].');
            end

            wrenchActual = obj.B * wheelThrusts;
        end

        function matrices = getMixerMatrices(obj)
            % getMixerMatrices Returns struct with allocation matrices B and Binv.
            arguments
                obj
            end

            matrices = struct('B', obj.B, 'Binv', obj.Binv);
        end
    end
end
