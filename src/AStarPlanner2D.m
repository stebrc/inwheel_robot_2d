classdef AStarPlanner2D
    % AStarPlanner2D Snapshot-based planning on an eight-connected metric grid.

    properties (SetAccess = private)
        enabled (1,1) logical = true
        mode (1,1) string {mustBeMember(mode, ["offline", "online"])} = "online"
        start_pos (2,1) double {mustBeReal, mustBeFinite} = [0; 0]
        end_pose (3,1) double {mustBeReal, mustBeFinite} = [24; 4; 0]
        grid_bounds (4,1) double {mustBeReal, mustBeFinite} = [-4; 28; -4; 12]
        resolution (1,1) double {mustBeFinite, mustBePositive} = 0.40
        replan_period (1,1) double {mustBeFinite, mustBePositive} = 0.50
        smooth_path (1,1) logical = true
        goal_pos_tol (1,1) double {mustBeFinite, mustBePositive} = 0.35
        require_goal_yaw (1,1) logical = false
        goal_yaw_tol (1,1) double {mustBeFinite, mustBePositive} = deg2rad(5)
        inflate_margin (1,1) double {mustBeFinite, mustBeNonnegative} = 0.60
        robot_radius (1,1) double {mustBeFinite, mustBeNonnegative} = 0.35
    end

    properties (Access = private)
        gridPoints (2,:) double {mustBeFinite} = zeros(2, 0)
        gridSize (1,2) double {mustBeInteger, mustBeNonnegative} = [0, 0]
    end

    methods
        function obj = AStarPlanner2D(config, robotRadius)
            arguments
                config (1,1) struct = struct()
                robotRadius (1,1) double = 0.35
            end
            flags = {'enabled', 'smooth_path', 'require_goal_yaw'};
            vectors = {'start_pos', 'end_pose', 'grid_bounds'};
            positive = {'resolution', 'replan_period', 'goal_pos_tol', 'goal_yaw_tol'};
            fields = [flags, vectors, positive, {'mode', 'inflate_margin'}];
            for k = 1:numel(fields)
                name = fields{k};
                if ~isfield(config, name)
                    continue;
                end
                raw = config.(name);
                if any(strcmp(name, flags))
                    valid = islogical(raw) && isscalar(raw);
                elseif strcmp(name, 'mode')
                    valid = ((ischar(raw) && isrow(raw)) || ...
                        (isstring(raw) && isscalar(raw) && ~ismissing(raw))) && ...
                        any(strcmp(raw, {'offline', 'online'}));
                    if valid
                        raw = string(raw);
                    end
                else
                    valid = isa(raw, 'double') && isreal(raw) && ...
                        isequal(size(raw), size(obj.(name))) && all(isfinite(raw(:)));
                    if valid && any(strcmp(name, positive))
                        valid = raw > 0;
                    elseif valid && strcmp(name, 'inflate_margin')
                        valid = raw >= 0;
                    end
                end
                if ~valid
                    error('AStarPlanner2D:InvalidConfig', 'Invalid planner setting %s.', name);
                end
                obj.(name) = raw;
            end
            if ~isreal(robotRadius) || ~isfinite(robotRadius) || robotRadius < 0
                error('AStarPlanner2D:InvalidConfig', 'Robot radius must be finite and nonnegative.');
            end
            obj.robot_radius = robotRadius;

            bounds = obj.grid_bounds;
            if bounds(1) >= bounds(2) || bounds(3) >= bounds(4)
                error('AStarPlanner2D:InvalidConfig', 'Grid bounds must increase along both axes.');
            end
            spans = bounds([2, 4]) - bounds([1, 3]);
            if any(~isfinite(spans)) || prod(floor(spans / obj.resolution) + 1) > 1e6
                error('AStarPlanner2D:InvalidConfig', 'Grid must contain at most one million cells.');
            end
            if any(obj.start_pos < bounds([1, 3]) | obj.start_pos > bounds([2, 4])) || ...
                    any(obj.end_pose(1:2) < bounds([1, 3]) | obj.end_pose(1:2) > bounds([2, 4]))
                error('AStarPlanner2D:InvalidConfig', 'Configured start and goal must lie within the grid.');
            end
            if obj.goal_yaw_tol > pi
                error('AStarPlanner2D:InvalidConfig', 'Goal yaw tolerance must be at most pi radians.');
            end
            [x, y] = ndgrid(bounds(1):obj.resolution:bounds(2), ...
                            bounds(3):obj.resolution:bounds(4));
            obj.gridSize = size(x);
            obj.gridPoints = [x(:).'; y(:).'];
        end

        function result = plan(obj, start_pos, end_pose, obstacle_snapshot)
            % plan Returns a polyline and search diagnostics for one snapshot.
            arguments
                obj (1,1) AStarPlanner2D
                start_pos (2,1) double {mustBeReal, mustBeFinite}
                end_pose (3,1) double {mustBeReal, mustBeFinite}
                obstacle_snapshot (1,1) struct = struct()
            end
            [centers, radii] = obj.parseSnapshot(obstacle_snapshot);
            result = struct('path', zeros(2, 0), 'path_length', 0.0, ...
                'grid_nodes_expanded', 0, 'success', false, 'end_yaw', end_pose(3));
            goal = end_pose(1:2);
            endpoints = [start_pos, goal];
            if any(endpoints < obj.grid_bounds([1, 3]) | ...
                    endpoints > obj.grid_bounds([2, 4]), 'all')
                return;
            end

            % A cell is blocked when its closed square touches an inflated disk.
            occupied = false(1, size(obj.gridPoints, 2));
            halfCell = obj.resolution / 2;
            for k = 1:numel(radii)
                offset = max(0, abs(obj.gridPoints - centers(:, k)) - halfCell);
                occupied = occupied | hypot(offset(1, :), offset(2, :)) <= radii(k);
            end
            if all(occupied)
                return;
            end
            blockedCells = obj.gridPoints(:, occupied);
            if obj.smooth_path && obj.segmentClear(start_pos, goal, blockedCells, centers, radii)
                points = endpoints;
            else
                free = find(~occupied);
                [~, nearestStart] = min(sum((obj.gridPoints(:, free) - start_pos).^2, 1));
                [~, nearestGoal] = min(sum((obj.gridPoints(:, free) - goal).^2, 1));
                [nodes, expanded] = obj.search(occupied, free(nearestStart), free(nearestGoal));
                result.grid_nodes_expanded = expanded;
                if isempty(nodes)
                    return;
                end
                points = obj.gridPoints(:, nodes);
                if obj.segmentClear(start_pos, points(:, 1), blockedCells, centers, radii)
                    points = [start_pos, points];
                end
                if obj.segmentClear(points(:, end), goal, blockedCells, centers, radii)
                    points(:, end + 1) = goal;
                end
            end
            points = points(:, [true, any(diff(points, 1, 2) ~= 0, 1)]);
            if obj.smooth_path && size(points, 2) > 2
                keep = 1;
                while keep(end) < size(points, 2)
                    next = size(points, 2);
                    while next > keep(end) + 1 && ...
                            ~obj.segmentClear(points(:, keep(end)), points(:, next), blockedCells, centers, radii)
                        next = next - 1;
                    end
                    keep(end + 1) = next; %#ok<AGROW>
                end
                points = points(:, keep);
            end
            result.path = points;
            result.path_length = sum(vecnorm(diff(points, 1, 2), 2, 1));
            result.success = true;
        end

        function blocked = remainingPathBlocked(obj, points, obstacle_snapshot)
            % remainingPathBlocked Tests the remaining route against current disks.
            arguments
                obj (1,1) AStarPlanner2D
                points (2,:) double {mustBeReal, mustBeFinite}
                obstacle_snapshot (1,1) struct
            end
            [centers, radii] = obj.parseSnapshot(obstacle_snapshot);
            blocked = false;
            if isempty(points) || isempty(radii)
                return;
            end
            starts = points(:, 1:max(1, size(points, 2) - 1));
            ends = points(:, min(2, size(points, 2)):end);
            delta = ends - starts;
            lengthSquared = max(sum(delta.^2, 1), realmin);
            for k = 1:numel(radii)
                offset = centers(:, k) - starts;
                fraction = max(0, min(1, sum(offset .* delta, 1) ./ lengthSquared));
                distance = vecnorm(offset - delta .* fraction, 2, 1);
                if any(distance <= radii(k))
                    blocked = true;
                    return;
                end
            end
        end
    end

    methods (Access = private)
        function [nodes, expanded] = search(obj, occupied, start, goal)
            nx = obj.gridSize(1);
            ny = obj.gridSize(2);
            count = nx * ny;
            [gx, gy] = ind2sub([nx, ny], goal);
            [ix, iy] = ndgrid(1:nx, 1:ny);
            dx = abs(ix(:).' - gx);
            dy = abs(iy(:).' - gy);
            h = max(dx, dy) + (sqrt(2) - 1) * min(dx, dy);

            offsets = [1, -1, 0, 0, 1, 1, -1, -1; 0, 0, 1, -1, 1, -1, 1, -1];
            costs = [ones(1, 4), sqrt(2) * ones(1, 4)];
            g = Inf(1, count);
            parent = zeros(1, count);
            closed = false(1, count);
            open = zeros(1, count);
            inOpen = false(1, count);
            g(start) = 0;
            open(1) = start;
            inOpen(start) = true;
            openCount = 1;
            expanded = 0;
            nodes = zeros(1, 0);
            while openCount > 0
                frontier = open(1:openCount);
                f = g(frontier) + h(frontier);
                [best, index] = min(f);
                tied = find(f == best);
                if numel(tied) > 1
                    [~, closest] = min(h(frontier(tied)));
                    index = tied(closest);
                end
                current = open(index);
                open(index) = open(openCount);
                openCount = openCount - 1;
                inOpen(current) = false;
                closed(current) = true;
                expanded = expanded + 1;
                if current == goal
                    route = zeros(1, expanded);
                    length = 1;
                    route(length) = goal;
                    while route(length) ~= start
                        route(length + 1) = parent(route(length));
                        length = length + 1;
                    end
                    nodes = route(length:-1:1);
                    return;
                end
                [x, y] = ind2sub([nx, ny], current);
                for k = 1:8
                    sx = offsets(1, k);
                    sy = offsets(2, k);
                    cx = x + sx;
                    cy = y + sy;
                    if cx < 1 || cx > nx || cy < 1 || cy > ny
                        continue;
                    end
                    neighbor = current + sx + nx * sy;
                    if occupied(neighbor) || closed(neighbor)
                        continue;
                    end
                    if k > 4 && (occupied(current + sx) || occupied(current + nx * sy))
                        continue;
                    end
                    tentative = g(current) + costs(k);
                    if tentative < g(neighbor)
                        g(neighbor) = tentative;
                        parent(neighbor) = current;
                        if ~inOpen(neighbor)
                            openCount = openCount + 1;
                            open(openCount) = neighbor;
                            inOpen(neighbor) = true;
                        end
                    end
                end
            end
        end

        function clear = segmentClear(obj, start, goal, cells, centers, radii)
            % Slab intersection with closed occupied squares, including tangency.
            half = obj.resolution / 2;
            lower = cells - half;
            upper = cells + half;
            low = zeros(1, size(cells, 2));
            high = ones(size(low));
            delta = goal - start;
            for axis = 1:2
                if delta(axis) == 0
                    low(start(axis) < lower(axis, :) | start(axis) > upper(axis, :)) = Inf;
                else
                    a = (lower(axis, :) - start(axis)) / delta(axis);
                    b = (upper(axis, :) - start(axis)) / delta(axis);
                    low = max(low, min(a, b));
                    high = min(high, max(a, b));
                end
            end
            clear = ~any(low <= high);
            if clear
                % Exact endpoint connectors can extend past the last grid cell.
                offset = centers - start;
                projection = max(0, min(1, (delta.' * offset) / max(dot(delta, delta), realmin)));
                clear = all(vecnorm(offset - delta .* projection, 2, 1) > radii);
            end
        end

        function [centers, radii] = parseSnapshot(obj, snapshot)
            if isempty(fieldnames(snapshot))
                centers = zeros(2, 0);
                radii = zeros(1, 0);
                return;
            end
            if ~isfield(snapshot, 'centers') || ~isfield(snapshot, 'radii')
                error('AStarPlanner2D:InvalidSnapshot', 'Snapshot must contain centers and radii.');
            end
            centers = snapshot.centers;
            radii = snapshot.radii;
            if ~isa(centers, 'double') || ~isreal(centers) || ~ismatrix(centers) || ...
                    size(centers, 1) ~= 2 || any(~isfinite(centers(:))) || ...
                    ~isa(radii, 'double') || ~isreal(radii) || ~isrow(radii) || ...
                    size(centers, 2) ~= numel(radii) || any(~isfinite(radii) | radii < 0)
                error('AStarPlanner2D:InvalidSnapshot', 'Snapshot requires finite centers (2xM) and nonnegative radii (1xM).');
            end
            radii = radii + obj.robot_radius + obj.inflate_margin;
        end
    end
end
