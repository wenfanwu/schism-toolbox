function varNew = convert_schism_var(Mobj, varRaw, conv_str)
% Convert variables between different mesh centers
%
%% Syntax
% varNew = convert_schism_var(Mobj, varRaw, conv_str)
%
%% Description
% varNew = convert_schism_var(Mobj, varRaw, conv_str)
%
%% Examples
% varRaw = Mobj.depth;
% varNew = convert_schism_var(Mobj, varRaw, 'node2elem');
%
%% Input Arguments
% Mobj - mesh object; datastruct
%       this datastruct contains mesh info.
% varRaw - raw variable data; double
%       raw variable data @node/element/edge.
% conv_str - conversion string; char
%       conv_str determines the interpolation direction, six different
%       methods are provided now:
%       1) 'node2elem': interpolate from nodes to elements
%       2) 'elem2node': interpolate from elements to nodes
%       3) 'node2edge': interpolate from nodes to edges/sides
%       4) 'edge2node': interpolate from edges to nodes
%       5) 'elem2edge': interpolate from elements to edges
%       6) 'edge2elem': interpolate from edges to elements
%
%% Output Arguments
% varNew - new variable data; double
%       new variable data on required mesh centers.
%
%% Notes
% The function was generated with the help of ChatGPT
%
%% Author Info
% Created by Wenfan Wu, Virginia Institute of Marine Science in 2024.
% Last Updated on 11 Nov 2024.
% Email: wwu@vims.edu
%
% See also:

%% Parse inputs
switch lower(conv_str)
    case 'node2elem'  % Arithmetic mean at the vertices
        varNew = nan(Mobj.nElems, 1);
        varNew(Mobj.i34==3) = mean(varRaw(Mobj.tri(Mobj.i34==3, 1:3)), 2, 'omitnan');
        varNew(Mobj.i34==4) = mean(varRaw(Mobj.tri(Mobj.i34==4, 1:4)), 2, 'omitnan');

    case 'elem2node'   % Surface integral conservative
        tri = Mobj.tri;
        % Element area
        Ae = calc_schism_area(Mobj); Ae = Ae(:);

        % Number of vertices per element
        i34 = sum(~isnan(tri), 2);

        % Element-to-node area contribution
        W = repmat(Ae./i34, 1, size(tri,2));

        % Element variables
        V = repmat(varRaw(:), 1, size(tri,2));

        % Valid connectivity
        valid = ~isnan(tri);

        % Nodal control area
        An = accumarray(tri(valid), W(valid), [Mobj.nNodes, 1], @sum, 0);

        % Nodal mass
        Mn = accumarray(tri(valid), W(valid).*V(valid), [Mobj.nNodes, 1], @sum, 0);

        % Nodal concentration
        varNew = Mn./An; varNew(An == 0) = NaN;

    case {'node2side', 'node2edge'}  % Arithmetic mean at two endpoints
        varNew = mean(varRaw(Mobj.edg), 2, 'omitnan');

    case {'side2node', 'edge2node'} % Length-weighted average for the surrounding sides.
        varTmp = repmat(varRaw(:), [1 2]);
        [~, edge_len_list, ~] = calc_schism_edge(Mobj);
        L = repmat(edge_len_list(:), [1 2]);
        varNew = accumarray(Mobj.edg(:), varTmp(:).*L(:), [], @sum);

        total_weight = accumarray(Mobj.edg(:), L(:), [], @sum);
        varNew = varNew./total_weight;

    case {'elem2side', 'elem2edge'}   
        Ae = calc_schism_area(Mobj);
        [~, ~, tri_edg] = calc_schism_edge(Mobj); i34 = Mobj.i34(:);

        W = repmat(Ae(:)./i34, 1, 4); V = repmat(varRaw(:), 1, 4);
        valid = ~isnan(tri_edg); nEdges = size(Mobj.edg, 1);

        As = accumarray( tri_edg(valid), W(valid), [nEdges, 1], @sum, 0);
        Ms = accumarray(tri_edg(valid), W(valid).*V(valid), [nEdges, 1], @sum, 0);
        varNew = Ms./As; varNew(As == 0) = NaN;

    case {'side2elem', 'edge2elem'}  % Arithmetic mean
        [~, ~, tri_edg] = calc_schism_edge(Mobj);
        varRaw = varRaw(:);

        varNew = nan(Mobj.nElems, 1);
        for m = [3 4]
            idx = Mobj.i34 == m;
            edg = tri_edg(idx, 1:m);

            V = reshape(varRaw(edg), size(edg));
            varNew(idx) = mean(V, 2);
        end
    otherwise
        error('Unknown conversion method: %s', conv_str);
end

end