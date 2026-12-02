function [Fx, Fy, Fxy] = calc_schism_grad(Mobj, F, grd_ctr)
% Calculate the gradient (units m-1) on an unstructured grid.
%
%% Syntax
% [Fx, Fy, Fxy] = calc_schism_grad(Mobj, F)
%
%% Description
% [Fx, Fy, Fxy] = calc_schism_grad(Mobj, F)
%
%% Examples
% [Fx, Fy, Fxy] = calc_schism_grad(Mobj, Mobj.depth);
%
% figure
% disp_schism_var(Mobj, Fxy, 'EdgeColor', 'k')
% clim([0 0.025])
%
%% Input Arguments
% Mobj - mesh object; datastruct
%       a datastruct containing the mesh info.
% F - variable data; numeric
%       variable data defined at node centers.
% grd_ctr - grid center; char
%       the grid center used for output (node/edge). Note that the original
%       calculation is done on element centers. Default: grd_ctr = 'node'.
%
%% Output Arguments
% Fx - gradient along x-axis; numeric
%       variable gradient along x-axis
% Fy - gradient along y-axis; numeric
%       variable gradient along y-axis
% Fxy - sum of gradients; numeric
%       total gradient.
%
%% Notes
% This function calculates the gradient at element centers using Finite
% Volume Method. As for quad cells, the gradient is defined as the average
% of its two splited triangular cells' gradient. This function also
% considered the map projetion.
%
%% Author Info
% Created by Wenfan Wu, Virginia Institute of Marine Science in 2024.
% Last Updated on 1 Dec 2026.
% Email: wwu@vims.edu
%
% See also: calc_schism_area

%% Parse inputs
if nargin < 3; grd_ctr = 'node'; end

%% Prepare grid information
i34 = Mobj.i34; F = F(:);

tri = Mobj.tri; 
tri(Mobj.i34==3, 4) = tri(Mobj.i34==3, 2);
assert(numel(F)==Mobj.nNodes, 'F must be defined at node centers.');

X = reshape(Mobj.lon(tri), size(tri));
Y = reshape(Mobj.lat(tri), size(tri));

% Convert to local Cartesian coordinates
if strncmpi(Mobj.coord, 'geographic', 3)
    R = 6371000;
    dlon = mod(X-X(:,1)+180,360)-180;
    X = R*deg2rad(dlon).*cosd(Mobj.latc(:));
    Y = R*deg2rad(Y-Y(:,1));
else
    X = X-X(:,1);
    Y = Y-Y(:,1);
end

%% Calculation
v1 = F(tri(:,1)); v2 = F(tri(:,2)); v3 = F(tri(:,3)); v4 = F(tri(:,4));
x2 = X(:,2); x3 = X(:,3); x4 = X(:,4);
y2 = Y(:,2); y3 = Y(:,3); y4 = Y(:,4);

% Variable differences
dv2 = v2-v1; dv3 = v3-v1; dv4 = v4-v1;

Fx = nan(Mobj.nElems,1);
Fy = nan(Mobj.nElems,1);

% Triangle 1: nodes 1, 2, 3
A1 = x2.*y3-x3.*y2;
sx1 = dv2.*y3-dv3.*y2;
sy1 = x2.*dv3-x3.*dv2;

% Triangle 2: nodes 1, 3, 4
A2 = x3.*y4-x4.*y3;
sx2 = dv3.*y4-dv4.*y3;
sy2 = x3.*dv4-x4.*dv3;

% For triangular cells
idx = i34==3 & A1~=0;

Fx(idx) = sx1(idx)./A1(idx);
Fy(idx) = sy1(idx)./A1(idx);

% For quadrangular cells (Area-weighted average of the two triangles)
idx = i34==4 & A1.*A2>0;

Fx(idx) = (sx1(idx)+sx2(idx))./(A1(idx)+A2(idx));
Fy(idx) = (sy1(idx)+sy2(idx))./(A1(idx)+A2(idx));

% Check invalid elements
if any(~isfinite(Fx) | ~isfinite(Fy))
    warning('Invalid gradient detected in some elements.');
end

%% Convert onto node/side centers
switch lower(grd_ctr(1:4))
    case 'node'
        Fx = convert_schism_var(Mobj, Fx, 'elem2node');
        Fy = convert_schism_var(Mobj, Fy, 'elem2node');

    case {'edge', 'side'}
        Fx = convert_schism_var(Mobj, Fx, 'elem2edge');
        Fy = convert_schism_var(Mobj, Fy, 'elem2edge');

    case 'elem'
        % Keep gradients at element centers

    otherwise
        error('Unknown grid center: %s', grd_ctr);
end

% Magnitude of the gradient
Fxy = hypot(Fx, Fy);

end

% Debug
% Mobj.coord = 'Cartesian';
% F = 2*Mobj.lon(:)+3*Mobj.lat(:)+100;
% [Fx,Fy,Fxy] = calc_schism_grad(Mobj,F);
% 
% fprintf('Fx error: %.4e\n', max(abs(Fx-2)));
% fprintf('Fy error: %.4e\n', max(abs(Fy-3)));
% fprintf('Fxy error: %.4e\n', max(abs(Fxy-sqrt(13))));
