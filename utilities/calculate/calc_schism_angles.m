function angles = calc_schism_angles(Mobj)
% Calculate the interior angles (deg) of each cell
%
%% Syntax
% angles = calc_schism_angles(Mobj)
%
%% Description
% angles = calc_schism_angles(Mobj) calculates the interior angles of each cell
%
%% Examples
% angles = calc_schism_angles(Mobj);
% angles_sum = sum(angles, 2, 'omitnan');
% 
% figure('Position', [680, 182, 592, 696], 'Color', 'w')
% disp_schism_var(Mobj, angles_sum, 'EdgeColor', 'k')
%
%% Input Arguments
% Mobj - mesh object; datastruct
%       the datastruct used to store mesh info.
%
%% Output Arguments
% angles - interior angles; numeric
%       the interior angles (0-180) of each cell.
%
%% Author Info
% Created by Wenfan Wu, Virginia Institute of Marine Science in 2024.
% Last Updated on 1 Dec 2026.
% Email: wwu@vims.edu
%
% See also: calc_schism_skew

%% Parse inputs
angles = nan(Mobj.nElems,4);

tri = Mobj.tri;
tri(Mobj.i34==3,4) = tri(Mobj.i34==3,3);  % fillmissing

lon_tri = Mobj.lon(tri); lat_tri = Mobj.lat(tri);
% Local Cartesian approximation
if strncmpi(Mobj.coord, 'geographic', 3)
    dlon = mod(lon_tri - lon_tri(:,1) + 180,360) -180;
    lon_tri = dlon.*cosd(Mobj.latc(:));
    lat_tri = lat_tri - lat_tri(:,1);
end

% vertex #1
v1 = [lon_tri(:,4), lat_tri(:,4)] - [lon_tri(:,1), lat_tri(:,1)];
v2 = [lon_tri(:,2), lat_tri(:,2)] - [lon_tri(:,1), lat_tri(:,1)];
angles(:, 1) = calc_vector_angles(v1, v2);

% vertex #2
v1 = [lon_tri(:,1), lat_tri(:,1)] - [lon_tri(:,2), lat_tri(:,2)];
v2 = [lon_tri(:,3), lat_tri(:,3)] - [lon_tri(:,2), lat_tri(:,2)];
angles(:, 2) = calc_vector_angles(v1, v2);

% vertex #3
v1 = [lon_tri(:,2), lat_tri(:,2)] - [lon_tri(:,3), lat_tri(:,3)];
v2 = [lon_tri(:,4), lat_tri(:,4)] - [lon_tri(:,3), lat_tri(:,3)];
angles(:, 3) = calc_vector_angles(v1, v2);

% vertex #4
v1 = [lon_tri(:,3), lat_tri(:,3)] - [lon_tri(:,4), lat_tri(:,4)];
v2 = [lon_tri(:,1), lat_tri(:,1)] - [lon_tri(:,4), lat_tri(:,4)];
angles(:, 4) = calc_vector_angles(v1, v2);

% adjust for triangular cells
angles(Mobj.i34==3,3) = 180-angles(Mobj.i34==3,1)-angles(Mobj.i34==3,2);
angles(Mobj.i34==3,4) = nan;

end

function A = calc_vector_angles(v1, v2)
% Calculate the angles (deg) between two 2D vectors.

% Dot and cross products
dot_prod = sum(v1.*v2, 2);
cross_prod = v1(:,1).*v2(:,2) - v1(:,2).*v2(:,1);

% Calculate angles in degrees
A = atan2d(abs(cross_prod), dot_prod);

% Handle zero-length vectors
A(all(v1==0,2) | all(v2==0,2)) = NaN;

end

