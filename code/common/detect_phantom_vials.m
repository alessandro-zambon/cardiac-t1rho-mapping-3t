function [vial_masks, centers, phantom_mask] = detect_phantom_vials(ref_img, radius_px)
% DETECT_PHANTOM_VIALS Detect the 9 T1MES phantom vials in row-major order.

if nargin < 2 || isempty(radius_px)
    radius_px = 6;
end

[H, W] = size(ref_img);
norm_im = mat2gray(ref_img);

phantom_mask = imfill(norm_im > 0.12, 'holes');

bw = imclearborder(bwareaopen(norm_im > 0.55, 40));
stats = regionprops(bw, 'Centroid', 'Area', 'Eccentricity');
stats = stats([stats.Area] >= 60 & [stats.Area] <= 600 & [stats.Eccentricity] < 0.65);

if numel(stats) ~= 9
    bw2 = bwareaopen(imopen(norm_im > 0.45, strel('disk', 2)), 60);
    stats = regionprops(bw2, 'Centroid', 'Area', 'Eccentricity');
    stats = stats([stats.Area] >= 60 & [stats.Area] <= 600 & [stats.Eccentricity] < 0.65);
end

if numel(stats) ~= 9
    error('Expected 9 phantom vials, found %d.', numel(stats));
end

% Sort centroids row-major (3 rows top-to-bottom, then left-to-right)
pts = vertcat(stats.Centroid);
[~, iy] = sort(pts(:,2));
pts = pts(iy, :);
for r = 1:3
    idx = (r-1)*3 + (1:3);
    row_pts = pts(idx, :);
    [~, ix] = sort(row_pts(:,1));
    pts(idx, :) = row_pts(ix, :);
end
centers = pts;

% Circular ROIs shrunk by radius_px to avoid edge partial-volume effects
[X, Y] = meshgrid(1:W, 1:H);
vial_masks = false(H, W, 9);
for v = 1:9
    vial_masks(:,:,v) = ((X - centers(v,1)).^2 + (Y - centers(v,2)).^2) <= radius_px^2;
end
end
