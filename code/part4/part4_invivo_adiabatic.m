%% Part 4: In Vivo Myocardial T1rho Mapping (Adiabatic SL, 3 Short-Axis Slices)
clear; clc; close all;

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
dataDir  = fullfile(repoRoot, 'data', 'part4');
maskDir  = fullfile(repoRoot, 'masks', 'slicer_part4');
resDir   = fullfile(repoRoot, 'results');
figDir   = fullfile(repoRoot, 'figures', 'part4');
if ~exist(resDir, 'dir'), mkdir(resDir); end
if ~exist(figDir, 'dir'), mkdir(figDir); end
addpath(fullfile(repoRoot, 'code', 'common'));

scan_files = {'IM_0023', 'IM_0038', 'IM_0056'};
mask_files = {'Seg_0023.nii', 'Seg_0038.nii', 'Seg_0056.nii'};
tsl_ms     = [180, 120, 60, 0];

T1rho_maps = cell(1, 3);
R2_maps    = cell(1, 3);
myo_masks  = cell(1, 3);
slice_mean = zeros(3, 1);
slice_sd   = zeros(3, 1);
slice_cov  = zeros(3, 1);
slice_r2   = zeros(3, 1);

fig = figure('Visible', 'off', 'Position', [100 100 1150 680]);
tl  = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for s = 1:3
    [img, ~] = loadPhillipsDicom(fullfile(dataDir, scan_files{s}));
    mask     = logical(squeeze(niftiread(fullfile(maskDir, mask_files{s}))) > 0);

    body = (max(img(:,:,1:4), [], 3) > 0.04 * max(img(:))) | mask;
    [t1rho_map, r2_map] = fit_t1rho_map(img, tsl_ms, '3p', body);

    T1rho_maps{s} = t1rho_map;
    R2_maps{s}    = r2_map;
    myo_masks{s}  = mask;

    % Adiabatic myocardial T1rho reaches ~180-220 ms; upper threshold < 600 ms excludes outliers
    vals_raw = t1rho_map(mask);
    vals     = vals_raw(~isnan(vals_raw) & vals_raw > 0 & vals_raw < 600);
    slice_mean(s) = mean(vals);
    slice_sd(s)   = std(vals);
    slice_cov(s)  = 100 * slice_sd(s) / slice_mean(s);
    slice_r2(s)   = mean(r2_map(mask), 'omitnan');

    fprintf('Slice %d (%s) | N_total=%d | N_valid(<600ms)=%d | Mean_R2=%.4f\n', ...
        s, scan_files{s}, nnz(mask), numel(vals), slice_r2(s));

    ax1 = nexttile(tl, s);
    anat = img(:,:,4);
    imagesc(ax1, anat, [0, prctile(anat(:), 99)]);
    axis(ax1, 'image', 'off');
    colormap(ax1, gray);
    hold(ax1, 'on');
    B = bwboundaries(mask);
    for b = 1:numel(B)
        plot(ax1, B{b}(:,2), B{b}(:,1), 'r-', 'LineWidth', 1.4);
    end
    title(ax1, sprintf('Slice %d - Myocardium ROI', s), 'FontSize', 11);

    ax2 = nexttile(tl, s + 3);
    imagesc(ax2, t1rho_map, [0, 350]);
    axis(ax2, 'image', 'off');
    colormap(ax2, turbo);
    hold(ax2, 'on');
    for b = 1:numel(B)
        plot(ax2, B{b}(:,2), B{b}(:,1), 'w-', 'LineWidth', 1.2);
    end
    title(ax2, sprintf('Slice %d: T_{1\\rho,adiab} = %.1f \\pm %.1f ms', s, slice_mean(s), slice_sd(s)), 'FontSize', 11);
end

cb = colorbar(ax2);
cb.Layout.Tile  = 'east';
cb.Label.String = 'T_{1\rho,adiab} (ms)';
cb.FontSize     = 11;
title(tl, 'Part 4: In Vivo Myocardial T_{1\rho} Mapping (Adiabatic SL)', 'FontSize', 13, 'FontWeight', 'bold');

exportgraphics(fig, fullfile(figDir, 'part4_invivo_adiabatic.png'), 'Resolution', 150);
close(fig);

% Export R^2 goodness-of-fit maps across all 3 short-axis slices
fig_r2 = figure('Visible', 'off', 'Position', [100 100 1150 380], 'Color', 'w');
tl_r2  = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
for s = 1:3
    ax_r = nexttile(tl_r2, s);
    imagesc(ax_r, R2_maps{s}, [0.80, 1.00]);
    axis(ax_r, 'image', 'off');
    colormap(ax_r, parula);
    hold(ax_r, 'on');
    B = bwboundaries(myo_masks{s});
    for b = 1:numel(B)
        plot(ax_r, B{b}(:,2), B{b}(:,1), 'w-', 'LineWidth', 1.2);
    end
    title(ax_r, sprintf('Slice %d: Mean R^2 = %.3f', s, slice_r2(s)), 'FontSize', 11);
end
cb_r2 = colorbar(ax_r);
cb_r2.Layout.Tile  = 'east';
cb_r2.Label.String = 'R^2';
cb_r2.FontSize     = 11;
title(tl_r2, 'Part 4: In Vivo Mono-Exponential Fit Quality R^2 (Adiabatic SL)', 'FontSize', 13, 'FontWeight', 'bold');
exportgraphics(fig_r2, fullfile(figDir, 'part4_r2_maps.png'), 'Resolution', 150);
close(fig_r2);

Slice = (1:3)';
T_part4 = table(Slice, slice_mean, slice_sd, slice_cov, ...
    'VariableNames', {'Slice', 'Mean_T1rho_ms', 'Precision_SD_ms', 'Precision_CoV_pct'});

disp('Part 4: In Vivo Adiabatic T1rho Results');
disp(T_part4);
fprintf('Cross-slice Mean: %.2f ms | Reproducibility SD: %.2f ms (CoV: %.2f%%)\n', ...
    mean(slice_mean), std(slice_mean), 100 * std(slice_mean) / mean(slice_mean));

writetable(T_part4, fullfile(resDir, 'part4_metrics.csv'));
save(fullfile(resDir, 'part4_results.mat'), 'T1rho_maps', 'myo_masks', 'slice_mean', 'slice_sd', 'slice_cov', 'T_part4');
