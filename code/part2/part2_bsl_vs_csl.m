%% Part 2: Balanced (B-SL) vs. Composite (C-SL) Spin-Lock Comparison
clear; clc; close all;

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
dataDir  = fullfile(repoRoot, 'data');
maskDir  = fullfile(repoRoot, 'masks');
resDir   = fullfile(repoRoot, 'results');
figDir   = fullfile(repoRoot, 'figures', 'part2');
if ~exist(resDir, 'dir'), mkdir(resDir); end
if ~exist(figDir, 'dir'), mkdir(figDir); end
addpath(fullfile(repoRoot, 'code', 'common'));

tSL = [60, 40, 20, 0];  % ms (frame 5 is SAT)

% Load and reconstruct Part 1 (B-SL) and Part 2 (C-SL) using the 3-parameter fit
files_BSL = dir(fullfile(dataDir, 'part1', 'IM_*'));
files_BSL = files_BSL(~[files_BSL.isdir]);

files_CSL = dir(fullfile(dataDir, 'part2', 'IM_*'));
files_CSL = files_CSL(~[files_CSL.isdir]);

nScans = length(files_CSL);
[img_tmp, ~] = loadPhillipsDicom(fullfile(dataDir, 'part2', files_CSL(1).name));
[Nx, Ny, ~]  = size(img_tmp);

maps_BSL = nan(Nx, Ny, nScans);
R2_BSL   = nan(Nx, Ny, nScans);
maps_CSL = nan(Nx, Ny, nScans);
R2_CSL   = nan(Nx, Ny, nScans);

fprintf('Reconstructing B-SL (Part 1) and C-SL (Part 2) maps...\n');
for s = 1:nScans
    [img1, ~] = loadPhillipsDicom(fullfile(dataDir, 'part1', files_BSL(s).name));
    [~, maps_BSL(:, :, s), ~, R2_BSL(:, :, s)] = reconstructT1rhoMap(img1, tSL, '3p');

    [img2, ~] = loadPhillipsDicom(fullfile(dataDir, 'part2', files_CSL(s).name));
    [~, maps_CSL(:, :, s), ~, R2_CSL(:, :, s)] = reconstructT1rhoMap(img2, tSL, '3p');

    fprintf('Repetition %d/%d completed.\n', s, nScans);
end

% Visual comparison of T1rho and R^2 maps on Scan 1
figure('Name', 'Part 2: B-SL vs C-SL Quality Comparison (Scan 1)', 'Color', 'w');

subplot(2, 2, 1);
imagesc(maps_BSL(:, :, 1), [0 220]); axis image off; colormap(gca, 'turbo'); colorbar;
title('B-SL (Part 1) - T_{1\rho} Map [ms]');

subplot(2, 2, 2);
imagesc(maps_CSL(:, :, 1), [0 220]); axis image off; colormap(gca, 'turbo'); colorbar;
title('C-SL (Part 2) - T_{1\rho} Map [ms]');

subplot(2, 2, 3);
imagesc(R2_BSL(:, :, 1), [0.9 1]); axis image off; colormap(gca, 'parula'); colorbar;
title('B-SL - Fit Quality (R^2)');

subplot(2, 2, 4);
imagesc(R2_CSL(:, :, 1), [0.9 1]); axis image off; colormap(gca, 'parula'); colorbar;
title('C-SL - Fit Quality (R^2)');

% Export B-SL vs C-SL T1rho maps across all 5 repetitions (2 x 5 grid)
fig_m = figure('Visible', 'off', 'Position', [100 100 1280 500], 'Color', 'w');
tl_m  = tiledlayout(2, nScans, 'TileSpacing', 'compact', 'Padding', 'compact');
for s = 1:nScans
    ax_t = nexttile(tl_m, s);
    imagesc(ax_t, maps_BSL(:, :, s), [0 80]);
    axis(ax_t, 'image', 'off'); colormap(ax_t, turbo);
    title(ax_t, sprintf('B-SL Scan %d', s), 'FontSize', 10);

    ax_b = nexttile(tl_m, s + nScans);
    imagesc(ax_b, maps_CSL(:, :, s), [0 80]);
    axis(ax_b, 'image', 'off'); colormap(ax_b, turbo);
    title(ax_b, sprintf('C-SL Scan %d', s), 'FontSize', 10);
end
cb_m = colorbar(ax_b);
cb_m.Layout.Tile  = 'east';
cb_m.Label.String = 'T_{1\rho} (ms)';
cb_m.FontSize     = 10;
title(tl_m, 'Part 2: Doubly-Refocused B-SL (Top) vs. Single-Refocused C-SL (Bottom) Maps', ...
    'FontSize', 12, 'FontWeight', 'bold');
exportgraphics(fig_m, fullfile(figDir, 'part2_bsl_vs_csl_maps_all5scans.png'), 'Resolution', 180);
close(fig_m);

% Export B-SL vs C-SL R^2 goodness-of-fit maps across all 5 repetitions (2 x 5 grid)
fig_r = figure('Visible', 'off', 'Position', [100 100 1280 500], 'Color', 'w');
tl_r  = tiledlayout(2, nScans, 'TileSpacing', 'compact', 'Padding', 'compact');
for s = 1:nScans
    ax_t = nexttile(tl_r, s);
    imagesc(ax_t, R2_BSL(:, :, s), [0.90 1.00]);
    axis(ax_t, 'image', 'off'); colormap(ax_t, parula);
    title(ax_t, sprintf('B-SL Scan %d', s), 'FontSize', 10);

    ax_b = nexttile(tl_r, s + nScans);
    imagesc(ax_b, R2_CSL(:, :, s), [0.90 1.00]);
    axis(ax_b, 'image', 'off'); colormap(ax_b, parula);
    title(ax_b, sprintf('C-SL Scan %d', s), 'FontSize', 10);
end
cb_r = colorbar(ax_b);
cb_r.Layout.Tile  = 'east';
cb_r.Label.String = 'R^2';
cb_r.FontSize     = 10;
title(tl_r, 'Part 2: Mono-Exponential Fit Quality (R^2) Across 5 Scans (B-SL vs. C-SL)', ...
    'FontSize', 12, 'FontWeight', 'bold');
exportgraphics(fig_r, fullfile(figDir, 'part2_bsl_vs_csl_r2_all5scans.png'), 'Resolution', 180);
close(fig_r);

% Reuse the 6 myocardial vial ROIs saved by Part 1
roiFile = fullfile(maskDir, 'phantom_rois_6vials.mat');
if exist(roiFile, 'file')
    load(roiFile, 'vialMasks');
else
    error('phantom_rois_6vials.mat not found in masks/. Run part1_fitting_comparison.m first.');
end
nVials = size(vialMasks, 3);

mean_BSL = zeros(nVials, nScans); sd_BSL = zeros(nVials, nScans); r2_v_BSL = zeros(nVials, nScans);
mean_CSL = zeros(nVials, nScans); sd_CSL = zeros(nVials, nScans); r2_v_CSL = zeros(nVials, nScans);

for s = 1:nScans
    mB = maps_BSL(:, :, s); rB = R2_BSL(:, :, s);
    mC = maps_CSL(:, :, s); rC = R2_CSL(:, :, s);
    for v = 1:nVials
        mask_v = logical(vialMasks(:, :, v));
        mean_BSL(v, s) = mean(mB(mask_v), 'omitnan');
        sd_BSL(v, s)   = std(mB(mask_v), 'omitnan');
        r2_v_BSL(v, s) = mean(rB(mask_v), 'omitnan');

        mean_CSL(v, s) = mean(mC(mask_v), 'omitnan');
        sd_CSL(v, s)   = std(mC(mask_v), 'omitnan');
        r2_v_CSL(v, s) = mean(rC(mask_v), 'omitnan');
    end
end

Vial = (1:nVials)';

Mean_BSL_ms     = mean(mean_BSL, 2);
Prec_SD_BSL_ms  = mean(sd_BSL, 2);
Prec_CV_BSL_pct = mean((sd_BSL ./ mean_BSL) * 100, 2);
Rep_SD_BSL_ms   = std(mean_BSL, 0, 2);
Rep_CV_BSL_pct  = (Rep_SD_BSL_ms ./ Mean_BSL_ms) * 100;
R2_Mean_BSL     = mean(r2_v_BSL, 2);

Mean_CSL_ms     = mean(mean_CSL, 2);
Prec_SD_CSL_ms  = mean(sd_CSL, 2);
Prec_CV_CSL_pct = mean((sd_CSL ./ mean_CSL) * 100, 2);
Rep_SD_CSL_ms   = std(mean_CSL, 0, 2);
Rep_CV_CSL_pct  = (Rep_SD_CSL_ms ./ Mean_CSL_ms) * 100;
R2_Mean_CSL     = mean(r2_v_CSL, 2);

ComparisonTable = table(Vial, ...
    Mean_BSL_ms, Prec_SD_BSL_ms, Prec_CV_BSL_pct, Rep_SD_BSL_ms, Rep_CV_BSL_pct, R2_Mean_BSL, ...
    Mean_CSL_ms, Prec_SD_CSL_ms, Prec_CV_CSL_pct, Rep_SD_CSL_ms, Rep_CV_CSL_pct, R2_Mean_CSL);

disp('Part 2: B-SL vs. C-SL (3-Parameter Fit)');
disp(ComparisonTable);
writetable(ComparisonTable, fullfile(resDir, 'part2_metrics.csv'));

% Bar charts comparing Mean T1rho, Spatial Precision (CV%), Repeatability (CV%), and R^2
fig_bars = figure('Name', 'Part 2: B-SL vs C-SL Quantitative Metrics', 'Color', 'w', 'Position', [100 100 1200 380]);
tl_bars  = tiledlayout(fig_bars, 1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile(tl_bars, 1);
bar(ax1, [Mean_BSL_ms, Mean_CSL_ms]);
ylim(ax1, [0 55]); xticks(ax1, 1:nVials);
xlabel(ax1, 'Vial #'); ylabel(ax1, 'Mean T_{1\rho} [ms]');
title(ax1, 'Mean T_{1\rho}'); grid(ax1, 'on'); box(ax1, 'on'); set(ax1, 'FontSize', 10);

ax2 = nexttile(tl_bars, 2);
bar(ax2, [Prec_CV_BSL_pct, Prec_CV_CSL_pct]);
ylim(ax2, [0 145]); xticks(ax2, 1:nVials);
xlabel(ax2, 'Vial #'); ylabel(ax2, 'Intra-Vial CV [%]');
title(ax2, 'Spatial Precision'); grid(ax2, 'on'); box(ax2, 'on'); set(ax2, 'FontSize', 10);

ax3 = nexttile(tl_bars, 3);
bar(ax3, [Rep_CV_BSL_pct, Rep_CV_CSL_pct]);
ylim(ax3, [0 8]); xticks(ax3, 1:nVials);
xlabel(ax3, 'Vial #'); ylabel(ax3, 'Inter-Scan CV [%]');
title(ax3, 'Repeatability'); grid(ax3, 'on'); box(ax3, 'on'); set(ax3, 'FontSize', 10);

ax4 = nexttile(tl_bars, 4);
bar(ax4, [R2_Mean_BSL, R2_Mean_CSL]);
ylim(ax4, [0.85 1.01]); xticks(ax4, 1:nVials);
xlabel(ax4, 'Vial #'); ylabel(ax4, 'Mean R^2');
title(ax4, 'Fit Quality R^2'); grid(ax4, 'on'); box(ax4, 'on'); set(ax4, 'FontSize', 10);

lgd = legend(ax1, {'B-SL (Part 1)', 'C-SL (Part 2)'}, 'Orientation', 'horizontal', 'FontSize', 10);
lgd.Layout.Tile = 'north';

exportgraphics(fig_bars, fullfile(figDir, 'part2_bars.png'), 'Resolution', 180);
