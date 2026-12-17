%% Part 1: 2-Parameter vs. 3-Parameter T1rho Fitting (T1MES Phantom, B-SL)
clear; clc; close all;

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
dataDir  = fullfile(repoRoot, 'data', 'part1');
maskDir  = fullfile(repoRoot, 'masks');
resDir   = fullfile(repoRoot, 'results');
figDir   = fullfile(repoRoot, 'figures', 'part1');
if ~exist(resDir, 'dir'), mkdir(resDir); end
if ~exist(figDir, 'dir'), mkdir(figDir); end
addpath(fullfile(repoRoot, 'code', 'common'));

files  = dir(fullfile(dataDir, 'IM_*'));
files  = files(~[files.isdir]);
nScans = length(files);
tSL    = [60, 40, 20, 0];  % ms (frame 5 is SAT)

% Load all 5 repetitions and reconstruct 2P and 3P maps
[img_tmp, ~] = loadPhillipsDicom(fullfile(dataDir, files(1).name));
[Nx, Ny, ~]  = size(img_tmp);

maps_2p  = nan(Nx, Ny, nScans);
maps_3p  = nan(Nx, Ny, nScans);
imgs_all = zeros(Nx, Ny, 5, nScans);

fprintf('Reconstructing %d scans (Part 1)...\n', nScans);
for s = 1:nScans
    fpath = fullfile(dataDir, files(s).name);
    [img, info] = loadPhillipsDicom(fpath);
    imgs_all(:, :, :, s) = img;

    if s == 1
        disp('Dynamic order (frame; slice; dyn):');
        disp(info.dyn_slice);
    end

    [maps_2p(:, :, s), maps_3p(:, :, s)] = reconstructT1rhoMap(img, tSL, 'both');
    fprintf('Scan %d/%d (%s) completed.\n', s, nScans, files(s).name);
end

% Compare representative 2P vs 3P maps on Scan 1
figure('Name', 'Part 1: 2-Param vs 3-Param T1rho Maps', 'Color', 'w');
subplot(1, 2, 1);
imagesc(maps_2p(:, :, 1), [0 250]); axis image off; colormap turbo; colorbar;
title('2-Parameter Fit T_{1\rho} [ms]');

subplot(1, 2, 2);
imagesc(maps_3p(:, :, 1), [0 250]); axis image off; colormap turbo; colorbar;
title('3-Parameter Fit T_{1\rho} [ms] (with SAT)');

% Segment the 6 left myocardial vials of the T1MES phantom (exclude 3 right blood vials)
roiFile = fullfile(maskDir, 'phantom_rois_6vials.mat');
nVials  = 6;

if exist(roiFile, 'file')
    load(roiFile, 'vialMasks');
    fprintf('Loaded 6 vial ROIs from %s.\n', roiFile);
else
    figure('Name', 'Draw 6 Circular ROIs on Left Myocardial Vials', 'Color', 'w');
    imagesc(imgs_all(:, :, 4, 1)); axis image off; colormap gray;
    title('Draw a circle inside each of the 6 left myocardial vials (double-click to confirm)');

    vialMasks = false(Nx, Ny, nVials);
    for v = 1:nVials
        fprintf('Draw ROI for vial %d/%d...\n', v, nVials);
        h = drawcircle('Color', 'r', 'LineWidth', 1.5);
        wait(h);
        vialMasks(:, :, v) = createMask(h);
        text(h.Center(1), h.Center(2), num2str(v), 'Color', 'y', 'FontWeight', 'bold');
    end
    save(roiFile, 'vialMasks');
    fprintf('Saved ROIs to %s (reused by Part 2).\n', roiFile);
end

% Export 6-vial ROI overlay figure on Scan 1 baseline frame
fig_roi = figure('Visible', 'off', 'Position', [100 100 460 440], 'Color', 'w');
ax_roi  = axes(fig_roi);
anat1   = imgs_all(:, :, 4, 1);
imagesc(ax_roi, anat1, [0, prctile(anat1(:), 99)]);
axis(ax_roi, 'image', 'off'); colormap(ax_roi, gray); hold(ax_roi, 'on');
for v = 1:nVials
    B = bwboundaries(logical(vialMasks(:, :, v)));
    for b = 1:numel(B)
        plot(ax_roi, B{b}(:, 2), B{b}(:, 1), 'c-', 'LineWidth', 1.4);
    end
    [yy, xx] = find(vialMasks(:, :, v));
    text(ax_roi, mean(xx), mean(yy), sprintf('V%d', v), 'Color', 'y', ...
        'FontWeight', 'bold', 'FontSize', 10, 'HorizontalAlignment', 'center');
end
title(ax_roi, 'Part 1: 6 Myocardial Phantom Vial ROIs (Blood Vials Excluded)', 'FontSize', 10.5);
exportgraphics(fig_roi, fullfile(figDir, 'part1_vial_rois.png'), 'Resolution', 180);
close(fig_roi);

% Export 2P vs 3P T1rho maps across all 5 repetitions (2 x 5 grid)
fig_all = figure('Visible', 'off', 'Position', [100 100 1280 500], 'Color', 'w');
tl_all  = tiledlayout(2, nScans, 'TileSpacing', 'compact', 'Padding', 'compact');
for s = 1:nScans
    ax_t = nexttile(tl_all, s);
    imagesc(ax_t, maps_2p(:, :, s), [0 120]);
    axis(ax_t, 'image', 'off'); colormap(ax_t, turbo);
    title(ax_t, sprintf('2P Scan %d', s), 'FontSize', 10);

    ax_b = nexttile(tl_all, s + nScans);
    imagesc(ax_b, maps_3p(:, :, s), [0 120]);
    axis(ax_b, 'image', 'off'); colormap(ax_b, turbo);
    title(ax_b, sprintf('3P Scan %d', s), 'FontSize', 10);
end
cb_all = colorbar(ax_b);
cb_all.Layout.Tile  = 'east';
cb_all.Label.String = 'T_{1\rho} (ms)';
cb_all.FontSize     = 10;
title(tl_all, 'Part 1 (B-SL): 2-Parameter (Top) vs. 3-Parameter (Bottom) T_{1\rho} Maps Across 5 Scans', ...
    'FontSize', 12, 'FontWeight', 'bold');
exportgraphics(fig_all, fullfile(figDir, 'part1_2p_vs_3p_maps_all5scans.png'), 'Resolution', 180);
close(fig_all);

% Compute Mean, Spatial Precision (intra-vial SD/CV), and Repeatability (inter-scan SD/CV)
mean_2p = zeros(nVials, nScans);
sd_2p   = zeros(nVials, nScans);
mean_3p = zeros(nVials, nScans);
sd_3p   = zeros(nVials, nScans);

for s = 1:nScans
    m2 = maps_2p(:, :, s);
    m3 = maps_3p(:, :, s);
    for v = 1:nVials
        mask_v = logical(vialMasks(:, :, v));
        mean_2p(v, s) = mean(m2(mask_v), 'omitnan');
        sd_2p(v, s)   = std(m2(mask_v), 'omitnan');
        mean_3p(v, s) = mean(m3(mask_v), 'omitnan');
        sd_3p(v, s)   = std(m3(mask_v), 'omitnan');
    end
end

Vial = (1:nVials)';
Mean_2P_ms     = mean(mean_2p, 2);
Prec_SD_2P_ms  = mean(sd_2p, 2);
Prec_CV_2P_pct = mean((sd_2p ./ mean_2p) * 100, 2);
Rep_SD_2P_ms   = std(mean_2p, 0, 2);
Rep_CV_2P_pct  = (Rep_SD_2P_ms ./ Mean_2P_ms) * 100;

Mean_3P_ms     = mean(mean_3p, 2);
Prec_SD_3P_ms  = mean(sd_3p, 2);
Prec_CV_3P_pct = mean((sd_3p ./ mean_3p) * 100, 2);
Rep_SD_3P_ms   = std(mean_3p, 0, 2);
Rep_CV_3P_pct  = (Rep_SD_3P_ms ./ Mean_3P_ms) * 100;

ResultsTable = table(Vial, ...
    Mean_2P_ms, Prec_SD_2P_ms, Prec_CV_2P_pct, Rep_SD_2P_ms, Rep_CV_2P_pct, ...
    Mean_3P_ms, Prec_SD_3P_ms, Prec_CV_3P_pct, Rep_SD_3P_ms, Rep_CV_3P_pct);

disp('Part 1: 2-Parameter vs. 3-Parameter Fit (6 Vials, 5 Repetitions)');
disp(ResultsTable);
writetable(ResultsTable, fullfile(resDir, 'part1_metrics.csv'));

% Bar chart comparing Mean T1rho, Spatial Precision SD, and Repeatability SD
figure('Name', 'Part 1: Precision & Repeatability Comparison [ms]', 'Color', 'w');

subplot(1, 3, 1);
bar([Mean_2P_ms, Mean_3P_ms]);
xlabel('Vial #'); ylabel('Mean T_{1\rho} [ms]'); title('Mean T_{1\rho}');
legend('2-Param', '3-Param', 'Location', 'northwest'); grid on;

subplot(1, 3, 2);
bar([Prec_SD_2P_ms, Prec_SD_3P_ms]);
xlabel('Vial #'); ylabel('Intra-Vial SD [ms]'); title('Spatial Precision');
legend('2-Param', '3-Param', 'Location', 'northwest'); grid on;

subplot(1, 3, 3);
bar([Rep_SD_2P_ms, Rep_SD_3P_ms]);
xlabel('Vial #'); ylabel('Inter-Scan SD [ms]'); title('Repeatability');
legend('2-Param', '3-Param', 'Location', 'northwest'); grid on;

% Paired two-sided Wilcoxon signed-rank test (requires Statistics Toolbox)
if exist('signrank', 'file') == 2
    [p_mean, h_mean] = signrank(Mean_2P_ms, Mean_3P_ms);
    [p_prec, h_prec] = signrank(Prec_SD_2P_ms, Prec_SD_3P_ms);
    [p_rep,  h_rep]  = signrank(Rep_SD_2P_ms, Rep_SD_3P_ms);

    fprintf('\nWilcoxon Signed-Rank Test (2P vs 3P, N = 6 Vials)\n');
    fprintf('Mean T1rho [ms]:       p = %.4f (h = %d)\n', p_mean, h_mean);
    fprintf('Spatial Prec SD [ms]:  p = %.4f (h = %d)\n', p_prec, h_prec);
    fprintf('Repeatability SD [ms]: p = %.4f (h = %d)\n', p_rep,  h_rep);
else
    fprintf('\nStatistics Toolbox not available: skipping Wilcoxon signed-rank test.\n');
end
