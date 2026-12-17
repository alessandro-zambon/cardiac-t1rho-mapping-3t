%% Part 5: Recovery Delay Sensitivity (2000-6000 ms, Adiabatic vs. Non-Adiabatic)
clear; clc; close all;

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
dataDir  = fullfile(repoRoot, 'data', 'part5');
maskDir  = fullfile(repoRoot, 'masks');
resDir   = fullfile(repoRoot, 'results');
figDir   = fullfile(repoRoot, 'figures', 'part5');
if ~exist(resDir, 'dir'), mkdir(resDir); end
if ~exist(figDir, 'dir'), mkdir(figDir); end
addpath(fullfile(repoRoot, 'code', 'common'));

files        = dir(fullfile(dataDir, 'IM_*'));
files        = files(~[files.isdir]);
delays_ms    = [2000, 3000, 4000, 5000, 6000];
tsl_adiab    = [180, 120, 60, 0];   % Scans 1..5: adiabatic SL
tsl_nonadiab = [60, 40, 20, 0];     % Scans 6..10: non-adiabatic SL

% Load the shared 6 myocardial phantom ROIs (consistent with Parts 1 and 2)
roiFile = fullfile(maskDir, 'phantom_rois_6vials.mat');
if exist(roiFile, 'file')
    load(roiFile, 'vialMasks');
else
    error('phantom_rois_6vials.mat not found in masks/. Run part1_fitting_comparison.m first.');
end
nMyo = size(vialMasks, 3);

% Detect phantom foreground mask and excluded right-column blood vials on Scan 1
[img1, ~] = loadPhillipsDicom(fullfile(dataDir, files(1).name));
[all9_masks, ~, phantom_mask] = detect_phantom_vials(img1(:,:,4), 6);
[H, W] = size(phantom_mask);

maps_adiab       = nan(H, W, 5);
maps_nonadiab    = nan(H, W, 5);
mean_adiab_3p    = zeros(5, nMyo); std_adiab_3p    = zeros(5, nMyo);
mean_nonadiab_3p = zeros(5, nMyo); std_nonadiab_3p = zeros(5, nMyo);
blood_b2_adiab   = zeros(5, 1);

% Reconstruct 3P maps across all 5 recovery delays
for k = 1:5
    [img_a, ~] = loadPhillipsDicom(fullfile(dataDir, files(k).name));
    [ta_3p, ~] = fit_t1rho_map(img_a, tsl_adiab, '3p', phantom_mask);
    maps_adiab(:, :, k) = ta_3p;

    [img_na, ~] = loadPhillipsDicom(fullfile(dataDir, files(k + 5).name));
    [tna_3p, ~] = fit_t1rho_map(img_na, tsl_nonadiab, '3p', phantom_mask);
    maps_nonadiab(:, :, k) = tna_3p;

    for v = 1:nMyo
        m = logical(vialMasks(:, :, v));
        va3  = ta_3p(m);  mean_adiab_3p(k, v)    = mean(va3, 'omitnan');  std_adiab_3p(k, v)    = std(va3, 'omitnan');
        vna3 = tna_3p(m); mean_nonadiab_3p(k, v) = mean(vna3, 'omitnan'); std_nonadiab_3p(k, v) = std(vna3, 'omitnan');
    end
    blood_b2_adiab(k) = mean(ta_3p(all9_masks(:, :, 6)), 'omitnan');
end

% Build summary table for Vials 1-6
nRows = nMyo * 5;
Vial             = zeros(nRows, 1);
Delay_ms         = zeros(nRows, 1);
Adiab_3P_Mean    = zeros(nRows, 1);
Adiab_3P_SD      = zeros(nRows, 1);
NonAdiab_3P_Mean = zeros(nRows, 1);
NonAdiab_3P_SD   = zeros(nRows, 1);

row_idx = 0;
for v = 1:nMyo
    for k = 1:5
        row_idx = row_idx + 1;
        Vial(row_idx)             = v;
        Delay_ms(row_idx)         = delays_ms(k);
        Adiab_3P_Mean(row_idx)    = mean_adiab_3p(k, v);
        Adiab_3P_SD(row_idx)      = std_adiab_3p(k, v);
        NonAdiab_3P_Mean(row_idx) = mean_nonadiab_3p(k, v);
        NonAdiab_3P_SD(row_idx)   = std_nonadiab_3p(k, v);
    end
end

T_part5_myo = table(Vial, Delay_ms, ...
    Adiab_3P_Mean, Adiab_3P_SD, NonAdiab_3P_Mean, NonAdiab_3P_SD);
disp('Part 5: T1rho vs Recovery Delay (Vials 1-6)');
disp(T_part5_myo);
writetable(T_part5_myo, fullfile(resDir, 'part5_metrics.csv'));

fprintf('Excluded blood vial B2 (raw V6) Adiabatic 3P [d=2000 -> 6000 ms]: %.1f -> %.1f ms\n', ...
    blood_b2_adiab(1), blood_b2_adiab(5));

% Plot recovery-delay trends (odd vials: short-T1 post-contrast; even: native)
fig = figure('Visible', 'off', 'Position', [100 100 1150 380], 'Color', 'w');
tl  = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

col_map = [0.85 0.33 0.10;
           0.00 0.45 0.74;
           0.93 0.69 0.13;
           0.49 0.18 0.56;
           0.64 0.08 0.18;
           0.20 0.63 0.17];
ls_map  = {'--', '-', '--', '-', '--', '-'};
tag_map = {'Vial 1 (short-T1)', 'Vial 2 (native)', 'Vial 3 (short-T1)', ...
           'Vial 4 (native)', 'Vial 5 (short-T1)', 'Vial 6 (native)'};

ax1 = nexttile(tl, 1); hold(ax1, 'on'); grid(ax1, 'on');
for v = 1:nMyo
    errorbar(ax1, delays_ms, mean_adiab_3p(:, v), std_adiab_3p(:, v), ...
        'LineStyle', ls_map{v}, 'Marker', 'o', 'Color', col_map(v, :), ...
        'LineWidth', 1.5, 'CapSize', 3, 'DisplayName', tag_map{v});
end
xline(ax1, 3500, 'k--', 'Standard 3.5 s', 'LabelVerticalAlignment', 'bottom', ...
    'LabelOrientation', 'horizontal', 'FontSize', 8.5, 'HandleVisibility', 'off');
xlabel(ax1, 'Recovery Delay d (ms)', 'FontSize', 10);
ylabel(ax1, 'T_{1\rho,adiab} (ms)', 'FontSize', 10);
xlim(ax1, [1700 6300]); ylim(ax1, [100 265]);
title(ax1, 'Adiabatic Spin-Lock (3P Fit)', 'FontSize', 11);
legend(ax1, 'Location', 'eastoutside', 'FontSize', 8);

ax2 = nexttile(tl, 2); hold(ax2, 'on'); grid(ax2, 'on');
for v = 1:nMyo
    errorbar(ax2, delays_ms, mean_nonadiab_3p(:, v), std_nonadiab_3p(:, v), ...
        'LineStyle', ls_map{v}, 'Marker', 's', 'Color', col_map(v, :), ...
        'LineWidth', 1.5, 'CapSize', 3, 'DisplayName', tag_map{v});
end
xline(ax2, 3500, 'k--', 'Standard 3.5 s', 'LabelVerticalAlignment', 'bottom', ...
    'LabelOrientation', 'horizontal', 'FontSize', 8.5, 'HandleVisibility', 'off');
xlabel(ax2, 'Recovery Delay d (ms)', 'FontSize', 10);
ylabel(ax2, 'T_{1\rho} (ms)', 'FontSize', 10);
xlim(ax2, [1700 6300]); ylim(ax2, [15 65]);
title(ax2, 'Non-Adiabatic Spin-Lock (3P Fit)', 'FontSize', 11);

title(tl, 'Part 5: Magnetization Recovery Delay Sensitivity Across Vials 1-6', ...
    'FontSize', 12, 'FontWeight', 'bold');
exportgraphics(fig, fullfile(figDir, 'part5_recovery_delay_trends.png'), 'Resolution', 180);
close(fig);

% Export spatial T1rho maps for all 10 scans (2 x 5 grid: Adiabatic top, Non-Adiabatic bottom)
fig_m = figure('Visible', 'off', 'Position', [100 100 1320 520], 'Color', 'w');
tl_m  = tiledlayout(2, 5, 'TileSpacing', 'compact', 'Padding', 'compact');

for k = 1:5
    ax_a = nexttile(tl_m, k);
    imagesc(ax_a, maps_adiab(:, :, k), [0 300]);
    axis(ax_a, 'image', 'off'); colormap(ax_a, turbo);
    title(ax_a, sprintf('Adiabatic d = %d ms', delays_ms(k)), 'FontSize', 9.5);
end
cb_a = colorbar(ax_a);
cb_a.Label.String = 'T_{1\rho,adiab} (ms)';
cb_a.FontSize     = 9.5;

for k = 1:5
    ax_na = nexttile(tl_m, k + 5);
    imagesc(ax_na, maps_nonadiab(:, :, k), [0 80]);
    axis(ax_na, 'image', 'off'); colormap(ax_na, turbo);
    title(ax_na, sprintf('Non-Adiab d = %d ms', delays_ms(k)), 'FontSize', 9.5);
end
cb_na = colorbar(ax_na);
cb_na.Label.String = 'T_{1\rho} (ms)';
cb_na.FontSize     = 9.5;

title(tl_m, 'Part 5: Reconstructed 3P T_{1\rho} Maps Across Recovery Delays (Scans 1-10)', ...
    'FontSize', 12, 'FontWeight', 'bold');
exportgraphics(fig_m, fullfile(figDir, 'part5_recovery_delay_maps_all10scans.png'), 'Resolution', 180);
close(fig_m);

save(fullfile(resDir, 'part5_results.mat'), 'delays_ms', 'nMyo', ...
    'mean_adiab_3p', 'std_adiab_3p', 'mean_nonadiab_3p', 'std_nonadiab_3p', 'T_part5_myo');
