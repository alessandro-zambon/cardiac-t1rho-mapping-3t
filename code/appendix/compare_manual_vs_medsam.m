%% Compare Manual 3D Slicer vs. MedSAM Myocardial Masks (Parts 3 & 4)
clear; clc; close all;

repoRoot  = fileparts(fileparts(fileparts(mfilename('fullpath'))));
dataDir   = fullfile(repoRoot, 'data');
resDir    = fullfile(repoRoot, 'results');
figDir    = fullfile(repoRoot, 'figures', 'appendix');
medsamDir = fullfile(repoRoot, 'masks', 'medsam');
if ~exist(resDir, 'dir'), mkdir(resDir); end
if ~exist(figDir, 'dir'), mkdir(figDir); end
addpath(fullfile(repoRoot, 'code', 'common'));

p3 = load(fullfile(resDir, 'part3_results.mat'), 'T1rho_maps', 'myo_masks');
p4 = load(fullfile(resDir, 'part4_results.mat'), 'T1rho_maps', 'myo_masks');

cfg = struct( ...
    'Part',      {'Part 3 (B-SL)', 'Part 4 (Adiab.)'}, ...
    'Folder',    {'part3',         'part4'}, ...
    'Scans',     {{'IM_0029','IM_0041','IM_0059'}, {'IM_0023','IM_0038','IM_0056'}}, ...
    'MedFolder', {'medsam_3',      'medsam_4'}, ...
    'MedFiles',  {{'slice1_IM_0029_pred_myo_2box.png','slice2_IM_0041_pred_myo_2box.png','slice3_IM_0059_pred_myo_2box.png'}, ...
                  {'slice1_IM_0023_pred_myo_2box.png','slice2_IM_0038_pred_myo_2box.png','slice3_IM_0056_pred_myo_2box.png'}}, ...
    'TslMs',     {[35, 20, 10, 0], [180, 120, 60, 0]}, ...
    'UpperLim',  {300,             600}, ...
    'DispMax',   {80,              350}, ...
    'Maps',      {p3.T1rho_maps,   p4.T1rho_maps}, ...
    'ManMasks',  {p3.myo_masks,    p4.myo_masks});

nRows = 6;
PartName      = cell(nRows, 1);
SliceIdx      = zeros(nRows, 1);
ScanID        = cell(nRows, 1);
Dice_Native   = zeros(nRows, 1);
Dice_Transp   = zeros(nRows, 1);
IoU_Native    = zeros(nRows, 1);
Man_NTotal    = zeros(nRows, 1);
Man_NValid    = zeros(nRows, 1);
Man_Mean_ms   = zeros(nRows, 1);
Man_SD_ms     = zeros(nRows, 1);
Man_CoV_pct   = zeros(nRows, 1);
Med_NTotal    = zeros(nRows, 1);
Med_NValid    = zeros(nRows, 1);
Med_Mean_ms   = zeros(nRows, 1);
Med_SD_ms     = zeros(nRows, 1);
Med_CoV_pct   = zeros(nRows, 1);

anat_all = cell(2, 3);
maps_all = cell(2, 3);
man_all  = cell(2, 3);
med_all  = cell(2, 3);

r = 0;
for p_i = 1:2
    for s = 1:3
        r = r + 1;
        scan_name = cfg(p_i).Scans{s};
        [img, ~]  = loadPhillipsDicom(fullfile(dataDir, cfg(p_i).Folder, scan_name));
        anat      = img(:,:,4);
        t_map     = cfg(p_i).Maps{s};
        m_man     = logical(cfg(p_i).ManMasks{s});

        raw_png = imread(fullfile(medsamDir, cfg(p_i).MedFolder, cfg(p_i).MedFiles{s}));
        if ndims(raw_png) == 3
            raw_png = raw_png(:,:,1);
        end
        m_med = logical(raw_png > 0);
        if ~isequal(size(m_med), size(m_man))
            error('Dimension mismatch on %s.', cfg(p_i).MedFiles{s});
        end

        dsc_nat = 2 * nnz(m_man & m_med)  / max(nnz(m_man) + nnz(m_med), 1);
        dsc_trn = 2 * nnz(m_man & m_med') / max(nnz(m_man) + nnz(m_med), 1);
        if dsc_nat < 0.10 && dsc_trn > dsc_nat
            error('Orientation mismatch on %s (dsc_nat=%.3f, dsc_trn=%.3f).', scan_name, dsc_nat, dsc_trn);
        end
        iou_nat = nnz(m_man & m_med) / max(nnz(m_man | m_med), 1);

        % Fit any MedSAM pixels that fell outside the initial foreground threshold
        nan_inside = m_med & isnan(t_map);
        if any(nan_inside(:))
            [t_patch, ~] = fit_t1rho_map(img, cfg(p_i).TslMs, '3p', nan_inside);
            t_map(nan_inside) = t_patch(nan_inside);
        end

        ulim     = cfg(p_i).UpperLim;
        vals_man = t_map(m_man);
        vals_man = vals_man(~isnan(vals_man) & vals_man > 0 & vals_man < ulim);
        vals_med = t_map(m_med);
        vals_med = vals_med(~isnan(vals_med) & vals_med > 0 & vals_med < ulim);

        PartName{r}    = cfg(p_i).Part;
        SliceIdx(r)    = s;
        ScanID{r}      = scan_name;
        Dice_Native(r) = dsc_nat;
        Dice_Transp(r) = dsc_trn;
        IoU_Native(r)  = iou_nat;

        Man_NTotal(r)  = nnz(m_man);
        Man_NValid(r)  = numel(vals_man);
        Man_Mean_ms(r) = mean(vals_man);
        Man_SD_ms(r)   = std(vals_man);
        Man_CoV_pct(r) = 100 * Man_SD_ms(r) / Man_Mean_ms(r);

        Med_NTotal(r)  = nnz(m_med);
        Med_NValid(r)  = numel(vals_med);
        Med_Mean_ms(r) = mean(vals_med);
        Med_SD_ms(r)   = std(vals_med);
        Med_CoV_pct(r) = 100 * Med_SD_ms(r) / Med_Mean_ms(r);

        anat_all{p_i, s} = anat;
        maps_all{p_i, s} = t_map;
        man_all{p_i, s}  = m_man;
        med_all{p_i, s}  = m_med;
    end
end

T_cmp = table(PartName, SliceIdx, ScanID, Dice_Native, Dice_Transp, IoU_Native, ...
    Man_NTotal, Man_NValid, Man_Mean_ms, Man_SD_ms, Man_CoV_pct, ...
    Med_NTotal, Med_NValid, Med_Mean_ms, Med_SD_ms, Med_CoV_pct);
disp('Manual 3D Slicer vs. MedSAM (2-box) Comparison');
disp(T_cmp);
writetable(T_cmp, fullfile(resDir, 'medsam_vs_manual_metrics.csv'));

for p_i = 1:2
    idx = (p_i - 1)*3 + (1:3);
    gm_man  = mean(Man_Mean_ms(idx));
    rsd_man = std(Man_Mean_ms(idx));
    rcv_man = 100 * rsd_man / gm_man;
    gm_med  = mean(Med_Mean_ms(idx));
    rsd_med = std(Med_Mean_ms(idx));
    rcv_med = 100 * rsd_med / gm_med;
    fprintf('%s | Manual: %.2f ms (Rep SD=%.2f ms, CoV=%.2f%%) | MedSAM: %.2f ms (Rep SD=%.2f ms, CoV=%.2f%%)\n', ...
        cfg(p_i).Part, gm_man, rsd_man, rcv_man, gm_med, rsd_med, rcv_med);
end

% Parametric map overlay (Part 3 top, Part 4 bottom)
fig1 = figure('Visible', 'off', 'Position', [100 100 1200 720]);
tl1  = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for p_i = 1:2
    for s = 1:3
        r = (p_i - 1)*3 + s;
        ax = nexttile(tl1, r);
        imagesc(ax, maps_all{p_i, s}, [0, cfg(p_i).DispMax]);
        axis(ax, 'image', 'off'); colormap(ax, turbo); hold(ax, 'on');

        B_man = bwboundaries(man_all{p_i, s});
        for b = 1:numel(B_man)
            plot(ax, B_man{b}(:,2), B_man{b}(:,1), 'w-', 'LineWidth', 1.4);
        end
        B_med = bwboundaries(med_all{p_i, s});
        for b = 1:numel(B_med)
            plot(ax, B_med{b}(:,2), B_med{b}(:,1), 'c-', 'LineWidth', 1.2);
        end

        title(ax, sprintf('%s S%d (DSC=%.2f)\nMan: %.1f ms | MedSAM: %.1f ms', ...
            cfg(p_i).Part, s, Dice_Native(r), Man_Mean_ms(r), Med_Mean_ms(r)), 'FontSize', 9.5);
    end
    cb = colorbar(ax);
    cb.Label.String = 'T_{1\rho} (ms)';
    cb.FontSize = 9.5;
end
title(tl1, 'Manual 3D Slicer (White) vs. MedSAM (Cyan) Contours on Parametric Maps', ...
    'FontSize', 12, 'FontWeight', 'bold');
exportgraphics(fig1, fullfile(figDir, 'appendix_medsam_vs_manual.png'), 'Resolution', 180);
close(fig1);

% Zoomed anatomical comparison around the left ventricle
fig2 = figure('Visible', 'off', 'Position', [100 100 1200 720]);
tl2  = tiledlayout(2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

for p_i = 1:2
    for s = 1:3
        r = (p_i - 1)*3 + s;
        ax = nexttile(tl2, r);
        anat = anat_all{p_i, s};
        imagesc(ax, anat, [0, prctile(anat(:), 99)]);
        axis(ax, 'image', 'off'); colormap(ax, gray); hold(ax, 'on');

        [yy, xx] = find(man_all{p_i, s} | med_all{p_i, s});
        xlim(ax, [max(1, min(xx)-15), min(size(anat,2), max(xx)+15)]);
        ylim(ax, [max(1, min(yy)-15), min(size(anat,1), max(yy)+15)]);

        B_man = bwboundaries(man_all{p_i, s});
        for b = 1:numel(B_man)
            plot(ax, B_man{b}(:,2), B_man{b}(:,1), 'r-', 'LineWidth', 1.4);
        end
        B_med = bwboundaries(med_all{p_i, s});
        for b = 1:numel(B_med)
            plot(ax, B_med{b}(:,2), B_med{b}(:,1), 'c-', 'LineWidth', 1.3);
        end

        title(ax, sprintf('%s S%d (%s)\nMan: %d px | MedSAM: %d px | DSC=%.2f', ...
            cfg(p_i).Part, s, ScanID{r}, Man_NTotal(r), Med_NTotal(r), Dice_Native(r)), ...
            'FontSize', 9.5, 'Interpreter', 'none');
    end
end
title(tl2, 'Zoomed Anatomical Comparison: Manual 3D Slicer (Red) vs. MedSAM (Cyan)', ...
    'FontSize', 12, 'FontWeight', 'bold');
exportgraphics(fig2, fullfile(figDir, 'appendix_medsam_anatomical_overlay.png'), 'Resolution', 180);
close(fig2);
