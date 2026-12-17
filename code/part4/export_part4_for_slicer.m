%% Export Part 4 baseline frames (tau_SL = 0 ms) to NIfTI for 3D Slicer
% Rescale Philips multi-frame DICOMs via loadPhillipsDicom before NIfTI export
% so private per-frame rescale slopes are preserved.
clear; clc;

repoRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
dataDir  = fullfile(repoRoot, 'data', 'part4');
outDir   = fullfile(repoRoot, 'masks', 'slicer_part4');
if ~exist(outDir, 'dir'), mkdir(outDir); end
addpath(fullfile(repoRoot, 'code', 'common'));

scan_files = {'IM_0023', 'IM_0038', 'IM_0056'};

for s = 1:numel(scan_files)
    [img, info] = loadPhillipsDicom(fullfile(dataDir, scan_files{s}));
    px = double(info.full_dicom_info.PerFrameFunctionalGroupsSequence.Item_1.PixelMeasuresSequence.Item_1.PixelSpacing(:))';

    % Frame 4 (tau_SL = 0 ms) provides the clearest myocardium-to-blood boundary
    out_nii = fullfile(outDir, sprintf('slice%d_%s_dyn4_tau0.nii', s, scan_files{s}));
    niftiwrite(single(img(:,:,4)), out_nii);

    ni = niftiinfo(out_nii);
    ni.PixelDimensions = [px(1), px(2)];
    ni.SpaceUnits = 'Millimeter';
    niftiwrite(single(img(:,:,4)), out_nii, ni);

    fprintf('Exported %s (PixelSpacing = [%.2f, %.2f] mm)\n', out_nii, px(1), px(2));
end
