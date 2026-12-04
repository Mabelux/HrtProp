% RUN_HRTPROP_EXAMPLE  How to analyse any Hartmann pattern with HrtProp_FD2026.
%
% Copy this script, set the sensor parameters and the file names, and run it.
% Accepted formats: .SPE (Princeton Instruments) and .txt (camera software
% export, with or without header). Square images are expected.
%
% M. Ruiz Lopez, 2026.

clear; close all;
thisdir = fileparts(mfilename('fullpath'));
addpath(thisdir); addpath(fullfile(thisdir, 'HaPro'));

% ---------------- sensor parameters (change for your sensor) ----------------
P = struct();
P.pixel_um = 13.5;      % camera pixel size [um]
P.pitch_um = 150;       % pitch of the Hartmann plate [um]
P.l_um     = 45e3;      % distance Hartmann plate - camera [um]
P.wl_nm    = 13.5;      % wavelength [nm] (only used to express results in waves)

hartFile = 'my_hartmanngram.SPE';     % measured Hartmann pattern
refFile  = '';                        % reference pattern ('' = no reference)

% ---------------- case A: collimated or weakly divergent beam ----------------
% With a reference pattern (any divergence), the sensor aberrations are divided
% out ('calibrated'). Without it, use refmode = 'none'.
% P.refmode = 'calibrated';           % needs refFile
% P.refmode = 'none';                 % carrier estimated from the pattern itself

% ---------------- case B: strongly divergent, obscured / segmented beam ----------------
% (settings used for the Schwarzschild objective in the paper)
P.refmode   = 'none';
P.mask_mode = 'modulation';  % pupil = pixels where both side lobes are modulated
P.mod_frac  = 0.3;           % threshold, fraction of the 99.5th percentile
P.unwrap    = false;         % use when the carrier phase stays within +-pi
P.R_theta   = 0.20;          % Zernike unit circle fixed in angle: R = 0.20 x d'
P.do_cos    = false;         % skip the cos_s2p integration (comparison only)

% ---------------- run ----------------
R = HrtProp_FD2026(hartFile, refFile, P);

% ---------------- results ----------------
fprintf('\nDistance focus - Hartmann plate from the magnification: %.2f mm\n', R.info.d_from_m_mm);
fprintf('Unit-circle radius at the plate: %.3f mm\n', R.info.R_plate_mm);
fprintf('Zernike coefficients (OSA/ANSI-normalised, nm):\n');
for j = 1:numel(R.names)
    fprintf('  %-20s %9.2f\n', R.names{j}, 1e3 * R.c_modal(j));
end
% Note: without a reference, defocus and 0-deg astigmatism are absorbed by the
% carrier and tip/tilt are undefined (see README).

figure('Color', 'w');
subplot(1,2,1); imagesc(R.I .* R.mask); axis image; colorbar; title('Intensity');
subplot(1,2,2); imagesc(R.W_modal, 'AlphaData', ~isnan(R.W_modal)); axis image; colorbar;
title('Wavefront, modal fit (nm)');
