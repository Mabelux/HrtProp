function R = HrtProp_FD2026(hartFile, refFile, P)
% HRTPROP_FD2026  Fourier-demodulation wavefront analysis of a Hartmanngram.
%
%   R = HrtProp_FD2026(hartFile, refFile)
%   R = HrtProp_FD2026(hartFile, refFile, P)
%
% New version of HrtProp (HrtProp190526.m / HrtProp_NoToolbox.m are NOT
% modified).  Changes with respect to HrtProp190526.m:
%   1. Function with file names as inputs (no uigetfile, no hard-coded paths).
%   2. Carrier frequencies estimated with sub-bin precision (3-point log-
%      parabola) separately in x and y, for the measurement AND the reference.
%      The lobe is centred with the integer shift of the MEASURED peak (so the
%      spectral window always contains it) and the phase is then referred to
%      the REFERENCE carrier, so defocus and astigmatism (anisotropic
%      magnification) are kept relative to the reference grid.
%   3. Global carrier phase removed before unwrapping (needed for obscured /
%      annular pupils; only changes tip/tilt).
%   4. Pupil mask from the demodulated intensity (threshold + erosion by one
%      spot pitch) instead of a fixed ellipse at 60 % of the array. All
%      bright regions are kept (sectors between vanes); the modal fit uses
%      only the measured pupil points, no gap filling is needed for it.
%   5. Zernike coefficients from a DIRECT MODAL FIT of the analytic Zernike
%      gradients to the slopes (Noll-normalised basis), no integration.
%      The cos_s2p integration is still computed, for comparison only.
%   6. Slope calibration: dW/dx = phi * p_c * pixel / (2*pi*l), with p_c the
%      spot pitch of the carrier used; detector coordinates are converted to
%      plate coordinates with the magnification of the measurement, so the
%      pupil radius and the coefficients refer to the Hartmann plate.
%   7. Reference modes (P.refmode):
%      'none'       carrier from the measurement itself (no reference at all;
%                   defocus not measured; sensor aberrations not removed)
%      'carrier'    only the reference carrier frequencies are used
%      'calibrated' (default) the demodulated reference is divided out:
%                   removes the aberrations of the sensor itself. The
%                   reference may have any divergence.
%
% Inputs
%   hartFile : Hartmanngram (.txt with header, as written by the camera
%              software, or .SPE)
%   refFile  : reference Hartmanngram (same format). Use '' to analyse
%              without reference (carrier from the measurement itself; then
%              defocus and x/y-anisotropic astigmatism are NOT measured).
%   P        : optional struct with fields (defaults in brackets)
%              pixel_um [7.4], pitch_um [250], l_um [199953], wl_nm [13.5],
%              mask_frac [0.15], erode_pitch [1], verbose [true],
%              refmode ['calibrated'], R_mm [] (circumscribed), do_cos [true],
%              min_blob [0.05], mask_mode ['intensity'|'modulation'],
%              mod_frac [0.3], unwrap [true], R_theta [] (rad)
%
%   Options added 2026-11-16 for the Schwarzschild (three-sector) patterns:
%     mask_mode 'modulation'  pupil = pixels where BOTH side lobes are
%                  modulated (|bx|,|by| > mod_frac * 99.5th percentile);
%                  excludes the diffuse light between the sectors, which the
%                  intensity mask keeps
%     unwrap false  use the wrapped carrier phase directly (valid when the
%                  phase stays well inside (-pi, pi], as for the
%                  Schwarzschild data, where unwrapping across the gaps
%                  between sectors introduces spurious 2*pi jumps)
%     R_theta       Zernike unit circle fixed in ANGLE as seen from the focus:
%                  R_plate = R_theta * d_meas (d_meas from the magnification,
%                  m = 1 + l/d). Pixels outside are dropped. Makes the
%                  coefficients of different focus-plate distances comparable.
%
% Output struct R (units: um unless the name says otherwise)
%   I        intensity (central lobe, normalised), mask, hart (input)
%   sx, sy   slopes dW/dx, dW/dy at the Hartmann plate [rad]
%   names, nm, c_modal   Zernike list and direct-modal-fit coefficients [um]
%   c_cos    coefficients from cos_s2p integration + Zernike fit [um]
%   W_modal  wavefront from the modal coefficients, no piston/tilt/defocus [nm]
%   W_cos    cos_s2p wavefront, no piston/tilt/defocus [nm]
%   info     carriers, magnifications, pupil centre/radius, etc.
%
% Needs (HaPro/): CosBell.m, unwrapc.m, cos_s2p.m, ZernikeCalc.m, readSPE.m,
%                 bwconncomp_fast.m
%
% M. Ruiz Lopez / assistant, 2026-11-05 (segmented-pupil options 2026-11-16).

if nargin < 2, refFile = ''; end
if nargin < 3, P = struct(); end
P = setdef(P, 'pixel_um', 7.4);
P = setdef(P, 'pitch_um', 250);
P = setdef(P, 'l_um', 199.953e3);
P = setdef(P, 'wl_nm', 13.5);
P = setdef(P, 'mask_frac', 0.15);
P = setdef(P, 'erode_pitch', 1);
P = setdef(P, 'verbose', true);
P = setdef(P, 'refmode', 'calibrated');   % 'calibrated' | 'carrier' | 'none'
P = setdef(P, 'R_mm', []);                % Zernike unit-circle radius at the plate [mm]
P = setdef(P, 'do_cos', true);            % also compute the cos_s2p integration
P = setdef(P, 'min_blob', 0.05);          % keep bright regions >= this fraction of the largest
P = setdef(P, 'mask_mode', 'intensity');  % 'intensity' | 'modulation'
P = setdef(P, 'mod_frac', 0.3);
P = setdef(P, 'unwrap', true);
P = setdef(P, 'R_theta', []);
                                          % (all sectors of an obscured pupil are kept)
say = @(varargin) P.verbose && fprintf(varargin{:});

thisdir = fileparts(mfilename('fullpath'));
addpath(fullfile(thisdir, 'HaPro'));

% ---------------- 1. read ----------------
say('Reading %s ...', hartFile); t0 = tic;
hf = read_hartmann(hartFile);
say(' %dx%d (%.1f s)\n', size(hf,1), size(hf,2), toc(t0));
[Ny, Nx] = size(hf);
assert(Nx == Ny, 'Square images expected.');
N = Nx; c0 = N/2 + 1;                      % zero-frequency index after fftshift
hart = hf;
hf = hf / max(hf(:));

% ---------------- 2. carriers ----------------
HF = fftshift(fft2(hf));
[kx, qx] = carrier(abs(HF), c0, 1);
[ky, qy] = carrier(abs(HF), c0, 2);
haveRef = ~isempty(refFile) && ~strcmpi(P.refmode, 'none');
if ~haveRef, P.refmode = 'none'; end
if haveRef
    say('Reading reference %s ...', refFile); t0 = tic;
    hr = read_hartmann(refFile);
    assert(isequal(size(hr), size(hf)), 'Reference and Hartmanngram must have the same size.');
    say(' (%.1f s)\n', toc(t0));
    HR = abs(fftshift(fft2(hr / max(hr(:)))));
    [~, rx] = carrier(HR, c0, 1);
    [~, ry] = carrier(HR, c0, 2);
else
    rx = qx; ry = qy;                      % self-reference
end
pref_px = N / mean([rx ry]);               % spot pitch of the carrier used [px]
m_ref   = pref_px * P.pixel_um / P.pitch_um;    % detector/plate magnification (reference)
m_meas  = (N / mean([qx qy])) * P.pixel_um / P.pitch_um;   % idem, measurement
% (detector -> plate coordinates of the MEASUREMENT always use m_meas: a
%  detector pixel x_d belongs to the hole at x_p = x_d / m_meas)
say('Carriers [bins]: meas x %.3f y %.3f | ref x %.3f y %.3f\n', qx, qy, rx, ry);
say('Spot pitch: meas %.2f px, ref %.2f px; m_meas = %.4f, m_ref = %.4f\n', ...
    N/mean([qx qy]), pref_px, m_meas, m_ref);

% ---------------- 3. demodulation ----------------
q  = mean([qx qy]);
CB = CosBell(N, N, q/8, q/9);              % same window as HrtProp190526
I  = abs(ifft2(ifftshift(HF .* CB)));
I  = I / max(I(:));
bx = ifft2(ifftshift(circshift(HF, [0, -kx]) .* CB));
by = ifft2(ifftshift(circshift(HF, [-ky, 0]) .* CB));
X  = 0:N-1;
bx = bx .* exp(1i*2*pi*(kx - rx) * X  / N);     % refer phase to reference carrier
by = by .* exp(1i*2*pi*(ky - ry) * X.' / N);

% ---------------- 4. pupil mask ----------------
if strcmpi(P.mask_mode, 'modulation')
    ax_ = abs(bx); ay_ = abs(by);
    mask = ax_ > P.mod_frac * pctl(ax_, 99.5) & ay_ > P.mod_frac * pctl(ay_, 99.5);
    clear ax_ ay_
else
    mask = I > P.mask_frac;
end
mask = keep_blobs(mask, P.min_blob);
rer  = round(P.erode_pitch * N / q);       % erosion radius = one spot pitch
if rer > 0, mask = erode_disk(mask, rer); end
say('Mask: %d px (%.1f %% of frame), erosion %d px\n', nnz(mask), 100*nnz(mask)/numel(mask), rer);

[yy, xx] = ndgrid(1:N, 1:N);
cy = mean(yy(mask)); cx = mean(xx(mask));
d_meas_um = P.l_um / (m_meas - 1);        % focus-plate distance (collimated-beam calibration of m)
if ~isempty(P.R_theta)
    Rd_theta = P.R_theta * d_meas_um * m_meas / P.pixel_um;   % [px, detector]
    mask = mask & hypot(xx - cx, yy - cy) <= Rd_theta;
    say('Unit circle fixed in angle: %.3f rad -> %.3f mm at the plate (d = %.2f mm)\n', ...
        P.R_theta, P.R_theta * d_meas_um / 1e3, d_meas_um / 1e3);
end

% ---------------- 4b. instrument calibration with the reference ----------------
% The reference is demodulated with the same carriers; its complex side-lobe
% fields are resampled at the detector positions of the SAME holes in the
% measurement (scale m_ref/m_meas about the pupil centre) and divided out.
% This removes the aberrations of the sensor itself (grid non-orthogonality,
% x/y pitch difference, ...). The reference divergence does not need to
% match the measurement: its own defocus only changes the (unused) defocus.
if strcmpi(P.refmode, 'calibrated')
    HRc = fftshift(fft2(hr / max(hr(:))));
    [kxr, ~] = carrier(abs(HRc), c0, 1);
    [kyr, ~] = carrier(abs(HRc), c0, 2);
    brx = ifft2(ifftshift(circshift(HRc, [0, -kxr]) .* CB)) .* exp(1i*2*pi*(kxr - rx) * X  / N);
    bry = ifft2(ifftshift(circshift(HRc, [-kyr, 0]) .* CB)) .* exp(1i*2*pi*(kyr - ry) * X.' / N);
    sc = m_ref / m_meas;
    Xr = cx + (xx - cx) * sc;  Yr = cy + (yy - cy) * sc;
    bx = bx .* conj(interp2(brx, Xr, Yr, 'linear', 0));
    by = by .* conj(interp2(bry, Xr, Yr, 'linear', 0));
    clear brx bry HRc Xr Yr
end

% ---------------- 5. phase -> slopes ----------------
bx = bx * exp(-1i*angle(sum(bx(mask))));   % remove global carrier phase
by = by * exp(-1i*angle(sum(by(mask))));
if P.unwrap
    phx = unwrapc(angle(bx) .* mask);
    phy = unwrapc(angle(by) .* mask);
else
    phx = angle(bx) .* mask;
    phy = angle(by) .* mask;
    say('No unwrapping; max |phase| in pupil: %.2f rad (x), %.2f rad (y)\n', ...
        max(abs(phx(mask))), max(abs(phy(mask))));
end
cal = pref_px * P.pixel_um / (2*pi*P.l_um);    % rad of carrier -> rad of slope
sx = cal * phx .* mask;
sy = cal * phy .* mask;

% ---------------- 6. Zernike basis on the pupil ----------------
if ~isempty(P.R_theta)
    Rd = Rd_theta;
elseif isempty(P.R_mm)
    Rd = max(hypot(xx(mask) - cx, yy(mask) - cy));  % circumscribed circle [px, detector]
else
    Rd = P.R_mm * 1e3 * m_meas / P.pixel_um;        % given radius at the plate
end
uc = [cy cx Rd];
nm = [1 1; 1 -1; 2 0; 2 2; 2 -2; 3 1; 3 -1; 3 3; 3 -3; 4 0; 4 2; 4 -2].';
names = {'Tilt X','Tilt Y','Defocus','Astig. 0 deg','Astig. 45 deg','Coma X','Coma Y', ...
         'Trefoil X','Trefoil Y','Spherical','Sec. astig. 0 deg','Sec. astig. 45 deg'};
nZ = size(nm, 2);
idx = find(mask);
G = zeros(2*numel(idx), nZ);
Zs = zeros(N, N, nZ);
for j = 1:nZ
    Zj = ZernikeCalc(nm(:,j), 1, ones(N), 'NOLL', 0, uc);
    Zs(:,:,j) = Zj;
    [gx, gy] = gradient(Zj);                % per detector pixel
    G(:, j) = [gx(idx); gy(idx)] / P.pixel_um;
end

% ---------------- 7. direct modal fit ----------------
% slopes are dW/dx_plate; dW/dx_detector = slope / m_meas
c_modal = G \ ([sx(idx); sy(idx)] / m_meas);          % [um]
W_modal = zeros(N);
for j = 4:nZ, W_modal = W_modal + c_modal(j) * Zs(:,:,j); end   % no P/T/D
W_modal = 1e3 * W_modal; W_modal(~mask) = NaN;              % [nm]

% ---------------- 8. cos_s2p integration (comparison) ----------------
if P.do_cos
    say('cos_s2p integration ...'); t0 = tic;
    W_int = cos_s2p(sx / m_meas * P.pixel_um, sy / m_meas * P.pixel_um);   % [um]
    say(' (%.1f s)\n', toc(t0));
    Zr = reshape(Zs, [], nZ);
    cc = [ones(numel(idx),1) Zr(idx,:)] \ W_int(idx);      % piston + 12 modes
    clear Zr
    c_cos = cc(2:end);
    W_cos = W_int - cc(1);
    for j = 1:3, W_cos = W_cos - cc(j+1) * Zs(:,:,j); end        % remove P/T/D
    W_cos = 1e3 * W_cos; W_cos(~mask) = NaN;                    % [nm]
else
    c_cos = NaN(nZ, 1); W_cos = NaN(N);
end

% ---------------- output ----------------
R.hart = hart; R.I = I; R.mask = mask; R.sx = sx; R.sy = sy;
R.names = names; R.nm = nm; R.c_modal = c_modal; R.c_cos = c_cos;
R.W_modal = W_modal; R.W_cos = W_cos;
R.rms_modal_nm = std(W_modal(mask)); R.pv_modal_nm = max(W_modal(mask)) - min(W_modal(mask));
R.rms_cos_nm   = std(W_cos(mask), 'omitnan');   R.pv_cos_nm   = max(W_cos(mask), [], 'omitnan') - min(W_cos(mask), [], 'omitnan');
R.info = struct('qx', qx, 'qy', qy, 'rx', rx, 'ry', ry, 'kx', kx, 'ky', ky, ...
    'pref_px', pref_px, 'm_ref', m_ref, 'm_meas', m_meas, 'centre_px', [cx cy], ...
    'R_px', Rd, 'R_plate_mm', Rd * P.pixel_um / m_meas / 1e3, 'haveRef', haveRef, ...
    'refmode', P.refmode, 'd_from_m_mm', d_meas_um / 1e3, ...
    'P', P, 'hartFile', hartFile, 'refFile', refFile);
if haveRef
    % distance source - plate from the magnification relative to the reference
    % (reference source distance d_ref from m_ref = 1 + l/d_ref)
    d_ref  = P.l_um / (m_ref - 1);
    d_meas = P.l_um / (m_meas - 1);
    R.info.d_ref_mm = d_ref / 1e3; R.info.d_meas_mm = d_meas / 1e3;
end
say('Modal fit: RMS (no P/T/D) %.2f nm, PV %.2f nm\n', R.rms_modal_nm, R.pv_modal_nm);
end

% ======================================================================
function P = setdef(P, f, v)
if ~isfield(P, f) || isempty(P.(f)), P.(f) = v; end
end

function A = read_hartmann(f)
[~, ~, e] = fileparts(f);
if strcmpi(e, '.spe')
    A = double(readSPE(f)); return
end
fid = fopen(f, 'r'); assert(fid > 0, 'Cannot open %s', f);
cleaner = onCleanup(@() fclose(fid));
nh = 0; ncol = 0;
while true
    l = fgetl(fid);
    if ~ischar(l), error('No numeric data found in %s', f); end
    v = sscanf(l, '%f');
    if numel(v) > 100 && numel(regexp(strtrim(l), '[^0-9eE\.\s\+\-]', 'once')) == 0
        ncol = numel(v); break
    end
    nh = nh + 1;
end
rest = fscanf(fid, '%f');
A = reshape([v; rest], ncol, []).';
end

function [k, q] = carrier(A, c0, dim)
% first-order lobe on the positive frequency axis: integer peak k and
% sub-bin position q (log-parabola), both relative to the zero frequency
if dim == 1, p = A(c0, :); else, p = A(:, c0).'; end
p(1:c0+15) = 0;
[~, i] = max(p);
y = log(p(i-1:i+1));
q = (i - c0) + 0.5*(y(1) - y(3)) / (y(1) - 2*y(2) + y(3));
k = i - c0;
end

function v = pctl(a, p)
% p-th percentile without the Statistics Toolbox
a = sort(a(:)); v = a(max(1, min(numel(a), round(p/100 * numel(a)))));
end

function m = keep_blobs(m, frac)
% keep every connected region whose area is at least frac times the largest
% one (removes isolated noise, keeps all sectors of a pupil with vanes);
% uses HaPro/bwconncomp_fast.m (no toolbox)
cc = bwconncomp_fast(m);
if cc.NumObjects <= 1, return, end
n = cellfun(@numel, cc.PixelIdxList);
m = false(size(m));
for k = find(n >= frac * max(n)), m(cc.PixelIdxList{k}) = true; end
end

function m = erode_disk(m, r)
% binary erosion with a disk of radius r (FFT convolution, no toolbox)
[Ny, Nx] = size(m);
[u, v] = meshgrid(-r:r); k = double(hypot(u, v) <= r);
K = zeros(Ny, Nx); K(1:2*r+1, 1:2*r+1) = k;
K = circshift(K, [-r, -r]);
s = real(ifft2(fft2(double(m)) .* fft2(K)));
m = s > sum(k(:)) - 0.5;
end
