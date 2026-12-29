% Objective 4(c)(ii): Average SER vs modulation order M (fs, N, SPS constant)
clear; clc; close all;
% Common settings for all four experiments
cfg.useHardware = false;    % false = simulation,  true = two Plutos on RoF
cfg.txID   = 'usb:0';       % transmitter Pluto
cfg.rxID   = 'usb:1';       % receiver Pluto
cfg.fc     = 915e6;         % carrier frequency (Hz)
cfg.fs     = 1e6;           % sampling rate (Hz), constant
cfg.txGain = -20;           % dB (range about -89 to 0)
cfg.rxGain = 30;            % dB (reduce if the receiver clips)
cfg.nIter  = 100;           % iterations per point
cfg.alpha  = 0.5;           % RRC roll-off
cfg.span   = 8;             % RRC span in symbols

% Simulation-only settings
cfg.simSNRdB = 3;           % SNR per sample
cfg.simCFO   = 10;          % leftover carrier offset (Hz)

sps = 8;  N = 500;  L = 31;
Mpsk = [2 4 8 16 32];
Mqam = [4 16 64];

Ppsk = zeros(size(Mpsk));
for k = 1:numel(Mpsk)
    [s, fl] = run_link(cfg, 'PSK', Mpsk(k), sps, N, L);
    Ppsk(k) = max(s, fl);
    fprintf('%2d-PSK: SER = %.3e\n', Mpsk(k), s);
end
Pqam = zeros(size(Mqam));
for k = 1:numel(Mqam)
    [s, fl] = run_link(cfg, 'QAM', Mqam(k), sps, N, L);
    Pqam(k) = max(s, fl);
    fprintf('%2d-QAM: SER = %.3e\n', Mqam(k), s);
end

figure;
semilogy(log2(Mpsk), Ppsk, 'o-', log2(Mqam), Pqam, 's-', 'LineWidth', 1.5);
grid on;
set(gca, 'XTick', 1:6, 'XTickLabel', {'2','4','8','16','32','64'});
xlabel('Modulation order M'); ylabel('Average SER');
legend('M-PSK', 'M-QAM', 'Location', 'southeast');
title(sprintf('SER vs M (SPS = %d, N = %d)', sps, N));

%% ============ Functions (keep at the end of this file) ============
function [avgSER, floorSER] = run_link(cfg, modType, M, sps, N, L)
% RUN_LINK  Average SER over cfg.nIter frames for one parameter setting.
const = make_const(modType, M);

% Fixed pseudo-random BPSK pilot (same at TX and RX)
p = pn_pilot(L);

g     = rrc_taps(cfg.alpha, cfg.span, sps);
guard = 20;                                        % zero symbols
waveLen = (2*L + N + 2*guard)*sps + numel(g) - 1;
rxLen   = max(4096, 2*ceil(1.5*waveLen));          % about 3 frames, even

if cfg.useHardware
    tx = sdrtx('Pluto', 'RadioID', cfg.txID, 'CenterFrequency', cfg.fc, ...
        'BasebandSampleRate', cfg.fs, 'Gain', cfg.txGain);
    rx = sdrrx('Pluto', 'RadioID', cfg.rxID, 'CenterFrequency', cfg.fc, ...
        'BasebandSampleRate', cfg.fs, 'GainSource', 'Manual', ...
        'Gain', cfg.rxGain, 'OutputDataType', 'double', ...
        'SamplesPerFrame', 2^18);
    cleaner = onCleanup(@() close_radios(tx, rx));

    % --- Calibrate the frequency offset between the two Plutos ---
    f0 = 100e3;
    tone = 0.5*exp(1j*2*pi*f0*(0:9999).'/cfg.fs);
    transmitRepeat(tx, tone);
    pause(0.5);
    for k = 1:3, r = rx(); end                     % discard old buffers
    nfft = 2^20;
    R = abs(fftshift(fft(r - mean(r), nfft)));
    f = (-nfft/2:nfft/2-1).' * cfg.fs/nfft;
    R(abs(f - f0) > 60e3) = 0;                     % search near the tone
    [~, i] = max(R);
    offset = f(i) - f0;
    fprintf('  Measured carrier offset: %.1f Hz\n', offset);
    release(tx);
    release(rx);
    rx.CenterFrequency = cfg.fc + offset;
    rx.SamplesPerFrame = rxLen;
end

errors = 0;
for it = 1:cfg.nIter
    % ---------------- Transmitter ----------------
    idx   = randi(M, N, 1);
    frame = [p; const(idx); p];
    x = zeros((numel(frame) + 2*guard)*sps, 1);
    x(guard*sps + (0:numel(frame)-1).'*sps + 1) = frame;
    wave = conv(x, g);
    wave = 0.7*wave/max(abs(wave));

    % ---------------- Channel / radio ----------------
    if cfg.useHardware
        release(tx);
        transmitRepeat(tx, complex(wave));
        pause(0.2);
        for k = 1:3, r = rx(); end                 % discard old buffers
    else
        r = repmat(wave, ceil(rxLen/numel(wave)) + 1, 1);
        r = circshift(r, randi(numel(wave)));
        r = r(1:rxLen);
        n = (0:rxLen-1).';
        r = r .* exp(1j*(2*pi*cfg.simCFO*n/cfg.fs + 2*pi*rand));
        Ps = mean(abs(wave(guard*sps+1:end-guard*sps)).^2);
        Pn = Ps/10^(cfg.simSNRdB/10);
        r = r + sqrt(Pn/2)*(randn(rxLen,1) + 1j*randn(rxLen,1));
    end

    % ---------------- Receiver ----------------
    r = r - mean(r);                               % remove DC offset
    y = conv(r, g);                                % matched filter
    sym = FS_CE_BPSK(y, p, sps, N);

    [~, det] = min(abs(bsxfun(@minus, sym, const.')), [], 2);
    errors = errors + sum(det ~= idx);
end

avgSER   = errors/(N*cfg.nIter);
floorSER = 0.5/(N*cfg.nIter);     % plotting value when no errors occur
end

% =================== Local functions ===================
function p = pn_pilot(L)
% First L chips of a 127-chip m-sequence (x^7 + x^6 + 1), as +1/-1
reg = ones(1,7);
p = zeros(L,1);
for k = 1:L
    p(k) = 2*reg(7) - 1;
    reg = [mod(reg(7)+reg(6), 2), reg(1:6)];
end
end

function const = make_const(modType, M)
% Unit-average-power constellation
if strcmpi(modType, 'PSK')
    const = exp(1j*2*pi*(0:M-1).'/M);
else                              % square QAM (M = 4, 16, 64)
    m = sqrt(M);
    assert(m == round(m), 'QAM needs M = 4, 16, 64, ...');
    a = -(m-1):2:(m-1);
    [I, Q] = meshgrid(a, a);
    const = I(:) + 1j*Q(:);
    const = const/sqrt(mean(abs(const).^2));
end
end

function g = rrc_taps(a, span, sps)
% Root-raised-cosine filter with unit energy
t = (-span*sps/2 : span*sps/2).'/sps;
g = zeros(size(t));
for k = 1:numel(t)
    tk = t(k);
    if abs(tk) < 1e-9
        g(k) = 1 - a + 4*a/pi;
    elseif abs(abs(tk) - 1/(4*a)) < 1e-9
        g(k) = a/sqrt(2)*((1+2/pi)*sin(pi/(4*a)) + (1-2/pi)*cos(pi/(4*a)));
    else
        g(k) = (sin(pi*tk*(1-a)) + 4*a*tk*cos(pi*tk*(1+a))) / ...
               (pi*tk*(1 - (4*a*tk)^2));
    end
end
g = g/norm(g);
end

function close_radios(tx, rx)
release(tx);
release(rx);
end

function [sym, h] = FS_CE_BPSK(y, p, sps, N)
% FS_CE_BPSK  Frame sync (calls FS_BPSK), channel estimation, equalisation.
%   sym : N equalised data symbols
%   h   : complex channel estimate
y = y(:);  p = p(:);  L = numel(p);
startIdx = FS_BPSK(y, p, sps, L+N);

K = 2*L + N;
r = y(startIdx + (0:K-1).'*sps);       % one sample per symbol

h1 = (p.' * r(1:L))     / L;           % estimate from first pilot
h2 = (p.' * r(L+N+1:K)) / L;           % estimate from last pilot

% Residual carrier offset = phase change between the two estimates
w = angle(h2*conj(h1)) / (L+N);        % rad per symbol
r = r .* exp(-1j*w*((0:K-1).' - (L-1)/2));

h   = (p.'*r(1:L) + p.'*r(L+N+1:K)) / (2*L);
sym = r(L+1:L+N) / h;                  % zero-forcing equaliser
end

function startIdx = FS_BPSK(y, p, sps, gap)
% FS_BPSK  Frame synchronisation using a BPSK (+1/-1) pilot.
%   Frame = [pilot | N data symbols | pilot]
%   y   : matched-filtered received samples
%   p   : pilot symbols (+1/-1)
%   sps : samples per symbol
%   gap : L+N, distance in symbols between the two pilots
%   startIdx : sample index of the first pilot symbol
y = y(:);  p = p(:);  L = numel(p);

u = zeros((L-1)*sps+1, 1);   u(1:sps:end) = p;     % upsampled pilot
w = double(u ~= 0);                                % energy window

c = conv(y, flipud(u));          c = c(numel(u):numel(y));
e = conv(abs(y).^2, flipud(w));  e = real(e(numel(u):numel(y)));
e = max(e, 0);

% Use BOTH pilots together, which avoids false locks on the data
g = gap*sps;
metric = (abs(c(1:end-g)) + abs(c(1+g:end))) ./ ...
         (sqrt(L*e(1:end-g)) + sqrt(L*e(1+g:end)) + eps);
[~, startIdx] = max(metric);
end