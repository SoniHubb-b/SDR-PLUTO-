clc; clear; close all;

% PARAMETERS
Fs = 1e6;  SPS = 8;  Fc = 866e6;
pilot = [1 1 1 1 1 -1 -1 1 1 -1 1 -1 1];   % Barker pilot
bits  = randi([0 1],1,100);                % information bits
frame = [pilot 2*bits-1];

% TRANSMITTED SIGNAL
txSignal = kron(frame, ones(1,SPS));
txWave = complex([zeros(1,2000) 0.5*txSignal zeros(1,2000)]).';

% TWO SDRs: first transmits, second receives
tx = sdrtx('Pluto','RadioID','usb:0','CenterFrequency',Fc, ...
    'BasebandSampleRate',Fs,'Gain',-10);
rx = sdrrx('Pluto','RadioID','usb:1','CenterFrequency',Fc, ...
    'BasebandSampleRate',Fs,'SamplesPerFrame',40000, ...
    'GainSource','Manual','Gain',30,'OutputDataType','double');

tx(complex(zeros(size(txWave))));          % set up TX (silence)
for k = 1:8, rx(); end                     % start RX, flush old data
tx(txWave);                                % transmit frame ONCE

received = [];
for k = 1:20
    received = [received; rx()];
end
release(tx); release(rx);
received = received.' - mean(received);    % row vector, remove DC

% COARSE CFO CORRECTION (two radios have different oscillators)
N = length(received);
S = fftshift(fft(received.^2));            % squaring removes BPSK data
[~,k] = max(abs(S));
coarseCFO = (k-1-N/2)*Fs/N/2;
rxCoarse = received .* exp(-1j*2*pi*coarseCFO*(0:N-1)/Fs);

% SYNCHRONIZATION, FINE CFO AND CHANNEL CORRECTION
[equalized, fineCFO] = FS_CFO_CE(rxCoarse,pilot,length(frame),SPS,Fs);

% Remove small leftover phase drift
idx = SPS/2 : SPS : length(equalized);
p = polyfit(idx, unwrap(angle(equalized(idx).^2))/2, 1);
equalized = equalized .* exp(-1j*polyval(p, 1:length(equalized)));

% RESULTS
infoIndices = length(pilot)*SPS + SPS/2 : SPS : length(frame)*SPS;
disp('Estimated CFO (Hz):'); disp(coarseCFO + fineCFO);
disp('BER:'); disp(mean((real(equalized(infoIndices)) > 0) ~= bits));

figure;
subplot(1,2,1);
scatter(real(received(infoIndices)),imag(received(infoIndices)),50,'r','filled');
title('Before Frame Synchronization');
xlabel('In-phase (I)'); ylabel('Quadrature (Q)'); grid on; axis square;

subplot(1,2,2);
scatter(real(equalized(infoIndices)),imag(equalized(infoIndices)),50,'b','filled');
title('After Frame Synchronization');
xlabel('In-phase (I)'); ylabel('Quadrature (Q)'); grid on; axis square;

% FUNCTION (same as Objective 6a)
function [equalized, estimated_CFO] = FS_CFO_CE(rx,pilot,frameLen,SPS,Fs)
pilotSignal = kron(pilot, ones(1,SPS));
L = length(pilotSignal);

% Frame synchronization
correlation = abs(conv(rx, fliplr(pilotSignal)));
[~,peak] = max(correlation);
synced = rx(peak-L+1 : peak-L+frameLen*SPS);

% CFO estimation
idx = SPS/2 : SPS : L;
phase = unwrap(angle(synced(idx).*pilot));
p = polyfit((idx-1)/Fs, phase, 1);
estimated_CFO = p(1)/(2*pi);

% CFO correction
t = (0:length(synced)-1)/Fs;
corrected = synced .* exp(-1j*2*pi*estimated_CFO*t);

% Channel estimation and equalization
h = sum(corrected(1:L).*pilotSignal) / L;
equalized = corrected / h;
end