clc; clear; close all;

% PARAMETERS
Fs = 1e6;  SPS = 8;  Fc = 866e6;
pilot = [1 1 1 1 1 -1 -1 1 1 -1 1 -1 1];   % Barker pilot
bits  = randi([0 1],1,100);                % information bits
frame = [pilot 2*bits-1];

% TRANSMITTED SIGNAL
txSignal = kron(frame, ones(1,SPS));
txWave = complex([zeros(1,2000) 0.5*txSignal zeros(1,2000)]).';

% SDR (PLUTO)
tx = sdrtx('Pluto','CenterFrequency',Fc,'BasebandSampleRate',Fs,'Gain',-10);
rx = sdrrx('Pluto','CenterFrequency',Fc,'BasebandSampleRate',Fs, ...
    'SamplesPerFrame',40000,'GainSource','Manual','Gain',30, ...
    'OutputDataType','double');

tx(complex(zeros(size(txWave))));          % set up TX (silence)
for k = 1:8, rx(); end                     % start RX, flush old data
tx(txWave);                                % transmit frame ONCE

received = [];
for k = 1:20
    received = [received; rx()];
end
release(tx); release(rx);
received = received.' - mean(received);    % row vector, remove DC

% SYNCHRONIZATION, CFO AND CHANNEL CORRECTION
[equalized, estimated_CFO] = FS_CFO_CE(received,pilot,length(frame),SPS,Fs);
disp('Estimated CFO:'); disp(estimated_CFO);

% CONSTELLATION (information only)
infoIndices = length(pilot)*SPS + SPS/2 : SPS : length(frame)*SPS;

figure;
subplot(1,2,1);
scatter(real(received(infoIndices)),imag(received(infoIndices)),50,'r','filled');
title('Before Frame Synchronization');
xlabel('In-phase (I)'); ylabel('Quadrature (Q)'); grid on; axis square;

subplot(1,2,2);
scatter(real(equalized(infoIndices)),imag(equalized(infoIndices)),50,'b','filled');
title('After Frame Synchronization');
xlabel('In-phase (I)'); ylabel('Quadrature (Q)'); grid on; axis square;

% FUNCTION
function [equalized, estimated_CFO] = FS_CFO_CE(rx,pilot,frameLen,SPS,Fs)
pilotSignal = kron(pilot, ones(1,SPS));
L = length(pilotSignal);

% Frame synchronization
correlation = abs(conv(rx, fliplr(pilotSignal)));
[~,peak] = max(correlation);
synced = rx(peak-L+1 : peak-L+frameLen*SPS);

% CFO estimation (symbol centres of pilot)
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