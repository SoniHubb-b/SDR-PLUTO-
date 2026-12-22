clc;
clear;
close all;

% =====================================
% PARAMETERS
% =====================================

Fs = 1e6;
SPS = 8;
SNR = 30;
CFO_Hz = 500;

% Barker pilot
pilot = [1 1 1 1 1 -1 -1 1 1 -1 1 -1 1];

% Information bits
bits = [1 0 1 1 0 0 1 0 1 1];

% BPSK modulation
data = 2*bits - 1;

% Combine pilot and data
frame = [pilot data];

% =====================================
% TRANSMITTED SIGNAL
% =====================================

txSignal = zeros(1,length(frame)*SPS);

for i = 1:length(frame)
    txSignal((i-1)*SPS+1:i*SPS) = frame(i);
end

N = length(txSignal);

% =====================================
% CHANNEL EFFECTS
% =====================================

% Random channel gain and phase
amplitude = 0.5 + 0.5*rand();
phase = 2*pi*rand();

h = amplitude*exp(1j*phase);

% Apply channel
receivedWaveform = h*txSignal;

% Introduce CFO
t = (0:N-1)/Fs;

receivedWaveform = receivedWaveform .* ...
    exp(1j*2*pi*CFO_Hz*t);

% Add noise
receivedWaveform = awgn(receivedWaveform,SNR,'measured');

% Random circular shift
randomIndex = randi([1,N]);

receivedWaveform = [receivedWaveform(randomIndex:end), ...
                    receivedWaveform(1:randomIndex-1)];

% =====================================
% CALL FUNCTION
% =====================================

[synced, corrected, equalized, estimated_CFO] = ...
    FS_CFO_CE(receivedWaveform,pilot,SPS,Fs);

% =====================================
% DISPLAY RESULTS
% =====================================

disp('Actual CFO:');
disp(CFO_Hz);

disp('Estimated CFO:');
disp(estimated_CFO);

disp('CFO estimation error:');
disp(abs(CFO_Hz-estimated_CFO));

% =====================================
% SIGNAL PLOTS
% =====================================

figure;

subplot(4,1,1);
plot(txSignal);
title('Original Transmitted Signal');
xlabel('Samples');
ylabel('Amplitude');
grid on;

subplot(4,1,2);
plot(real(synced));
title('After Frame Synchronization');
xlabel('Samples');
ylabel('Amplitude');
grid on;

subplot(4,1,3);
plot(real(corrected));
title('After CFO Correction');
xlabel('Samples');
ylabel('Amplitude');
grid on;

subplot(4,1,4);
plot(real(equalized));
title('After Channel Equalization');
xlabel('Samples');
ylabel('Amplitude');
grid on;

% =====================================
% CONSTELLATION DIAGRAMS
% =====================================

pilotLength = length(pilot)*SPS;

infoIndices = pilotLength + SPS/2 : SPS : ...
              pilotLength + (length(bits)-1)*SPS + SPS/2;

figure;

subplot(1,2,1);
scatter(real(corrected(infoIndices)), ...
        imag(corrected(infoIndices)),50,'r','filled');
title('Before Equalization');
xlabel('In-phase (I)');
ylabel('Quadrature (Q)');
grid on;
axis square;

subplot(1,2,2);
scatter(real(equalized(infoIndices)), ...
        imag(equalized(infoIndices)),50,'b','filled');
title('After Equalization');
xlabel('In-phase (I)');
ylabel('Quadrature (Q)');
grid on;
axis square;


% =================================================
% FUNCTION: FS_CFO_CE
% =================================================

function [synced, corrected, equalized, estimated_CFO] = ...
    FS_CFO_CE(rx,pilot,SPS,Fs)

% =====================================
% PART 1: FRAME SYNCHRONIZATION
% =====================================

% Generate oversampled pilot
pilotSignal = zeros(1,length(pilot)*SPS);

for i = 1:length(pilot)
    pilotSignal((i-1)*SPS+1:i*SPS) = pilot(i);
end

N = length(rx);
L = length(pilotSignal);

% Correlation
correlation = zeros(1,N);

for k = 1:N

    indices = mod((k-1)+(0:L-1),N)+1;

    segment = rx(indices);

    correlation(k) = abs(sum(conj(pilotSignal).*segment));

end

% Find pilot position
[~,startIndex] = max(correlation);

% Synchronize signal
synced = circshift(rx,[0,-(startIndex-1)]);

% =====================================
% PART 2: CFO ESTIMATION
% =====================================

% Extract received pilot
receivedPilot = synced(1:L);

% Remove known BPSK pilot symbols
pilotWiped = receivedPilot .* conj(pilotSignal);

% Time vector for pilot
tPilot = (0:L-1)/Fs;

% Extract phase
phase = unwrap(angle(pilotWiped));

% Find phase slope
p = polyfit(tPilot,phase,1);

% Calculate CFO
estimated_CFO = p(1)/(2*pi);

% =====================================
% PART 3: CFO CORRECTION
% =====================================

% Time vector for entire signal
tFull = (0:N-1)/Fs;

corrected = synced .* ...
    exp(-1j*2*pi*estimated_CFO*tFull);

% =====================================
% PART 4: CHANNEL ESTIMATION
% =====================================

% Extract corrected pilot
receivedPilot = corrected(1:L);

% Estimate channel coefficient
estimatedChannel = sum(receivedPilot .* ...
                       conj(pilotSignal)) / ...
                       sum(abs(pilotSignal).^2);

% =====================================
% PART 5: EQUALIZATION
% =====================================

equalized = corrected / estimatedChannel;

end