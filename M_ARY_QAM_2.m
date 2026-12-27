clc;
clear;
close all;
% Parameters
M = 16;                 % QAM order (4, 16, 64)
SPS = 8;
SNR = 25;               % dB (use 25 for clean clusters)
% Barker sequence
pilot = [1 1 1 1 1 -1 -1 1 1 -1 1 -1 1];
% Information symbols
msg = randi([0 M-1], 1, 500);
% M-ary QAM modulation
data = qammod(msg, M, 'UnitAveragePower', true);
% Combine pilot and information
frame = [pilot data];
% Generate transmitted signal
txSignal = repelem(frame, SPS);
% Calculate frame size
frame_size = length(txSignal);
% Introduce channel attenuation
attenuation = rand + 1i*rand;
attenuated_txSignal = attenuation * txSignal;
% Introduce random shift
random_index = randi([1, frame_size]);
received_data = [attenuated_txSignal(random_index:end) ...
    attenuated_txSignal(1:random_index-1)];
% Add AWGN noise
received_data = awgn(received_data, SNR, 'measured');
% Call channel estimation function
[equalized_signal, synced_frame, start_index, h_est] = ...
    FS_CE_QAM(received_data, SPS, pilot);
% Display channel values
disp('Actual Channel Attenuation:');
disp(attenuation);
disp('Estimated Channel Attenuation:');
disp(h_est);
% Information symbol centres only
idx = length(pilot)*SPS + SPS/2 : SPS : frame_size;
% Demodulation and symbol error rate
msg_hat = qamdemod(equalized_signal(idx), M, 'UnitAveragePower', true);
fprintf('SER = %g\n', mean(msg_hat ~= msg));
% Plot signals (real part)
figure;
subplot(3,1,1);
plot(real(txSignal));
title('Original Transmitted Signal');
grid on;
subplot(3,1,2);
plot(real(received_data));
title('Received Signal with Channel Effect');
grid on;
subplot(3,1,3);
plot(real(equalized_signal));
title('Equalized Signal');
grid on;
% Constellation diagrams
figure;
subplot(1,2,1);
plot(real(synced_frame(idx)), imag(synced_frame(idx)), 'r.', 'MarkerSize', 10);
title('After Frame Synchronization');
xlabel('I'); ylabel('Q'); grid on; axis equal;
subplot(1,2,2);
plot(real(equalized_signal(idx)), imag(equalized_signal(idx)), 'b.', 'MarkerSize', 10);
title('After Equalization');
xlabel('I'); ylabel('Q'); grid on; axis equal;

% Channel Estimation Function
function [equalized_signal, synced_frame, start_index, h_est] = ...
    FS_CE_QAM(rx, SPS, pilot)
N = length(rx);
pilot_samples = repelem(pilot, SPS);
L = length(pilot_samples);
rx_extended = [rx rx(1:L-1)];
% Calculate correlation
correlation = zeros(1,N);
for i = 1:N
    correlation(i) = sum(rx_extended(i:i+L-1) .* pilot_samples);
end
% Find pilot position
[~, start_index] = max(abs(correlation));
% Synchronize received signal
synced_frame = circshift(rx, -(start_index-1));
% Estimate channel
h_est = sum(synced_frame(1:L) .* pilot_samples) / sum(pilot_samples.^2);
% Equalize
equalized_signal = synced_frame / h_est;
end