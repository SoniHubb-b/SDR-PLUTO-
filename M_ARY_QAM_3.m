clc;
clear;
close all;
% Parameters
M = 16;                 % QAM order (4, 16, 64)
SPS = 8;
Fs = 1e6;
SNR = 25;               % dB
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
% Frame size
frame_size = length(txSignal);
% Channel attenuation
attenuation = rand + 1i*rand;
attenuated_txSignal = attenuation * txSignal;
% Introduce random shift
random_index = randi([1, frame_size]);
received_data = [attenuated_txSignal(random_index:end) ...
    attenuated_txSignal(1:random_index-1)];
% Add AWGN noise
received_data = awgn(received_data, SNR, 'measured');
% Call channel estimation function
[synced_frame, equalized_signal, start_index, h_est] = ...
    FS_CE_QAM(received_data, SPS, Fs, pilot);
% Display channel values
disp('Actual Channel Attenuation:');
disp(attenuation);
disp('Estimated Channel Attenuation:');
disp(h_est);
% Extract only information samples
pilot_length = length(pilot);
info_sync = synced_frame(pilot_length*SPS+1:SPS:end);
info_equalized = equalized_signal(pilot_length*SPS+1:SPS:end);
% Symbol error rate
msg_hat = qamdemod(info_equalized, M, 'UnitAveragePower', true);
fprintf('SER = %g\n', mean(msg_hat ~= msg));
% Ideal constellation points
ideal = qammod(0:M-1, M, 'UnitAveragePower', true);
% Plot constellation diagrams
figure;
subplot(1,2,1);
scatter(real(info_sync), imag(info_sync), 30, 'b', 'filled');
title('After Frame Synchronization');
xlabel('In-phase');
ylabel('Quadrature');
grid on;
axis equal;
xlim([-2 2]);
ylim([-2 2]);
subplot(1,2,2);
scatter(real(info_equalized), imag(info_equalized), 30, 'r', 'filled');
hold on;
plot(real(ideal), imag(ideal), 'kx', 'MarkerSize', 12, 'LineWidth', 2);
title('After Channel Estimation and Equalization');
xlabel('In-phase');
ylabel('Quadrature');
grid on;
axis equal;
xlim([-2 2]);
ylim([-2 2]);

% Channel Estimation Function
function [synced_frame, equalized_signal, start_index, h_est] = ...
    FS_CE_QAM(rx, SPS, Fs, pilot)
N = length(rx);
pilot_samples = repelem(pilot, SPS);
L = length(pilot_samples);
rx_extended = [rx rx(1:L-1)];
% Calculate correlation
correlation = zeros(1,N);
for i = 1:N
    received_part = rx_extended(i:i+L-1);
    correlation(i) = abs(sum(conj(pilot_samples) .* received_part));
end
% Find pilot position
[~, start_index] = max(correlation);
% Synchronize received signal
synced_frame = circshift(rx, -(start_index-1));
% Estimate channel attenuation
h_est = sum(synced_frame(1:L) .* conj(pilot_samples)) / ...
    sum(abs(pilot_samples).^2);
% Equalization
equalized_signal = synced_frame / h_est;
% Calculate delay
delay = (start_index-1)/Fs;
fprintf('Start index = %d\n', start_index);
fprintf('Time delay = %f seconds\n', delay);
end