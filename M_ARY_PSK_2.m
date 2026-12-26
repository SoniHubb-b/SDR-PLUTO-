clc;
clear;
close all;
% Parameters
M = 8;                  % PSK order (4, 8, 16, ...)
SPS = 8;
Fs = 1e6;
SNR = 20;
% Barker sequence
pilot = [1 1 1 1 1 -1 -1 1 1 -1 1 -1 1];
% Information symbols
msg = randi([0 M-1], 1, 100);
% M-ary PSK modulation
data = pskmod(msg, M, pi/M);
% Combine pilot and information
frame = [pilot data];
% Generate transmitted signal
txSignal = repelem(frame, SPS);
% Calculate frame size
frame_size = length(txSignal);
% Introduce random shift
random_index = randi([1, frame_size]);
received_data = [txSignal(random_index:frame_size) ...
    txSignal(1:random_index-1)];
% Add AWGN noise
received_data = awgn(received_data, SNR, 'measured');
% Call synchronization function
[synced_frame, start_index] = FS_PSK(received_data, SPS, Fs, pilot);
% Plot signals (real part)
figure;
subplot(3,1,1);
plot(real(txSignal));
title('Transmitted M-PSK Signal');
xlabel('Samples'); ylabel('Amplitude'); grid on;
subplot(3,1,2);
plot(real(received_data));
title('Received M-PSK Signal with AWGN');
xlabel('Samples'); ylabel('Amplitude'); grid on;
subplot(3,1,3);
plot(real(synced_frame));
title('Synchronized M-PSK Signal');
xlabel('Samples'); ylabel('Amplitude'); grid on;
% Constellation of information only
idx = length(pilot)*SPS + SPS/2 : SPS : frame_size;
figure;
plot(real(synced_frame(idx)), imag(synced_frame(idx)), 'b.');
title('Constellation after Frame Synchronization');
xlabel('I'); ylabel('Q'); grid on; axis equal;

% Synchronization Function
function [synced_frame, start_index] = FS_PSK(rx, SPS, Fs, pilot)
N = length(rx);
pilot_samples = repelem(pilot, SPS);
L = length(pilot_samples);
rx_extended = [rx rx(1:L-1)];
% Calculate correlation
correlation = zeros(1,N);
for i = 1:N
    correlation(i) = sum(rx_extended(i:i+L-1) .* pilot_samples);
end
% Find maximum correlation
[~, start_index] = max(abs(correlation));
% Synchronize frame
synced_frame = circshift(rx, -(start_index-1));
% Calculate delay
delay = (start_index-1)/Fs;
fprintf('Start index = %d\n', start_index);
fprintf('Time delay = %f seconds\n', delay);
% Plot correlation
figure;
stem(abs(correlation));
title('Pilot Correlation under AWGN');
xlabel('Sample Index'); ylabel('|Correlation|'); grid on;
end