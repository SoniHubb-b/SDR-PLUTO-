
clc;
clear;
close all;

% Parameters
SPS = 8;
Fs = 1e6;
SNR = 10;

% Barker sequence
pilot = [1 1 1 1 1 -1 -1 1 1 -1 1 -1 1];

% Information bits
bits = [1 0 1 1 0 0 1 0 1 1];

% BPSK modulation
data = 2*bits - 1;

% Combine pilot and information
frame = [pilot data];

% Generate transmitted signal
txSignal = repelem(frame, SPS);

% Frame size
frame_size = length(txSignal);

% Introduce random shift
random_index = randi([1, frame_size]);

received_data = [txSignal(random_index:end) ...
                 txSignal(1:random_index-1)];

% Synchronization without AWGN
[synced_clean, start_index] = FS_BPSK(received_data, SPS, Fs, pilot);

% Synchronization with AWGN
received_noisy = awgn(complex(received_data), SNR);

[synced_noisy, start_index2] = FS_BPSK(received_noisy, SPS, Fs, pilot);

% Extract only information samples
pilot_length = length(pilot);

info_clean = synced_clean(pilot_length*SPS+1:SPS:end);

info_noisy = synced_noisy(pilot_length*SPS+1:SPS:end);

% Plot constellation diagrams
figure;

subplot(1,2,1);
plot(real(info_clean), imag(info_clean), 'bo', 'MarkerSize', 8);
title('Constellation Without AWGN');
xlabel('In-phase');
ylabel('Quadrature');
grid on;
axis equal;

subplot(1,2,2);
plot(real(info_noisy), imag(info_noisy), 'ro', 'MarkerSize', 8);
title('Constellation With AWGN');
xlabel('In-phase');
ylabel('Quadrature');
grid on;
axis equal;


% Synchronization Function
function [synced_frame, start_index] = FS_BPSK(rx, SPS, Fs, pilot)

N = length(rx);

% Generate pilot waveform
pilot_samples = repelem(pilot, SPS);

L = length(pilot_samples);

% Extend received signal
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

end
