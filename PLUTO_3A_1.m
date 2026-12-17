clc;
clear;
close all;

% Parameters
SPS = 8;
Fs = 1e6;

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

% Introduce unknown shift (as given in question)
frame_size = length(txSignal);

random_index = randi([1, frame_size]);

received_data = [];

received_data = [received_data txSignal(random_index:frame_size) ...
                 txSignal(1:random_index-1)];

% Call synchronization function
[synced_frame, start_index] = FS_BPSK(received_data, SPS, Fs, pilot);

% Plot all three signals
figure;

subplot(3,1,1);
plot(txSignal, 'b', 'LineWidth', 1.2);
title('Transmitted BPSK Signal');
xlabel('Samples');
ylabel('Amplitude');
grid on;
ylim([-1.5 1.5]);

subplot(3,1,2);
plot(received_data, 'r', 'LineWidth', 1.2);
title('Shifted BPSK Signal (Before Synchronization)');
xlabel('Samples');
ylabel('Amplitude');
grid on;
ylim([-1.5 1.5]);

subplot(3,1,3);
plot(synced_frame, 'g', 'LineWidth', 1.2);
title('Synchronized BPSK Signal (After Synchronization)');
xlabel('Samples');
ylabel('Amplitude');
grid on;
ylim([-1.5 1.5]);

%function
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

% Plot correlation
figure;
stem(correlation);
title('Pilot Correlation');
xlabel('Sample Index');
ylabel('Correlation');

end
