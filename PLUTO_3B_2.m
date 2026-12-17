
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
received_data = awgn(received_data, SNR);

% Call channel estimation function
[equalized_signal, start_index, h_est] = ...
    FS_CE_BPSK(received_data, SPS, Fs, pilot);

% Display channel values
disp('Actual Channel Attenuation:');
disp(attenuation);

disp('Estimated Channel Attenuation:');
disp(h_est);

% Plot signals
figure;

subplot(3,1,1);
plot(txSignal);
title('Original Transmitted Signal');
xlabel('Samples');
ylabel('Amplitude');
grid on;

subplot(3,1,2);
plot(real(received_data));
title('Received Signal with AWGN');
xlabel('Samples');
ylabel('Amplitude');
grid on;

subplot(3,1,3);
plot(real(equalized_signal));
title('Equalized Signal under AWGN');
xlabel('Samples');
ylabel('Amplitude');
grid on;


% Channel Estimation Function
function [equalized_signal, start_index, h_est] = ...
    FS_CE_BPSK(rx, SPS, Fs, pilot)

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

% Find pilot position
[~, start_index] = max(abs(correlation));

% Synchronize received signal
synced_frame = circshift(rx, -(start_index-1));

% Extract received pilot
received_pilot = synced_frame(1:L);

% Estimate channel attenuation
h_est = sum(received_pilot .* conj(pilot_samples)) / ...
        sum(abs(pilot_samples).^2);

% Equalize received signal
equalized_signal = synced_frame / h_est;

% Calculate delay
delay = (start_index-1)/Fs;

fprintf('Start index = %d\n', start_index);
fprintf('Time delay = %f seconds\n', delay);

end
