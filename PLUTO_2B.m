clc;
clear;
close all;

%% STEP 1: Define parameters
N = 1000;           % Number of bits
M = 2;              % BPSK modulation order
fc = 2.4e9;         % Carrier frequency = 2.4 GHz
fs = 1e6;           % Sampling frequency = 1 MHz
sps = 8;            % Samples per symbol
SNR = 2;           % Signal-to-noise ratio in dB

%% STEP 2: Generate 1000 random bits
txBits = randi([0 1], N, 1);

%% STEP 3: BPSK modulation
txSymbols = pskmod(txBits, M, 0, 'bin');

%% STEP 4: Upsample the modulated signal
txSignal = repelem(txSymbols, sps);

%% STEP 5: Simulate AWGN channel
rxSignal = awgn(txSignal, SNR);

%% STEP 6: Downsample the received signal
rxDownsampled = downsample(rxSignal, sps);

%% STEP 7: BPSK demodulation
rxBits = pskdemod(rxDownsampled, M, 0, 'bin');

%% STEP 8: Calculate Bit Error Rate (BER)
[numberOfErrors, BER] = biterr(txBits, rxBits);

fprintf('Number of bit errors = %d\n', numberOfErrors);
fprintf('Bit Error Rate (BER) = %f\n', BER);

%% STEP 9: Time domain visualization
% Display first 10 bits (10 x 8 = 80 samples)

numSamples = 10 * sps;

txFirst10 = txSignal(1:numSamples);
rxFirst10 = rxSignal(1:numSamples);

% Transmitted signal time scope
txTimeScope = timescope( ...
    'NumInputPorts', 2, ...
    'SampleRate', fs, ...
    'TimeSpan', numSamples/fs, ...
    'Title', 'Transmitted BPSK Signal - First 10 Bits', ...
    'ChannelNames', {'Real Component','Imaginary Component'});

txTimeScope(real(txFirst10), imag(txFirst10));

% Received signal time scope
rxTimeScope = timescope( ...
    'NumInputPorts', 2, ...
    'SampleRate', fs, ...
    'TimeSpan', numSamples/fs, ...
    'Title', 'Received BPSK Signal - First 10 Bits', ...
    'ChannelNames', {'Real Component','Imaginary Component'});

rxTimeScope(real(rxFirst10), imag(rxFirst10));

%% STEP 10: Scatterplot of downsampled received signal
figure;
scatterplot(rxDownsampled);
title('Scatterplot of Downsampled Received BPSK Signal');
grid on;

%% STEP 11: Frequency domain analysis
% Transmitted signal spectrum
txSpectrum = spectrumAnalyzer( ...
    'SampleRate', fs, ...
    'Title', 'Transmitted BPSK Signal Spectrum');

txSpectrum(txSignal);

% Received signal spectrum
rxSpectrum = spectrumAnalyzer( ...
    'SampleRate', fs, ...
    'Title', 'Received BPSK Signal Spectrum');

rxSpectrum(rxSignal);

%% STEP 12: Display final results
disp('BPSK AWGN Simulation Completed');
disp(['Total transmitted bits: ', num2str(N)]);
disp(['Total received bits: ', num2str(length(rxBits))]);
disp(['SNR: ', num2str(SNR), ' dB']);
disp(['BER: ', num2str(BER)]);