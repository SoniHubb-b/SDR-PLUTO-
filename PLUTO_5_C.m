
clc;
clear;
close all;

%% 1. Simulation Parameters
Nbits = 1000;
SPS = 8;
SNRdB = 0:2:20;
numFrames = 100;

rolloff = 0.25;
span = 8;

%% 2. Barker Pilot Sequence
pilot = [1 1 1 1 1 -1 -1 1 1 -1 1 -1 1];

%% 3. Pulse Shaping Filters

% Rectangular pulse
rectPulse = ones(1,SPS)/sqrt(SPS);

% Root Raised Cosine pulse
rrcPulse = rcosdesign(rolloff,span,SPS,'sqrt');

% Matched filters
rectMF = conj(fliplr(rectPulse));
rrcMF = conj(fliplr(rrcPulse));

%% 4. BER Initialization
BER_rect = zeros(size(SNRdB));
BER_rrc = zeros(size(SNRdB));

%% 5. Main Simulation
for s = 1:length(SNRdB)

    errorsRect = 0;
    errorsRRC = 0;
    totalBits = 0;

    % Convert Eb/N0 from dB to linear scale
    EbN0 = 10^(SNRdB(s)/10);

    % Noise power per complex sample
    N0 = 1/EbN0;

    for k = 1:numFrames

        %% Generate Random BPSK Data
        bits = randi([0 1],1,Nbits);
        dataSymbols = 2*bits - 1;

        %% Add Barker Pilot and Guard Symbols
        guard = zeros(1,span);
        txFrame = [pilot guard dataSymbols];

        %% Upsampling
        upsampled = upsample(txFrame,SPS);

        %% RECTANGULAR PULSE SHAPING

        txRect = conv(upsampled,rectPulse);

        % Add complex AWGN
        noiseRect = sqrt(N0/2) * ...
            (randn(size(txRect)) + 1j*randn(size(txRect)));

        rxRect = txRect + noiseRect;

        % Matched filtering
        rxRectMF = conv(rxRect,rectMF);

        % Correct symbol sampling positions
        rectDelay = length(rectPulse)-1;

        sampleRect = length(rectPulse) + ...
            (0:length(txFrame)-1)*SPS;

        rxRectSymbols = rxRectMF(sampleRect);

        % Pilot-based channel estimation
        pilotRect = rxRectSymbols(1:length(pilot));

        hRect = mean(pilotRect .* conj(pilot));

        % Extract and equalize received data
        dataStart = length(pilot)+length(guard)+1;

        rxDataRect = rxRectSymbols(dataStart:end)/hRect;

        % BPSK detection
        detectedRect = real(rxDataRect) > 0;

        % Calculate errors
        errorsRect = errorsRect + sum(detectedRect ~= bits);

        %% ROOT RAISED COSINE PULSE SHAPING

        txRRC = conv(upsampled,rrcPulse);

        % Add complex AWGN
        noiseRRC = sqrt(N0/2) * ...
            (randn(size(txRRC)) + 1j*randn(size(txRRC)));

        rxRRC = txRRC + noiseRRC;

        % Matched filtering
        rxRRCMF = conv(rxRRC,rrcMF);

        % Correct symbol sampling positions
        rrcDelay = length(rrcPulse)-1;

        sampleRRC = length(rrcPulse) + ...
            (0:length(txFrame)-1)*SPS;

        rxRRCSymbols = rxRRCMF(sampleRRC);

        % Pilot-based channel estimation
        pilotRRC = rxRRCSymbols(1:length(pilot));

        hRRC = mean(pilotRRC .* conj(pilot));

        % Extract and equalize received data
        rxDataRRC = rxRRCSymbols(dataStart:end)/hRRC;

        % BPSK detection
        detectedRRC = real(rxDataRRC) > 0;

        % Calculate errors
        errorsRRC = errorsRRC + sum(detectedRRC ~= bits);

        totalBits = totalBits + Nbits;

    end

    %% Calculate BER
    BER_rect(s) = errorsRect/totalBits;
    BER_rrc(s) = errorsRRC/totalBits;

end

%% 6. Display Results
disp('       SNR(dB)       Rectangular BER       RRC BER');

disp([SNRdB' BER_rect' BER_rrc']);

%% 7. Rectangular Pulse BER Plot

figure;

plotFloor = 1/(Nbits*numFrames);

semilogy(SNRdB,max(BER_rect,plotFloor), ...
    'ro-','LineWidth',1.5,'MarkerSize',7);

grid on;
xlabel('SNR (dB)');
ylabel('Bit Error Rate');
title('BPSK BER with Rectangular Pulse Shaping');

xlim([0 20]);
xticks(0:2:20);

%% 8. RRC Pulse BER Plot

figure;

semilogy(SNRdB,max(BER_rrc,plotFloor), ...
    'bo-','LineWidth',1.5,'MarkerSize',7);

grid on;
xlabel('SNR (dB)');
ylabel('Bit Error Rate');
title('BPSK BER with Root Raised Cosine Pulse Shaping');

xlim([0 20]);
xticks(0:2:20);
