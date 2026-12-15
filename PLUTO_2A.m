
clc;
clear;
close all;

%% 1. PARAMETERS
N = 1000;                  % Number of bits
M = 2;                     % BPSK modulation order
Fs = 1e6;                  % Sampling frequency
Fc = 2.4e9;                % Carrier frequency
sps = 8;                   % Samples per symbol
phaseoffset = 0;

%% 2. GENERATE 1000 RANDOM BITS
txBits = randi([0 1], N, 1);

figure;
stem(txBits(1:20),'filled');
title('Original Digital Signal');
xlabel('Bit Number');
ylabel('Amplitude');
grid on;

%% 3. BPSK MODULATION
txSymbols = pskmod(txBits, M, phaseoffset, 'bin');

% Upsampling
txSignal = repelem(txSymbols, sps);
%% 4. PLUTO SDR TRANSMITTER
tx = sdrtx('Pluto', ...
    'RadioID','usb:0', ...
    'CenterFrequency',Fc, ...
    'BasebandSampleRate',Fs, ...
    'Gain',-10);

%% 5. PLUTO SDR RECEIVER
frameLength = 8192;

% Pad signal to frame length
txSignal = [txSignal; ...
    zeros(frameLength-length(txSignal),1)];

rx = sdrrx('Pluto', ...
    'RadioID','usb:0', ...
    'CenterFrequency',Fc, ...
    'BasebandSampleRate',Fs, ...
    'SamplesPerFrame',frameLength, ...
    'OutputDataType','double', ...
    'GainSource','Manual', ...
    'Gain',30);

%% 6. TRANSMIT SIGNAL
transmitRepeat(tx, txSignal);

disp('Signal transmission started');

pause(1);


% Capture received signal
rxSignal = rx();

disp('Signal reception completed');

%% 8. STOP TRANSMISSION
release(tx);

%% 9. TIME DOMAIN ANALYSIS
% First 10 bits = 10 symbols
L = 10*sps;

t = (0:L-1)/Fs;

figure;

subplot(2,2,1);
plot(t,real(txSignal(1:L)),'LineWidth',1.2);
title('Transmitted Signal - Real (I)');
xlabel('Time (seconds)');
ylabel('Amplitude');
grid on;

subplot(2,2,2);
plot(t,imag(txSignal(1:L)),'LineWidth',1.2);
title('Transmitted Signal - Imaginary (Q)');
xlabel('Time (seconds)');
ylabel('Amplitude');
grid on;

subplot(2,2,3);
plot(t,real(rxSignal(1:L)),'LineWidth',1.2);
title('Received Signal - Real (I)');
xlabel('Time (seconds)');
ylabel('Amplitude');
grid on;

subplot(2,2,4);
plot(t,imag(rxSignal(1:L)),'LineWidth',1.2);
title('Received Signal - Imaginary (Q)');
xlabel('Time (seconds)');
ylabel('Amplitude');
grid on;

scatterplot(txSymbols);
title('BPSK Constellation Diagram');
grid on;

%% 10. FREQUENCY DOMAIN ANALYSIS
figure;

subplot(2,1,1);
pwelch(txSignal,[],[],[],Fs,'centered');
title('Transmitted BPSK Signal Spectrum');

subplot(2,1,2);
pwelch(rxSignal,[],[],[],Fs,'centered');
title('Received BPSK Signal Spectrum');

%% 11. RELEASE RECEIVER
release(rx);

disp('BPSK SDR Experiment Completed');
