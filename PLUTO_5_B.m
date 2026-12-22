
clc;
clear;
close all;

% OBJECTIVE 5(b): IMPLEMENTATION USING TWO SDRs

%% 1. PARAMETERS

Fs  = 1e6;
SPS = 8;
fc  = 2.4e9;

txRadioID = 'usb:0';       % Transmitter Pluto
rxRadioID = 'usb:1';       % Receiver Pluto

pilot = [1 1 1 1 1 -1 -1 1 1 -1 1 -1 1];
bits  = randi([0 1],1,100);
data  = 2*bits - 1;

frame = [pilot data];

% Generate BPSK waveform
txSignal = 0.7*repelem(frame,SPS);
txSignal = complex(txSignal(:),0);

frameLen = length(txSignal);

%% 2. CONFIGURE TRANSMITTER SDR

txPluto = sdrtx('Pluto', ...
    'RadioID',txRadioID, ...
    'CenterFrequency',fc, ...
    'BasebandSampleRate',Fs, ...
    'Gain',-10);

%% 3. CONFIGURE RECEIVER SDR

rxPluto = sdrrx('Pluto', ...
    'RadioID',rxRadioID, ...
    'CenterFrequency',fc, ...
    'BasebandSampleRate',Fs, ...
    'SamplesPerFrame',10*frameLen, ...
    'GainSource','Manual', ...
    'Gain',30, ...
    'OutputDataType','double');

%% 4. TRANSMISSION AND RECEPTION

disp('Starting SDR transmission...');

transmitRepeat(txPluto,txSignal);

pause(2);

receivedWaveform = rxPluto();

disp('Signal received successfully.');

%% 5. FRAME SYNCHRONIZATION, CFO CORRECTION
%    AND CHANNEL EQUALIZATION

[synced,corrected,equalized,estimated_CFO, ...
    startIndex,h] = FS_CFO_CE( ...
    receivedWaveform,pilot,SPS,Fs,frameLen);

fprintf('\n----- RECEIVER RESULTS -----\n');

fprintf('Detected frame start index: %d\n',startIndex);

fprintf('Estimated CFO: %.2f Hz\n',estimated_CFO);

fprintf('Channel magnitude: %.4f\n',abs(h));

fprintf('Channel phase: %.2f degrees\n',angle(h)*180/pi);

%% 6. BER CALCULATION

pilotLength = length(pilot)*SPS;

infoIndices = pilotLength + SPS/2 : SPS : ...
    pilotLength + (length(bits)-1)*SPS + SPS/2;

receivedSymbols = equalized(infoIndices);

detectedBits = real(receivedSymbols) >= 0;

errors = sum(bits ~= detectedBits);

BER = errors/length(bits);

fprintf('\n----- BER PERFORMANCE -----\n');

fprintf('Total transmitted bits: %d\n',length(bits));

fprintf('Bit errors: %d\n',errors);

fprintf('BER: %.6f\n',BER);

%% 7. TIME DOMAIN WAVEFORMS

figure;

subplot(4,1,1);

plot(real(txSignal(1:frameLen)));

title('Transmitted BPSK Signal');

ylabel('Amplitude');

grid on;


subplot(4,1,2);

plot(real(synced(1:frameLen)));

title('After Frame Synchronization');

ylabel('Amplitude');

grid on;


subplot(4,1,3);

plot(real(corrected(1:frameLen)));

title('After CFO Correction');

ylabel('Amplitude');

grid on;


subplot(4,1,4);

plot(real(equalized(1:frameLen)));

title('After Channel Equalization');

xlabel('Samples');

ylabel('Amplitude');

grid on;

%% 8. CONSTELLATION DIAGRAMS

figure;

subplot(1,2,1);

scatter(real(corrected(infoIndices)), ...
    imag(corrected(infoIndices)), ...
    30,'r','filled');

title('Before Equalization');

xlabel('I');

ylabel('Q');

grid on;

axis equal;


subplot(1,2,2);

scatter(real(receivedSymbols), ...
    imag(receivedSymbols), ...
    30,'b','filled');

title('After Equalization');

xlabel('I');

ylabel('Q');

grid on;

axis equal;

%% 9. RELEASE SDR DEVICES

release(txPluto);

release(rxPluto);

disp('Objective 5(b) completed successfully.');


%% 10. FRAME SYNCHRONIZATION, CFO ESTIMATION,
%     CFO CORRECTION AND CHANNEL EQUALIZATION

function [synced,corrected,equalized, ...
    estimated_CFO,startIndex,h] = ...
    FS_CFO_CE(rx,pilot,SPS,Fs,frameLen)

rx = rx(:).';

pilotSignal = repelem(pilot,SPS);

N = length(rx);

L = length(pilotSignal);

if N < frameLen || L > frameLen
    error('Insufficient received samples for frame processing.');
end

%% A. FRAME SYNCHRONIZATION AND COARSE CFO ESTIMATION

fGrid = -100e3:2e3:100e3;

n = 0:N-1;

kMax = N-frameLen+1;

best = -inf;

startIndex = 1;

coarseCFO = 0;

for f = fGrid

    % Compensate candidate CFO
    rxTemp = rx .* exp(-1j*2*pi*f*n/Fs);

    % Matched-filter correlation with pilot
    correlation = abs(conv(rxTemp, ...
        fliplr(conj(pilotSignal)),'valid'));

    [peak,index] = max(correlation(1:kMax));

    if peak > best

        best = peak;

        startIndex = index;

        coarseCFO = f;

    end

end

% Align received frame
synced = circshift(rx,[0,-(startIndex-1)]);

%% B. FINE CFO ESTIMATION USING PILOT

t = (0:N-1)/Fs;

tPilot = (0:L-1)/Fs;

wiped = synced(1:L) .* ...
    exp(-1j*2*pi*coarseCFO*tPilot) .* pilotSignal;

p = polyfit(tPilot,unwrap(angle(wiped)),1);

estimated_CFO = coarseCFO + p(1)/(2*pi);

%% C. CFO REFINEMENT USING BPSK SQUARING

idx = SPS/2:SPS:frameLen;

s = synced(idx) .* ...
    exp(-1j*2*pi*estimated_CFO*t(idx));

q = polyfit(t(idx),unwrap(angle(s.^2))/2,1);

estimated_CFO = estimated_CFO + q(1)/(2*pi);

%% D. CFO CORRECTION

corrected = synced .* ...
    exp(-1j*2*pi*estimated_CFO*t);

%% E. CHANNEL ESTIMATION

h = sum(corrected(1:L).*conj(pilotSignal)) / ...
    sum(abs(pilotSignal).^2);

%% F. CHANNEL EQUALIZATION

equalized = corrected/h;

end
