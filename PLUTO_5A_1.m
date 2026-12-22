
clc;
clear;
close all;

% =====================================
% PART 1: PARAMETERS
% =====================================

Fs = 1e6;          % Sampling frequency
SNR = 30;           % Signal to Noise Ratio
CFO_Hz = 500;       % Actual frequency offset
SPS = 8;            % Samples per symbol

% Information bits
bits = [1 0 1 1 0 0 1 0 1 1];

% BPSK modulation
txSymbols = 2*bits - 1;

% Generate transmitted signal
txSignal = repelem(txSymbols, SPS);

% =====================================
% PART 2: CHANNEL EFFECTS
% =====================================

% Random circular shift
shift = randi(length(txSignal))-1;
received = circshift(txSignal, shift);

% Random channel gain and phase
amplitude = 0.5 + 0.5*rand();
channelPhase = 2*pi*rand();

h = amplitude * exp(1j*channelPhase);

% Apply channel
received = h * received;

% Add complex AWGN
signalPower = mean(abs(received).^2);
noisePower = signalPower / (10^(SNR/10));

noise = sqrt(noisePower/2) * ...
        (randn(size(received)) + 1j*randn(size(received)));

received = received + noise;

% =====================================
% PART 3: INTRODUCE CFO
% =====================================

N = length(received);
t = (0:N-1)/Fs;

const_phase = 2*pi*rand();

received = received .* ...
    exp(1j*(2*pi*CFO_Hz*t + const_phase));

% =====================================
% PART 4: CFO ESTIMATION
% =====================================

% Square the received signal
squared_signal = received.^2;

% Extract and unwrap phase
received_phase = unwrap(angle(squared_signal));

% Find phase slope and intercept
p = polyfit(t, received_phase, 1);

% Estimate CFO
estimated_CFO = p(1)/(4*pi);

% Estimate constant phase offset
estimated_phase = p(2)/2;

% Display results
disp(['Actual CFO: ', num2str(CFO_Hz), ' Hz']);

disp(['Estimated CFO: ', num2str(estimated_CFO), ' Hz']);

disp(['CFO Error: ', ...
    num2str(abs(CFO_Hz-estimated_CFO)), ' Hz']);

% =====================================
% PART 5: CFO AND PHASE COMPENSATION
% =====================================

corrected_signal = received .* ...
    exp(-1j*(2*pi*estimated_CFO*t + estimated_phase));

% Remove channel amplitude
final_signal = corrected_signal / amplitude;

% =====================================
% PART 6: SIGNAL PLOTS
% =====================================

figure;

subplot(3,1,1);
plot(txSignal,'b');
title('Original Transmitted BPSK Signal');
xlabel('Samples');
ylabel('Amplitude');
grid on;

subplot(3,1,2);
plot(real(received),'r');
title('Received Signal with Channel Effects, AWGN and CFO');
xlabel('Samples');
ylabel('Real Amplitude');
grid on;

subplot(3,1,3);
plot(real(final_signal),'g');
title('Received Signal After CFO Compensation');
xlabel('Samples');
ylabel('Real Amplitude');
grid on;

% =====================================
% PART 7: CFO ESTIMATION GRAPH
% =====================================

figure;

plot(t, received_phase, 'b.');
hold on;

plot(t, polyval(p,t), 'r', 'LineWidth', 1.5);

title('CFO Estimation Using Squared Signal');
xlabel('Time (seconds)');
ylabel('Unwrapped Phase (radians)');
legend('Measured Phase','Estimated Phase');
grid on;

% =====================================
% PART 8: CONSTELLATION DIAGRAMS
% =====================================

figure;

subplot(1,2,1);

scatter(real(received), imag(received), ...
    50, 'r', 'filled');

title('Before CFO Compensation');
xlabel('In-phase (I)');
ylabel('Quadrature (Q)');
grid on;
axis square;

subplot(1,2,2);

scatter(real(final_signal), imag(final_signal), ...
    50, 'b', 'filled');

title('After CFO Compensation');
xlabel('In-phase (I)');
ylabel('Quadrature (Q)');
grid on;
axis square;
