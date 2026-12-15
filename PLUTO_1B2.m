%Define parameters
Fs = 3e6;          % Sampling frequency
Fc = 2.4e9;        % RF carrier frequency
N = 10000;         % Number of samples

f1 = 10e3;         % 1 MHz

%Generate time vector
t = (0:N-1)/Fs;

%Generate complex sinusoidal signals
x1 = exp(1j*2*pi*f1*t);

%Combine both signals
txSignal = x1;
tx = sdrtx('Pluto');

%Plot transmitted signal
figure;

subplot(2,1,1);
plot(real(txSignal));
title('Transmitted In-phase (I) Signal');
xlabel('Sample Number');
ylabel('Amplitude');
grid on;

subplot(2,1,2);
plot(imag(txSignal));
title('Transmitted Quadrature (Q) Signal');
xlabel('Sample Number');
ylabel('Amplitude');
grid on;

%Configure PltxSignal(1:500)));
xlabel('Pluto');
tx.CenterFrequency = Fc;
tx.BasebandSampleRate = Fs;
tx.Gain = -30;

% Transmit signal
transmitRepeat(tx, txSignal.');

disp('Signal transmitted');

%Configure Pluto receiver
rx = sdrrx('Pluto');
rx.CenterFrequency = Fc;
rx.BasebandSampleRate = Fs;
rx.SamplesPerFrame = N;
rx.OutputDataType = 'double';

%Receive signal
rxSignal = rx();

disp('Signal received');

% Plot received signal
figure;

subplot(2,1,1);
plot(real(rxSignal));
title('Received In-phase (I) Signal');
xlabel('Sample Number');
ylabel('Amplitude');
grid on;

subplot(2,1,2);
plot(imag(rxSignal));
title('Received Quadrature (Q) Signal');
xlabel('Sample Number');
ylabel('Amplitude');
grid on;

% Release hardware
release(tx);
release(rx);