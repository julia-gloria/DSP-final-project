%% ECE 5530 Group 2 - Ethan: P-4 and S-7
% P-4: 4.1(a-b), 4.2(a-c)
% S-7: 2.1.1, 2.1.2(a-c)
clear;
close all;
clc;

% Add DSP First toolbox to MATLAB path because it won't permanently
% download on mine for some reason. Probably not required for others. 
scriptDir = fileparts(mfilename('fullpath'));
projectDir = fileparts(scriptDir);
toolboxDir = fullfile(projectDir, 'spfirst');

if exist(toolboxDir, 'dir')
    addpath(genpath(toolboxDir));
end

%% S-7 2.1.1 - MATLAB code for beat signals
rng(7);                     % same phases every run
amplitude = 10;
centerFrequency = 1024;
deltaFrequency = 4;
sampleRate = 8000;
startTime = 0;
stopTime = 5;
carrierPhase = 2*pi*rand;
deltaPhase = 2*pi*rand;

timeVector = startTime:(1/sampleRate):stopTime;
signal = zeros(1, length(timeVector));
for sample = 1:length(timeVector)
    carrier = cos(2*pi*centerFrequency*timeVector(sample) + carrierPhase);
    modulator = cos(2*pi*deltaFrequency*timeVector(sample) + deltaPhase);
    signal(sample) = amplitude*carrier*modulator;
end
fprintf('Samples: %d; phases: %.6f, %.6f rad\n', length(timeVector), carrierPhase, deltaPhase);

%% S-7 2.1.2(a) - Generate and plot the beat signal
magnitudeEnvelope = zeros(1, length(timeVector));
for sample = 1:length(timeVector)
    magnitudeEnvelope(sample) = abs(amplitude*cos(2*pi*deltaFrequency*timeVector(sample) + deltaPhase));
end

figure('Color', 'w');
plot(timeVector, signal);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('S-7: Five-second beat signal');
xlim([0 5]);
print(gcf, fullfile('figures', 'S7_beat_full.png'), '-dpng', '-r200');

figure('Color', 'w');
plot(timeVector, signal, 'b');
hold on;
plot(timeVector, magnitudeEnvelope, 'r--', 'LineWidth', 1.2);
plot(timeVector, -magnitudeEnvelope, 'r--', 'LineWidth', 1.2);
grid on;
xlim([0 0.5]);
ylim([-11 11]);
xlabel('Time (s)');
ylabel('Amplitude');
title('S-7: Beat signal and magnitude envelope (detail)');
legend('Signal', 'Upper envelope', 'Lower envelope', 'Location', 'best');
print(gcf, fullfile('figures', 'S7_beat_detail.png'), '-dpng', '-r200');
% Envelope repeats every 1/(2*4) = 0.125 s, so the beat is 8 Hz

%% S-7 2.1.2(b) - Mathematical spectrum
% cos(a)cos(b) = 1/2cos(a+b) + 1/2cos(a-b), so
% x(t) = 5cos(2*pi*1028t + carrierPhase + deltaPhase)
%      + 5cos(2*pi*1020t + carrierPhase - deltaPhase)
% Spectrum lines at +/-1020 Hz and +/-1028 Hz, magnitude 2.5 each
% 1028 Hz: 2.5e^(j(carrierPhase + deltaPhase))
% 1020 Hz: 2.5e^(j(carrierPhase - deltaPhase))
lowerFrequency = centerFrequency - deltaFrequency;
upperFrequency = centerFrequency + deltaFrequency;

sumSignal = zeros(1, length(timeVector));
for sample = 1:length(timeVector)
    lowerTone = amplitude/2*cos(2*pi*lowerFrequency*timeVector(sample) + carrierPhase - deltaPhase);
    upperTone = amplitude/2*cos(2*pi*upperFrequency*timeVector(sample) + carrierPhase + deltaPhase);
    sumSignal(sample) = lowerTone + upperTone;
end
maxError = max(abs(signal - sumSignal));
fprintf('Positive frequencies: %g, %g Hz; separation: %g Hz\n', lowerFrequency, upperFrequency, upperFrequency - lowerFrequency);
fprintf('Max product-to-sum error: %.3g\n', maxError);

figure('Color', 'w');
stem([lowerFrequency upperFrequency], [amplitude/2 amplitude/2], 'filled');
grid on;
xlim([1015 1033]);
ylim([0 6]);
xlabel('Frequency (Hz)');
ylabel('Cosine amplitude');
title('S-7: Theoretical one-sided line spectrum');
print(gcf, fullfile('figures', 'S7_theory_lines.png'), '-dpng', '-r200');

%% S-7 2.1.2(c) - Spectrogram using 256 samples
sectionLength = 256;
sectionDuration = sectionLength/sampleRate;
fprintf('Window duration = %.3f s; inverse duration = %.2f Hz\n', sectionDuration, 1/sectionDuration);

if exist('plotspec', 'file') == 0
    error('Install the DSP First toolbox and run spfirst; see README.');
end

figure('Color', 'w');
plotspec(signal, sampleRate, sectionLength);
colorbar;
grid on;
zoom on;
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title('S-7: Spectrogram, L = 256 samples');
ylim([850 1200]);
print(gcf, fullfile('figures', 'S7_spectrogram_256.png'), '-dpng', '-r200');

% Save a quieter wav to listen to
demoSignal = 0.3*signal/max(abs(signal));
audiowrite('S7_beat_demo.wav', demoSignal', sampleRate);

%% P-4 4.1(a) - Beat signal function
close all;

%% P-4 4.1(b) - Test beat, plot and measure periods
lowerAmplitude = 10;
upperAmplitude = 10;
centerFrequency = 1000;
deltaFrequency = 10;
sampleRate = 11025;
signalDuration = 1;
[signal, timeVector] = beat(lowerAmplitude, upperAmplitude, centerFrequency, deltaFrequency, sampleRate, signalDuration);
% With A = B = 10, x(t) = 20cos(2*pi*10t)cos(2*pi*1000t)
% The waveform is a 1000 Hz cosine whose amplitude goes up to 20 and
% back down to 0 every 0.05 s
% Envelope period = 1/(2*10) = 0.05 s, carrier period = 1/1000 = 0.001 s
magnitudeEnvelope = zeros(1, length(timeVector));
for sample = 1:length(timeVector)
    magnitudeEnvelope(sample) = 2*lowerAmplitude*abs(cos(2*pi*deltaFrequency*timeVector(sample)));
end

figure('Color', 'w');
plot(timeVector, signal, 'b');
hold on;
plot(timeVector, magnitudeEnvelope, 'r--', 'LineWidth', 1.2);
plot(timeVector, -magnitudeEnvelope, 'r--', 'LineWidth', 1.2);
xlim([0 0.2]);
ylim([-22 22]);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('P-4 4.1: First 0.2 s of the beat signal');
legend('Signal', 'Upper envelope', 'Lower envelope', 'Location', 'best');
print(gcf, fullfile('figures', 'P4_beat_02s.png'), '-dpng', '-r200');

crossingTimes = zeros(1, length(timeVector));
crossingCount = 0;
for sample = 1:length(timeVector) - 1
    if timeVector(sample) < 0.01 && signal(sample) <= 0 && signal(sample + 1) > 0
        crossingCount = crossingCount + 1;
        slope = (signal(sample + 1) - signal(sample))/(timeVector(sample + 1) - timeVector(sample));
        crossingTimes(crossingCount) = timeVector(sample) - signal(sample)/slope;
    end
end
crossingTimes = crossingTimes(1:crossingCount);
carrierPeriod = mean(diff(crossingTimes));

peakTimes = zeros(1, length(magnitudeEnvelope));
peakCount = 0;
for sample = 2:length(magnitudeEnvelope) - 1
    isRising = magnitudeEnvelope(sample) >= magnitudeEnvelope(sample - 1);
    isFalling = magnitudeEnvelope(sample) > magnitudeEnvelope(sample + 1);
    if isRising && isFalling
        peakCount = peakCount + 1;
        peakTimes(peakCount) = timeVector(sample);
    end
end
peakTimes = peakTimes(1:peakCount);
envelopePeriod = mean(diff(peakTimes));

fprintf('Carrier period: measured %.6f s; theoretical %.6f s\n', carrierPeriod, 1/centerFrequency);
fprintf('Magnitude-envelope period: sampled %.6f s; theoretical %.6f s\n', envelopePeriod, 1/(2*deltaFrequency));
fprintf('Signed modulation period: %.6f s\n', 1/deltaFrequency);
fprintf('Lower/upper tones: %g Hz, %g Hz; beat rate %g Hz\n', centerFrequency - deltaFrequency, centerFrequency + deltaFrequency, 2*deltaFrequency);

figure('Color', 'w');
plot(timeVector, signal, 'b.-');
hold on;
plot(crossingTimes, zeros(1, length(crossingTimes)), 'ro');
xlim([0 0.005]);
ylim([-22 22]);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('P-4 4.1: Carrier period (positive-going zero crossings)');
legend('Sampled beat signal', 'Interpolated zero crossings', 'Location', 'best');
print(gcf, fullfile('figures', 'P4_carrier_detail.png'), '-dpng', '-r200');

% scaling to a quieter wav just to listen to
demoSignal = 0.3*signal/max(abs(signal));
audiowrite('P4_beat_demo.wav', demoSignal', sampleRate);

%% P-4 4.2(a) - Generate a second beat signal
% A and B aren't given, so using 10 like in 4.1
lowerAmplitude = 10;
upperAmplitude = 10;
centerFrequency = 2000;
deltaFrequency = 32;
sampleRate = 11025;
signalDuration = 0.26;
[signal, timeVector] = beat(lowerAmplitude, upperAmplitude, centerFrequency, deltaFrequency, sampleRate, signalDuration);

figure('Color', 'w');
plot(timeVector, signal);
grid on;
xlabel('Time (s)');
ylabel('Amplitude');
title('P-4 4.2: Beat signal (1968 and 2032 Hz)');
xlim([0 signalDuration]);
print(gcf, fullfile('figures', 'P4_beat_026s.png'), '-dpng', '-r200');
fprintf('4.2: %d samples; last sample %.6f s\n', length(signal), timeVector(end));

if exist('spectrogram', 'file') == 0
    error('P-4 requires spectrogram from MATLAB Signal Processing Toolbox.');
end

%% P-4 4.2(b) - Long spectrogram window, 2048 samples
windowLength = 2048;
[~, frequencies, frameTimes, powerSpectrum] = spectrogram(signal, windowLength, [], windowLength, sampleRate);
powerDecibels = 10*log10(max(powerSpectrum, realmin));
maxDecibels = max(max(powerDecibels));

figure('Color', 'w');
if length(frameTimes) == 1
    windowTimes = [windowLength/(4*sampleRate) 3*windowLength/(4*sampleRate)];
    imagesc(windowTimes, frequencies, [powerDecibels powerDecibels]);
    xlim([0 signalDuration]);
else
    imagesc(frameTimes, frequencies, powerDecibels);
end
axis xy;
colormap(1 - gray(256));
colorBarHandle = colorbar;
ylabel(colorBarHandle, 'PSD (dB/Hz, re 1 unit^2)');
caxis([maxDecibels - 50, maxDecibels]);
ylim([1800 2200]);
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title('P-4 4.2(b): Long window, L = 2048');
print(gcf, fullfile('figures', 'P4_spec_2048.png'), '-dpng', '-r200');
fprintf('L=%d: T=%.6f s, fs/L=%.4f Hz, frames=%d\n', windowLength, windowLength/sampleRate, sampleRate/windowLength, length(frameTimes));

% to find the two biggest peaks near 2000 Hz
slicePower = powerSpectrum(:, 1);
peakBins = zeros(1, length(slicePower));
peakCount = 0;
for binIndex = 2:length(slicePower) - 1
    isLocalPeak = slicePower(binIndex) > slicePower(binIndex - 1) && slicePower(binIndex) >= slicePower(binIndex + 1);
    isNearCarrier = frequencies(binIndex) > 1800 && frequencies(binIndex) < 2200;
    if isLocalPeak && isNearCarrier
        peakCount = peakCount + 1;
        peakBins(peakCount) = binIndex;
    end
end
peakBins = peakBins(1:peakCount);
[~, sortOrder] = sort(slicePower(peakBins), 'descend');

if peakCount >= 2
    peakFrequencies = sort(frequencies(peakBins(sortOrder(1:2))));
    fprintf('Two strongest local peaks near carrier: %.3f and %.3f Hz\n', peakFrequencies(1), peakFrequencies(2));
end

figure('Color', 'w');
plot(frequencies, powerDecibels(:, 1), 'LineWidth', 1.3);
grid on;
xlim([1850 2150]);
xlabel('Frequency (Hz)');
ylabel('PSD (dB/Hz, re 1 unit^2)');
title('P-4 4.2(b): Frequency slice of the long window');
print(gcf, fullfile('figures', 'P4_spec_2048_slice.png'), '-dpng', '-r200');

%% P-4 4.2(c) - Short spectrogram window, 16 samples
windowLength = 16;
[~, frequencies, frameTimes, powerSpectrum] = spectrogram(signal, windowLength, [], windowLength, sampleRate);
powerDecibels = 10*log10(max(powerSpectrum, realmin));
maxDecibels = max(max(powerDecibels));

figure('Color', 'w');
imagesc(frameTimes, frequencies, powerDecibels);
axis xy;
colormap(1 - gray(256));
colorBarHandle = colorbar;
ylabel(colorBarHandle, 'PSD (dB/Hz, re 1 unit^2)');
caxis([maxDecibels - 50, maxDecibels]);
ylim([0 sampleRate/2]);
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title('P-4 4.2(c): Short window, L = 16');
print(gcf, fullfile('figures', 'P4_spec_16.png'), '-dpng', '-r200');
fprintf('L=%d: T=%.6f s, fs/L=%.4f Hz, frames=%d\n', windowLength, windowLength/sampleRate, sampleRate/windowLength, length(frameTimes));

%% beat function
function  [signal, timeVector] = beat(lowerAmplitude, upperAmplitude, ...
    centerFrequency, deltaFrequency, sampleRate, signalDuration)

    timeVector = 0:(1/sampleRate):signalDuration;
    signal = zeros(1, length(timeVector));
    for sample = 1:length(timeVector)
        lowerCos = lowerAmplitude*cos(2*pi*(centerFrequency - deltaFrequency)*timeVector(sample));
        upperCos = upperAmplitude*cos(2*pi*(centerFrequency + deltaFrequency)*timeVector(sample));
        signal(sample) = lowerCos + upperCos;
    end
end
