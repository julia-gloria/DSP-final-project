%% P4_Section4_3.m
% ECE 5530 - Lab P-4: AM and FM Sinusoidal Signals
% Section 4.3: Spectrogram of a Chirp
%
% Use mychirp (from the warm-up) to make a 3 s chirp at fs = 11025 Hz
% that sweeps from 5000 Hz down to 300 Hz. Listen to it, then use the
% spectrogram to check that the instantaneous frequency is right.

clear;
clc;
close all;

%% Chirp parameters
f1 = 5000;               % starting freq (Hz)
f2 = 300;                % ending freq (Hz)
dur = 3;                 % seconds
fSamp = 11025;           % D/A conversion rate (samples/sec)

[xx, tt] = mychirp(f1, f2, dur, fSamp);

% theory: psi(t) = 2*pi*(mu*t^2 + f1*t)  ->  fi(t) = 2*mu*t + f1
mu = (f2 - f1)/(2*dur);          % -783.33
slope = 2*mu;                    % -1566.7 Hz/s
fi = slope*tt + f1;              % instantaneous freq (Hz)

fprintf('Number of samples       = %d\n', length(tt));
fprintf('mu                      = %.2f Hz/s\n', mu);
fprintf('Sweep rate d(fi)/dt     = %.2f Hz/s\n', slope);
fprintf('fi(0) = %g Hz,  fi(%g) = %g Hz\n', fi(1), dur, fi(end));
fprintf('Nyquist = fs/2          = %.1f Hz', fSamp/2);
if max(abs(fi)) < fSamp/2
    fprintf('  -> all freqs below Nyquist, no aliasing\n\n');
else
    fprintf('  -> WARNING: some freqs above Nyquist (aliasing)\n\n');
end

%% Instantaneous frequency vs time (what we expect to see)
figure;
plot(tt, fi, 'LineWidth', 1.5);
grid on;
xlabel('Time (s)');
ylabel('f_i(t) (Hz)');
title('Theoretical instantaneous frequency, 5000 Hz \rightarrow 300 Hz');

%% Time domain: start vs end of the chirp
% same amplitude the whole time, only the oscillation rate changes
figure;
subplot(2,1,1);
plot(tt*1000, xx);
grid on;
xlim([0 5]);
xlabel('Time (ms)');
ylabel('x(t)');
title('First 5 ms of the chirp (f_i \approx 5000 Hz)');
subplot(2,1,2);
plot(tt*1000, xx);
grid on;
xlim([(dur - 0.02)*1000, dur*1000]);
xlabel('Time (ms)');
ylabel('x(t)');
title('Last 20 ms of the chirp (f_i \approx 300 Hz)');

%% Listen
soundsc(xx, fSamp);

%% Spectrogram
L = 512;                            % window length (see trade-off below)
useplotspec = exist('plotspec', 'file') == 2;

figure;
if useplotspec
    plotspec(xx, fSamp, L);
    colorbar;
    grid on;
    zoom on;
else
    [S, ff, tsec] = myspec(xx, fSamp, L, L);
    imagesc(tsec, ff, abs(S));
    axis xy;
    colorbar;
    grid on;
    xlabel('Time (s)');
    ylabel('Frequency (Hz)');
end
title(sprintf('Spectrogram of chirp, L_{SECT} = %d  (T_{SECT} = %.4f s)', ...
    L, L/fSamp));

%% Verify: overlay theory on the spectrogram (dB scale so the line pops)
[S, ff, tsec] = myspec(xx, fSamp, L, 4096);    % zero padded FFT
SdB = 20*log10(abs(S) + eps);

figure;
imagesc(tsec, ff, SdB);
axis xy;
colorbar;
clim_ = max(SdB(:));
clim([clim_ - 60, clim_]);           % show top 60 dB
hold on;
plot(tt, fi, 'w--', 'LineWidth', 1.5);
hold off;
xlabel('Time (s)');
ylabel('Frequency (Hz)');
legend('Theory f_i(t) = f_1 + 2\mu t');
title(sprintf('Chirp spectrogram (dB) with theoretical f_i(t), L_{SECT} = %d', L));

% peak of each section vs theory at that section's midpoint
[~, ipk] = max(abs(S), [], 1);
fpk = ff(ipk)';                        % measured freq of each section
fth = slope*tsec + f1;                 % theory at section midpoints
err = fpk - fth;

fprintf('Spectrogram check, L_SECT = %d:\n', L);
fprintf('  time (s)   measured (Hz)   theory (Hz)   error (Hz)\n');
for tchk = 0.5:0.5:2.5
    [~, m] = min(abs(tsec - tchk));
    fprintf('  %6.3f     %8.1f       %8.1f      %6.1f\n', ...
        tsec(m), fpk(m), fth(m), err(m));
end
fprintf('  max |error| over all %d sections = %.1f Hz\n', ...
    length(tsec), max(abs(err)));
fprintf('  (FFT bin spacing = %.1f Hz)\n\n', fSamp/4096);

% also check the slope: straight line fit of measured peaks
p = polyfit(tsec, fpk, 1);
fprintf('Line fit of measured peaks: fi = %.1f*t + %.1f\n', p(1), p(2));
fprintf('Theory:                     fi = %.1f*t + %.1f\n\n', slope, f1);

%% Window length trade-off (same idea as S-7)
% The chirp moves 1567 Hz every second, so during one window of length
% T_SECT the freq changes by about |slope|*T_SECT. A short window has
% poor freq resolution (~2/T_SECT wide), a long window smears the line
% because the freq moved during the window. Best is in between.
Lcomp = [64 512 4096];
figure;
fprintf('Window length comparison (line width at t = 1.5 s):\n');
fprintf('  L_SECT   T_SECT(s)   2/T (Hz)   |slope|*T (Hz)   3dB width (Hz)\n');
for k = 1:length(Lcomp)
    Lk = Lcomp(k);
    Tk = Lk/fSamp;
    [Sk, ffk, tk] = myspec(xx, fSamp, Lk, max(Lk, 4096));
    SkdB = 20*log10(abs(Sk) + eps);

    subplot(1, length(Lcomp), k);
    imagesc(tk, ffk, SkdB);
    axis xy;
    clim([max(SkdB(:)) - 60, max(SkdB(:))]);
    xlabel('Time (s)');
    ylabel('Frequency (Hz)');
    title(sprintf('L_{SECT} = %d', Lk));

    % 3 dB width of the line in the section nearest t = 1.5 s
    [~, m] = min(abs(tk - 1.5));
    col = abs(Sk(:, m));
    bw = sum(col > max(col)/sqrt(2)) * fSamp/max(Lk, 4096);
    fprintf('  %5d    %.4f     %7.1f      %7.1f          %6.1f\n', ...
        Lk, Tk, 2/Tk, abs(slope)*Tk, bw);
end
sgtitle('Chirp spectrogram vs window length');

%% Explanation
% mychirp uses psi(t) = 2*pi*(mu*t^2 + f1*t). The derivative divided by
% 2*pi gives fi(t) = 2*mu*t + f1, a straight line in time. To start at
% 5000 Hz and end at 300 Hz in 3 s, mu = (300 - 5000)/(2*3) = -783.3, so
% the freq drops at 1566.7 Hz per second. Since 5000 Hz < fs/2 = 5512.5 Hz
% there's no aliasing.
%
% Sound: it chirps DOWN, starting as a high whistle and ending as a low
% hum. The frequency in Hz drops at a constant rate, but it doesn't SOUND
% linear. Our ears hear pitch on a log scale (ratios, like octaves), so
% 5000 to 4200 Hz is a small pitch change while 1100 to 300 Hz is almost
% two octaves. It sounds like it falls slowly at first and then dives
% fast at the end.
%
% Spectrogram: shows one straight line going from 5000 Hz at t = 0 down to
% 300 Hz at t = 3 s, on top of the theoretical fi(t). The measured peaks
% are within a few Hz of theory (about one FFT bin), and a line fit of
% the peaks gives the right slope and intercept. So the instantaneous
% freqs are correct. Only one line shows because spectrogram only plots
% positive freqs, the matching -fi(t) line is its mirror image.
%
% Window length: a short window (64) gives a thick line because freq
% resolution is ~2/T_SECT = 345 Hz. A long window (4096) also gives a
% thick line, but for a different reason: the freq moves ~580 Hz during
% one window, so it gets smeared. 512 is in between and gives the
% thinnest line. Same time vs frequency trade-off as S-7: for a signal
% whose freq is changing you need short enough windows to follow it.
