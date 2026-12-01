%% S7_Part2.m
% ECE 5530 - Spectrograms of AM and FM Signals Lab
% Person 3 - Section 2.1.3(a): Inverse frequency resolution relationship
%
% Generate the beat signal on its own, redo the min window length test
% from 2.1.2(d), get T_SECT, then find C from |f1 - f2| = C / T_SECT

clear; 
clc; 
close all;

%% Beat signal (same parameters as 2.1.1 / 2.1.2(a))
Amp = 10;              % B
fc = 1024;            % center freq (Hz)
phic = 2*pi*rand;       % random phase
fDelta = 4;               % modulating freq (Hz)
phiDelta = 2*pi*rand;       % random phase
tStart = 0;
tStop = 5;               % seconds
fSamp = 8000;            % samples/sec
tt = tStart:(1/fSamp):tStop;

xx = Amp*cos(2*pi*fc*tt + phic).*cos(2*pi*fDelta*tt + phiDelta);

% product to sum -> two lines at fc +/- fDelta, each with amp B/2
f1 = fc - fDelta;           % 1020 Hz
f2 = fc + fDelta;           % 1028 Hz
fSep = abs(f1 - f2);        % 8 Hz
fprintf('Expected spectral lines: f1 = %g Hz, f2 = %g Hz\n', f1, f2);
fprintf('Line separation |f1 - f2| = %g Hz\n\n', fSep);

%% Plot a little bit of the signal to show the beat envelope
figure;
plot(tt, xx); 
grid on;
xlim([0 0.5]);
xlabel('Time (s)'); 
ylabel('x(t)');
title('Beat signal, f_c = 1024 Hz, \Deltaf = 4 Hz');

%% Repeat 2.1.2(d) step 1: keep doubling L_SECT until two lines show up
Ldouble = [256 512 1024 2048 4096];
useplotspec = exist('plotspec', 'file') == 2;

for k = 1:length(Ldouble)
    L = Ldouble(k);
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
    ylim([fc - 60, fc + 60]);   % zoom in around the two lines
    title(sprintf('L_{SECT} = %d  (T_{SECT} = %.4f s)', L, L/fSamp));
end

%% Repeat 2.1.2(d) step 2: back off in steps of 500 to find the min L_SECT
% "Resolved" here = the time-averaged power spectrum has two separate peaks
% near f1 and f2 with a dip in between that's at least 3 dB down from the
% smaller peak. (zero padded FFT so the dip doesn't fall between bins)
% Using a small hop (100 samples) for this check so the average covers the
% whole beat cycle. With 50% overlap the hop lines up with the 8 Hz beat
% and the answer ends up depending on the random phases.
Ltest = 500:500:4000;
dipdB = zeros(size(Ltest));
resolved = false(size(Ltest));

for k = 1:length(Ltest)
    L = Ltest(k);
    [S, ff] = myspec(xx, fSamp, L, 2^16, 100);
    Pavg = mean(abs(S).^2, 2);               % average power over time

    [~, i1] = min(abs(ff - f1));
    [~, i2] = min(abs(ff - f2));
    [~, ic] = min(abs(ff - fc));
    pk  = min(Pavg(i1), Pavg(i2));
    dip = Pavg(ic);                          % valley sits at fc
    dipdB(k) = 10*log10(dip/pk);
    resolved(k) = dipdB(k) < -3;
end

fprintf('  L_SECT   T_SECT(s)   dip at fc (dB)   resolved?\n');
for k = 1:length(Ltest)
    fprintf('  %5d    %.4f      %7.2f          %d\n', ...
        Ltest(k), Ltest(k)/fSamp, dipdB(k), resolved(k));
end

Lmin = Ltest(find(resolved, 1, 'first'));
Tsect = Lmin/fSamp;
fprintf('\nMinimum L_SECT (nearest 500) = %d samples\n', Lmin);
fprintf('T_SECT = L_SECT/fs = %d/%d = %.4f s\n', Lmin, fSamp, Tsect);

% spectrogram right at the minimum, to check the lines are at 1020 & 1028
figure;
if useplotspec
    plotspec(xx, fSamp, Lmin); 
    colorbar;
    grid on;
    zoom on;
else
    [S, ff, tsec] = myspec(xx, fSamp, Lmin, 2^14);
    imagesc(tsec, ff, abs(S)); 
    axis xy; 
    colorbar; 
    grid on;
    xlabel('Time (s)'); 
    ylabel('Frequency (Hz)');
end
ylim([fc - 40, fc + 40]);
title(sprintf('Minimum L_{SECT} = %d  (T_{SECT} = %.4f s)', Lmin, Tsect));

% averaged spectrum slice at the minimum length vs one step shorter
figure; 
hold on; 
grid on;
for L = [Lmin-500, Lmin]
    [S, ff] = myspec(xx, fSamp, L, 2^16, 100);
    Pavg = mean(abs(S).^2, 2);
    plot(ff, 10*log10(Pavg/max(Pavg)), 'LineWidth', 1.5);
end
xline_(f1); 
xline_(f2);
xlim([fc - 30, fc + 30]);
xlabel('Frequency (Hz)'); 
ylabel('Normalized power (dB)');
ylim([-30 3]);
legend(sprintf('L_{SECT} = %d', Lmin-500), sprintf('L_{SECT} = %d', Lmin));
title('Time-averaged spectrum slice near f_c');
hold off;

%% 2.1.3(a): compare 1/T_SECT to |f1 - f2| and find C
invT = 1/Tsect;
C = fSep*Tsect;             % C = |f1 - f2| * T_SECT

fprintf('\n--- 2.1.3(a) ---\n');
fprintf('1/T_SECT    = %.3f Hz\n', invT);
fprintf('|f1 - f2|   = %.3f Hz\n', fSep);
fprintf('ratio |f1-f2| / (1/T_SECT) = %.3f\n', fSep/invT);
fprintf('C = |f1 - f2| * T_SECT = %g * %.4f = %.3f\n', fSep, Tsect, C);
fprintf('-> two lines are resolvable when |f1 - f2| >= %.2f / T_SECT\n', C);

%% Explanation
% The spectrogram takes the FFT of chunks of length T_SECT. Each sinusoid
% in a chunk shows up as a peak (AKA "main lobe") with a width proportional
% to 1/T_SECT, since a shorter chunk = less time to tell freqs apart. Two
% lines only look separate when they're farther apart than about one
% main lobe width, so the smallest separation you can see is
% delta_f ~ C/T_SECT. With delta_f = 8 Hz this needed L_SECT = 2000
% (T_SECT = 0.25 s), so 1/T_SECT = 4 Hz is half the separation and C ~ 2.
% That lines up with the Hamming window, whose main lobe goes from -2/T
% to +2/T, so the lines separate once they're about 2/T_SECT apart.
% Doubling T_SECT halves the separation you can resolve, but you lose time
% resolution (can't follow fast changes like the 8 Hz beat envelope).
% C depends on the window shape and how "resolved" is defined, so it's
% only approximate (plotspec by eye might give a slightly different L).

%% Local helper function
% (xline_ was only defined inside myspec.m, where scripts can't see it,
% so it lives here too. Local functions in scripts need MATLAB R2016b+.)
function xline_(x)
% vertical dashed line (xline isn't in older versions)
    yl = ylim;
    plot([x x], yl, 'k--', 'HandleVisibility', 'off');
end
