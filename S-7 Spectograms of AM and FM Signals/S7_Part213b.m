%% S7_Part213b.m
% ECE 6530 - Spectrograms of AM and FM Signals Lab
% Person 4 - Section 2.1.3(b): Section length vs frequency resolution
%
% Generate the beat signal on its own, redo the min window length test
% from 2.1.2(d), get T_SECT, then find C from |f1 - f2| = C / T_SECT

clear; 
clc; 
close all;

%% Now change f_delta to 16 Hz and repeat the resolution experiment in 
% 2.1.2(d). That is find a section length that will resolve the toe
% frequency components which are now further apart. Use the value of C and
% (10) to predict the section length that you will need. Verify that this
% section length will work correctly.

% Note: the relation is approximate, so the derived section length is not
% guaranteed to work. If that happens a small increase in L_sect should
% make it work.

%% Beat signal (same parameters as 2.1.1 / 2.1.2(a))
Amp = 10;              % B
fc = 1024;            % center freq (Hz)
phic = 2*pi*rand;       % random phase
fDelta = 16;               % modulating freq (Hz)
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
title('Beat signal, f_c = 1024 Hz, \Deltaf = 16 Hz');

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
Ltest = 100:100:4000;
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
Lstep = 100;
Lprev = max(Lmin - Lstep, Lstep);
for L = [Lprev, Lmin]
    [S, ff] = myspec(xx, fSamp, L, 2^16, 100);
    Pavg = mean(abs(S).^2, 2);
    plot(ff, 10*log10(Pavg/max(Pavg)), 'LineWidth', 1.5);
end
xlim([fc - 60, fc + 60]);     % lines are now at fc ± 16 Hz
ylim([-30 3]);
xline_(f1);
xline_(f2);                   % draw these after ylim so they span the axes
xlabel('Frequency (Hz)');
ylabel('Normalized power (dB)');
legend(sprintf('L_{SECT} = %d', Lprev), sprintf('L_{SECT} = %d', Lmin));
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

%% Using the above C and (10) to verify the length works correctly

%% 2.1.3(b): predict L_SECT for fDelta = 16 Hz using C from 2.1.3(a)
C_a   = 2.0;                          % <- C from your fDelta = 4 Hz run
Tpred = C_a / fSep;                   % from |f1-f2| = C / T_SECT
Lpred = ceil(Tpred * fSamp);
fprintf('\n--- 2.1.3(b) ---\n');
fprintf('Predicted T_SECT = %.3f / %g = %.4f s -> L_SECT = %d samples\n', ...
    C_a, fSep, Tpred, Lpred);

% verify with the same dip test
[S, ff] = myspec(xx, fSamp, Lpred, 2^16, 100);
Pavg = mean(abs(S).^2, 2);
[~, i1] = min(abs(ff - f1)); [~, i2] = min(abs(ff - f2)); [~, ic] = min(abs(ff - fc));
dipPred = 10*log10(Pavg(ic) / min(Pavg(i1), Pavg(i2)));
fprintf('Dip at fc with L_SECT = %d: %.2f dB -> resolved = %d\n', ...
    Lpred, dipPred, dipPred < -3);

% spectrogram at the predicted length (this is the plot the lab sheet asks for)
figure;
% plotspec(xx, fSamp, Lpred); colorbar; grid on;

if useplotspec
    plotspec(xx, fSamp, Lpred); 
    colorbar;
    grid on;
    zoom on;
else
    [S, ff, tsec] = myspec(xx, fSamp, Lpred, 2^14);
    imagesc(tsec, ff, abs(S)); 
    axis xy; 
    colorbar; 
    grid on;
    xlabel('Time (s)'); 
    ylabel('Frequency (Hz)');
end

ylim([fc - 60, fc + 60]);
title(sprintf('\\Deltaf = 16 Hz, predicted L_{SECT} = %d (T_{SECT} = %.4f s)', ...
    Lpred, Tpred));

%% Local helper function
% (xline_ was only defined inside myspec.m, where scripts can't see it,
% so it lives here too. Local functions in scripts need MATLAB R2016b+.)
function xline_(x)
% vertical dashed line (xline isn't in older versions)
    yl = ylim;
    plot([x x], yl, 'k--', 'HandleVisibility', 'off');
end