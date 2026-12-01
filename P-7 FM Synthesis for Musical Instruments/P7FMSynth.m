%% 4.1

function yy = bellenv(tau, dur, fsamp)
%BELLENV produces envelope function for bell sounds
%
% usage: yy = bellenv(tau, dur, fsamp);
%
%       tau = time constant
%       dur = duration of the envelope
%     fsamp = sampling frequency
%
% returns:
%       yy = decaying exponential envelope
%
% note: produces exponential decay for positive tau

t = 0:1/fsamp:dur-1/fsamp;
yy = exp(-t/tau);

end


%% 4.2

function xx = bell(ff, Io, tau, dur, fsamp)
%BELL produce a bell sound
%
% usage: xx = bell(ff, Io, tau, dur, fsamp)
%
%       ff = frequency vector [fc fm]
%       Io = scale factor for modulation index
%      tau = decay parameter for A(t) and I(t)
%      dur = duration (in sec.) of output signal
%    fsamp = sampling rate

% Generate time vector
t = 0:1/fsamp:dur-1/fsamp;

% Generate amplitude and modulation index envelopes
A = bellenv(tau, dur, fsamp);
I = Io * bellenv(tau, dur, fsamp);

% FM synthesis
xx = A .* cos(2*pi*ff(1)*t + I.*sin(2*pi*ff(2)*t));

end

%% 4.3
close all
caseNum = 6;

if caseNum == 1
% Parameters for case 1
ff = [110 220];
Io = 10;
tau = 2;
dur = 6;
fsamp = 11025;
elseif caseNum == 2
% Parameters for case 2
ff = [220 440];
Io = 5;
tau = 2;
dur = 6;
fsamp = 11025;
elseif caseNum == 3
% Parameters for case 3
ff = [110 220];
Io = 10;
tau = 12;
dur = 3;
fsamp = 11025;
elseif caseNum == 4
% Parameters for case 4
ff = [110 220];
Io = 10;
tau = 0.3;
dur = 3;
fsamp = 11025;
elseif caseNum == 5
% Parameters for case 5
ff = [250 350];
Io = 5;
tau = 2;
dur = 5;
fsamp = 11025;
elseif caseNum == 6
% Parameters for case 6
ff = [250 350];
Io = 3;
tau = 1;
dur = 5;
fsamp = 11025;
end

% Generate bell sound
xx = bell(ff, Io, tau, dur, fsamp);

% a) Play sound
soundsc(xx, fsamp);

% b) "note" frequency
f0 = gcd(ff(1), ff(2));
t = 0:1/fsamp:dur-1/fsamp;
soundsc(sin(2*pi*f0*dur*t), fsamp)

% c) instantaneous frequency vs time
t = (0:length(xx)-1)/fsamp;

I = Io*exp(-t/tau);

fi = ff(1) + I*ff(2).*cos(2*pi*ff(2)*t) ...
    - (I/tau)/(2*pi).*sin(2*pi*ff(2)*t);

figure;
plot(t, fi);
xlabel('Time (s)');
ylabel('Instantaneous Frequency (Hz)');
title('Instantaneous Frequency vs Time');
grid on;

% d) spectrogram
figure;
spectrogram(xx, hamming(512), 384, 2048, fsamp, 'yaxis');
title('Bell Sound Spectrogram');
colorbar;

% e) entire signal and envelope
A = bellenv(tau, dur, fsamp);

figure;
plot(t, xx);
hold on;
plot(t, A, 'r', 'LineWidth', 1);
plot(t, -A, 'r', 'LineWidth', 3);
xlabel('Time (s)');
ylabel('Amplitude');
title('Bell Signal and Amplitude Envelope');
legend('Bell Signal', 'Amplitude Envelope');
grid on;

% f) subsampling
mid = round(length(xx)/2);
N = 100;
% 
idx = mid-N/2:mid+N/2-1;
% 
figure;
subplot(1,2,1)
plot(t(idx), xx(idx));
xlabel('Time (s)');
ylabel('Amplitude');
title('100 Samples from Middle of Bell Signal');
grid on;
% Generate time vector
t = (0:length(xx)-1)/fsamp;

% Calculate instantaneous frequency
I = Io*exp(-t/tau);

fi = ff(1) + I*ff(2).*cos(2*pi*ff(2)*t) ...
    - (I/tau)/(2*pi).*sin(2*pi*ff(2)*t);

% Select 100 samples around the middle
mid = round(length(xx)/2);
idx = mid-49:mid+50;

% Plot instantaneous frequency
subplot(1,2,2)
plot(t(idx), fi(idx), 'b.-');
xlabel('Time (s)');
ylabel('Frequency (Hz)');
title('Instantaneous Frequency of 100 Middle Samples');
grid on;