function [xx,tt] = mychirp( f1, f2, dur, fsamp )
%MYCHIRP generate a linear-FM chirp signal
%
% usage: xx = mychirp( f1, f2, dur, fsamp )
%
% f1 = starting frequency
% f2 = ending frequency
% dur = total time duration
% fsamp = sampling frequency (OPTIONAL: default is 11025)
%
% xx = (vector of) samples of the chirp signal
% tt = vector of time instants for t=0 to t=dur
%
if( nargin < 4 ) %-- Allow optional input argument
    fsamp = 11025;
end

dt = 1/fsamp;
tt = 0 : dt : dur;

% psi(t) = 2*pi*mu*t^2 + 2*pi*f1*t  ->  fi(t) = 2*mu*t + f1
% want fi(dur) = f2, so 2*mu*dur = f2 - f1
mu = (f2 - f1)/(2*dur);

psi = 2*pi*(mu*tt.*tt + f1*tt);
xx = real( exp(1j*psi) );       % amplitude 1, phase 0
end
