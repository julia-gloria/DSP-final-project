function [S, ff, tsec] = myspec(xx, fs, L, Nfft, hop)
% simple STFT, Hamming window done by hand
% default hop = L/2 (50% overlap, same as plotspec)
    if nargin < 5
        hop = floor(L/2);
    end
    xx = xx(:);
    n = (0:L-1)';
    win = 0.54 - 0.46*cos(2*pi*n/(L-1));
    nsec = floor((length(xx) - L)/hop) + 1;
    S = zeros(Nfft/2 + 1, nsec);
    tsec = zeros(1, nsec);
    for m = 1:nsec
        idx = (m-1)*hop + (1:L);
        X = fft(xx(idx).*win, Nfft);
        S(:, m) = X(1:Nfft/2 + 1);
        tsec(m) = ((m-1)*hop + L/2)/fs;     % midpoint time of section
    end
    ff = (0:Nfft/2)'*fs/Nfft;
end

function xline_(x)
% vertical dashed line (xline isn't in older versions)
    yl = ylim;
    plot([x x], yl, 'k--', 'HandleVisibility', 'off');
end