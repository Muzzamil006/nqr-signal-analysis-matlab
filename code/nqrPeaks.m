function [fp, Ap, phip] = nqrPeaks(f, X, band, K)
% K largest peaks of |X| within band = [fmin fmax] (Hz), sorted by frequency
% fp: frequency (Hz), Ap: magnitude, phip: phase (rad)
in = f >= band(1) & f <= band(2);
fb = f(in);
Xb = X(in);
[~, loc] = findpeaks(abs(Xb), 'SortStr', 'descend', 'NPeaks', K);
loc = sort(loc);
fp = fb(loc);
Ap = abs(Xb(loc));
phip = angle(Xb(loc));
end
