function [f, X] = nqrSpectrum(x, N)
% Zero-padded, centred FFT of each column of x, on the RF frequency axis (Hz)
Fs = 200e3;
Fe = 841.5e3;
X = fftshift(fft(x, N), 1);
f = Fe + Fs*((-N/2):(N/2)-1).'/N;
end
