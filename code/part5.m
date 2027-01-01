% Part 5: add RF interference to the TNT signal and remove it with complex notch filters
dataDir = 'D:\CEP\CEP\data';
figDir  = 'D:\CEP\CEP';
Fs = 200e3;
Fe = 841.5e3;
[x, w, T] = loadNQR(dataDir);
n = (0:255).';
K = 4;
band = [830e3 855e3];
col = 3;

% Added interference: three undamped tones outside the TNT band
fi = [805e3 868e3 890e3];
amp = [1.0 0.8 0.6];
s = zeros(256, 1);
for i = 1:numel(fi)
    s = s + amp(i) * exp(1j*2*pi*(fi(i) - Fe)*n/Fs);
end
xi = x + s;

% Cascade of first-order complex notches: two on the real RFI groups, three on the added tones
fn = [775e3; 805e3; 868e3; 890e3; 908e3];
r  = [0.8; 0.9; 0.9; 0.9; 0.8];
z0 = exp(1j*2*pi*(fn - Fe)/Fs);
p0 = r .* z0;
b = 1;
a = 1;
for i = 1:numel(fn)
    b = conv(b, [1 -z0(i)]);
    a = conv(a, [1 -p0(i)]);
end
b = prod((1 + r)/2) * b;
y = filter(b, a, xi);

[f, X0] = nqrSpectrum(x, 4096);
[~, Xi] = nqrSpectrum(xi, 4096);
[~, Y] = nqrSpectrum(y, 4096);
H = fftshift(fft(b(:), 4096) ./ fft(a(:), 4096));

% Figure 5.1: pole-zero plot
figure;
zplane(z0, p0);
theme(gcf, "light");
exportgraphics(gcf, fullfile(figDir, 'fig_pole_zero.png'), 'Resolution', 300);

% Figure 5.2: magnitude response on the RF axis
figure;
plot(f/1e3, 20*log10(abs(H)));
xline(830, 'k--'); xline(855, 'k--');
xlabel('Frequency (kHz)'); ylabel('|H(f)| (dB)'); grid on;
theme(gcf, "light");
exportgraphics(gcf, fullfile(figDir, 'fig_filter_response.png'), 'Resolution', 300);

% Figure 5.3: spectra before and after filtering (300 K)
figure;
plot(f/1e3, abs(Xi(:,col)), f/1e3, abs(Y(:,col)));
xlabel('Frequency (kHz)'); ylabel('|X(f)|'); grid on;
legend('TNT + noise + interference', 'After filter');
theme(gcf, "light");
exportgraphics(gcf, fullfile(figDir, 'fig_filter_spectra.png'), 'Resolution', 300);

% Figure 5.4: TNT band, original data and filtered output
figure;
plot(f/1e3, abs(X0(:,col)), f/1e3, abs(Y(:,col)));
xlim([830 855]);
xlabel('Frequency (kHz)'); ylabel('|X(f)|'); grid on;
legend('Original TNT + noise', 'After filter');
theme(gcf, "light");
exportgraphics(gcf, fullfile(figDir, 'fig_filter_tnt_band.png'), 'Resolution', 300);

% Table 5.1: interference peak before and after (300 K)
before = zeros(numel(fn), 1);
after = zeros(numel(fn), 1);
for i = 1:numel(fn)
    win = abs(f - fn(i)) <= 5e3;
    before(i) = max(abs(Xi(win, col)));
    after(i) = max(abs(Y(win, col)));
end
disp(table(fn/1e3, before, after, 20*log10(after./before), ...
    'VariableNames', {'f_kHz','peak_before','peak_after','change_dB'}));

% Table 5.2: do the TNT lines survive? (original data against filtered output, all temperatures)
F0 = zeros(K, numel(T)); A0 = F0; F1 = F0; A1 = F0;
for k = 1:numel(T)
    [F0(:,k), A0(:,k)] = nqrPeaks(f, X0(:,k), band, K);
    [F1(:,k), A1(:,k)] = nqrPeaks(f, Y(:,k), band, K);
end
disp(table((1:K)', F0(:,col)/1e3, F1(:,col)/1e3, A0(:,col), A1(:,col), A1(:,col)./A0(:,col), ...
    'VariableNames', {'Line','f_orig_kHz','f_filt_kHz','A_orig','A_filt','A_ratio'}));
disp(table(max(abs(F1(:) - F0(:))), min(A1(:)./A0(:)), max(A1(:)./A0(:)), ...
    'VariableNames', {'max_freq_change_Hz','min_A_ratio','max_A_ratio'}));

inBand = f >= band(1) & f <= band(2);
disp(table(min(abs(H(inBand))), max(abs(H(inBand))), 'VariableNames', {'min_gain_TNT_band','max_gain_TNT_band'}));

% Effect on the SNR of Part 4a (filter applied to the original records and the noise-only record)
yx = filter(b, a, x);
yw = filter(b, a, w);
Pn = mean(abs(yw).^2);
Px = mean(abs(yx).^2);
disp(table(T(:), 10*log10((Px(:) - Pn)/Pn), 'VariableNames', {'T_K','SNR_after_dB'}));
