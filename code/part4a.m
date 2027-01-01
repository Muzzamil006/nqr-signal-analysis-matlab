% Part 4a: spectra, TNT peak table and SNR of the measured NQR data
dataDir = 'D:\semester 3\SNS\CEP\data';
figDir  = 'D:\semester 3\SNS\CEP';
[x, w, T] = loadNQR(dataDir);

% Figure 4.1: full spectra, zero-padded to 4096 points
[f, X] = nqrSpectrum([x w], 4096);
figure;
plot(f/1e3, abs(X));
xlabel('Frequency (kHz)'); ylabel('|X(f)|'); grid on;
legend([compose("%d K", T), "Noise only"]);
theme(gcf, "light");
exportgraphics(gcf, fullfile(figDir, 'fig_full_spectrum.png'), 'Resolution', 300);

% Figure 4.2: TNT band
figure;
plot(f/1e3, abs(X));
xlim([830 855]);
xlabel('Frequency (kHz)'); ylabel('|X(f)|'); grid on;
legend([compose("%d K", T), "Noise only"]);
theme(gcf, "light");
exportgraphics(gcf, fullfile(figDir, 'fig_tnt_band.png'), 'Resolution', 300);

% Figure 4.3: raw bins vs zero-padded, 290 K
[f1, X1] = nqrSpectrum(x(:,1), 256);
[f2, X2] = nqrSpectrum(x(:,1), 4096);
figure;
plot(f2/1e3, abs(X2), 'b', f1/1e3, abs(X1), 'ro-');
xlim([830 855]);
xlabel('Frequency (kHz)'); ylabel('|X(f)|'); grid on;
legend('N = 4096', 'N = 256 (raw bins)');
theme(gcf, "light");
exportgraphics(gcf, fullfile(figDir, 'fig_zero_padding.png'), 'Resolution', 300);

% Table 4.1: TNT lines (frequency, relative amplitude, phase)
band = [830e3 855e3];          % TNT band (Hz)
K = 4;                          % number of TNT lines
[f, X] = nqrSpectrum(x, 4096);

F = zeros(K, numel(T));  A = F;  P = F;
for k = 1:numel(T)
    [F(:,k), A(:,k), P(:,k)] = nqrPeaks(f, X(:,k), band, K);
end
Arel = A ./ max(A);             % relative to strongest line at each T

tbl = table(repelem(T(:), K), repmat((1:K)', numel(T), 1), ...
    F(:)/1e3, Arel(:), rad2deg(P(:)), ...
    'VariableNames', {'T_K', 'Line', 'f_kHz', 'A_rel', 'phase_deg'});
disp(tbl);

% Table 4.2: SNR from the noise-only record
Px = mean(abs(x).^2);           % power of each with-NQR record (signal + noise), 1x5
Pn = mean(abs(w).^2);           % noise power from the noise-only record
SNR_dB = 10*log10((Px - Pn) / Pn);

snrTbl = table(T(:), Px(:), SNR_dB(:), ...
    'VariableNames', {'T_K', 'P_withNQR', 'SNR_dB'});
disp(snrTbl);
fprintf('Noise power Pn = %.4f\n', Pn);
