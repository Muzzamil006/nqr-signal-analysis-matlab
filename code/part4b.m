% Part 4b: temperature dependence of the TNT lines and a linear model
dataDir = 'D:\CEP\CEP\data';
figDir  = 'D:\CEP\CEP';
[x, w, T] = loadNQR(dataDir);
[f, X] = nqrSpectrum(x, 4096);
band = [830e3 855e3];
K = 4;
T0 = 290;

F = zeros(K, numel(T));
for k = 1:numel(T)
    F(:,k) = nqrPeaks(f, X(:,k), band, K);
end

% Table 4.3: peak frequency against temperature and the shift per step
dF = diff(F, 1, 2);
total = F(:,end) - F(:,1);
disp(array2table([T(:) F'/1e3], 'VariableNames', {'T_K','line1_kHz','line2_kHz','line3_kHz','line4_kHz'}));
disp(table((1:K)', dF(:,1), dF(:,2), dF(:,3), dF(:,4), total, 'VariableNames', ...
    {'Line','d290_295_Hz','d295_300_Hz','d300_305_Hz','d305_310_Hz','total_Hz'}));

% Table 4.4: linear fit f_k(T) = f_k(T0) + c_k (T - T0) for each line
P = zeros(K, 2);
res = zeros(K, numel(T));
R2 = zeros(K, 1);
se = zeros(K, 1);
for k = 1:K
    P(k,:) = polyfit(T - T0, F(k,:), 1);
    res(k,:) = F(k,:) - polyval(P(k,:), T - T0);
    R2(k) = 1 - sum(res(k,:).^2) / sum((F(k,:) - mean(F(k,:))).^2);
    s = sqrt(sum(res(k,:).^2) / (numel(T) - 2));
    se(k) = s / sqrt(sum((T - mean(T)).^2));
end
c = P(:,1);
f0 = P(:,2);
disp(table((1:K)', c/1e3, se/1e3, f0/1e3, R2, max(abs(res), [], 2), ...
    'VariableNames', {'Line','c_kHz_per_K','SE_kHz_per_K','f_T0_kHz','R2','max_resid_Hz'}));

% Does a quadratic fit improve on the line?
sd1 = zeros(K, 1);
sd2 = zeros(K, 1);
a2 = zeros(K, 1);
for k = 1:K
    p2 = polyfit(T - T0, F(k,:), 2);
    r2 = F(k,:) - polyval(p2, T - T0);
    a2(k) = p2(1);
    sd1(k) = sqrt(sum(res(k,:).^2) / (numel(T) - 2));
    sd2(k) = sqrt(sum(r2.^2) / (numel(T) - 3));
end
disp(table((1:K)', a2, sd1, sd2, 'VariableNames', {'Line','quad_coef_Hz_per_K2','sd_linear_Hz','sd_quadratic_Hz'}));

% Figure 4.4: peak frequency against temperature with the linear fits
Tf = linspace(290, 310, 100);
Ff = zeros(K, numel(Tf));
for k = 1:K
    Ff(k,:) = polyval(P(k,:), Tf - T0);
end
figure;
h = plot(T, F'/1e3, 'o');
hold on;
set(gca, 'ColorOrderIndex', 1);
plot(Tf, Ff'/1e3, '-');
xticks(T); ylim([835 853]);
xlabel('Temperature (K)'); ylabel('Peak frequency (kHz)'); grid on;
legend(h, "Line " + string(1:K), 'Location', 'northeast', 'NumColumns', 2);
theme(gcf, "light");
exportgraphics(gcf, fullfile(figDir, 'fig_temp_fit.png'), 'Resolution', 300);

% Figure 4.5: residuals of the linear fits against the grid precision
half = 200e3 / 4096 / 2;
figure;
plot(T, res', 'o-');
yline(half, 'k--'); yline(-half, 'k--');
xticks(T); ylim([-50 75]);
xlabel('Temperature (K)'); ylabel('Residual (Hz)'); grid on;
legend("Line " + string(1:K), 'Location', 'northwest', 'NumColumns', 2);
theme(gcf, "light");
exportgraphics(gcf, fullfile(figDir, 'fig_temp_residuals.png'), 'Resolution', 300);
