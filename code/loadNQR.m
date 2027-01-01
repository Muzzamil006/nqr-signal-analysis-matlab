function [x, w, T] = loadNQR(dataDir)
% x: 256x5 complex, one column per temperature in T (K)
% w: 256x1 complex, noise-only measurement
T = 290:5:310;
x = zeros(256, numel(T));
for k = 1:numel(T)
    s = load(fullfile(dataDir, sprintf('Data_withNQR_Temp%dK.mat', T(k))));
    x(:, k) = s.withNQR;
end
s = load(fullfile(dataDir, 'Data_withoutNQR.mat'));
w = s.withoutNQR;
end
