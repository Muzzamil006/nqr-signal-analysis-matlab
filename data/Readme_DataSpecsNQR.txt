This folder conatians NQR data sets for the CEP.

- Data_withNQR_TempXK = noisy data with NQR signal measured at temperature X Kelvin
- Data_withoutNQR = only noise data

Measurement Parameters

- Sampling Frequency (Fs) = 200 KHz
- Excitation Frequency (Fe) = 841.5 KHz

Frequency-Domain Plotting Hint

X-axis in frequency plot would be 

Fe + Fs*((-n/2):(n/2)-1)/n

where n is the number of FFT points.