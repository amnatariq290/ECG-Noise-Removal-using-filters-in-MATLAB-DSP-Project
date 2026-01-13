% --- Improved Synthetic ECG Signal ---

heart_rate_true = 75;              % bpm
rr_interval = 60/heart_rate_true;  % seconds

t = 0:1/fs:10;
ecg_signal = zeros(size(t));

for k = 1:round(10/rr_interval)
    peak_pos = round(k*rr_interval*fs);
    if peak_pos < length(t)
        ecg_signal(peak_pos) = 1;
    end
end

% Smooth ECG shape
% --- Manual Gaussian Window (NO TOOLBOX) ---

L = 15;                      % Window length
n_g = -(L-1)/2 : (L-1)/2;
sigma = 2;                   % Width control

gauss_window = exp(-(n_g.^2)/(2*sigma^2));
gauss_window = gauss_window / sum(gauss_window);   % Normalize

ecg_signal = conv(ecg_signal, gauss_window, 'same');


figure;
plot(t, ecg_signal);
grid on;
title('Improved Synthetic ECG Signal');
xlabel('Time (seconds)');
ylabel('Amplitude');

% --- step2 ADD NOISE TO ECG ---
noisy_ecg = ecg_signal ...
          + 0.5*randn(size(ecg_signal)) ...   % White Gaussian Noise
          + 0.3*sin(2*pi*50*t) ...             % 50 Hz Powerline noise
          + 0.5*sin(2*pi*0.5*t);                % Baseline drift

figure;
plot(t, noisy_ecg);
grid on;
title('Noisy ECG Signal');
xlabel('Time (seconds)');
ylabel('Amplitude');

% --- step 3 FIR LOW PASS FILTER ---
% --- MANUAL FIR LOW PASS FILTER (NO TOOLBOX) ---

N = 101;                % Filter length (odd number)
fc = 40;                % Cutoff frequency (Hz)

n = -(N-1)/2 : (N-1)/2;
h = 2*fc/fs * (sin(2*pi*fc*n/fs) ./ (2*pi*fc*n/fs));
h((N+1)/2) = 2*fc/fs;   % sinc ka center value handle karna


% Apply FIR filter using convolution
fir_output = conv(noisy_ecg, h, 'same');

figure;
plot(t, fir_output);
grid on;
title('ECG after Manual FIR Filtering');
xlabel('Time (seconds)');
ylabel('Amplitude');

% --- STEP 4 FFT ANALYSIS (Noise Detection) ---

L = length(noisy_ecg);
f = (0:L-1)*(fs/L);
fft_ecg = abs(fft(noisy_ecg));

figure;
plot(f, fft_ecg);
xlim([0 100]);
grid on;
title('FFT of Noisy ECG');
xlabel('Frequency (Hz)');
ylabel('Magnitude');

% --- STEP 5.1 FIR HIGH PASS FILTER (Baseline Removal) ---
% (No toolbox required)

N_hp = 101;           % Filter length
fc_hp = 0.7;          % Cutoff frequency (Hz)

n_hp = -(N_hp-1)/2 : (N_hp-1)/2;

% Ideal LOW pass
h_lp = 2*fc_hp/fs * (sin(2*pi*fc_hp*n_hp/fs) ./ (2*pi*fc_hp*n_hp/fs));
h_lp((N_hp+1)/2) = 2*fc_hp/fs;

% Convert LOW pass to HIGH pass
h_hp = -h_lp;
h_hp((N_hp+1)/2) = 1 - 2*fc_hp/fs;

% Apply filter
ecg_hp = conv(noisy_ecg, h_hp, 'same');

figure;
plot(t, ecg_hp);
grid on;
title('ECG after FIR High Pass Filter (Baseline Removed)');
xlabel('Time (seconds)');
ylabel('Amplitude');

% --- STEP 5.2 FIR BAND STOP FILTER (50 Hz Removal) ---

N_bs = 101;
f1 = 48;    % Lower cutoff
f2 = 52;    % Upper cutoff

n_bs = -(N_bs-1)/2 : (N_bs-1)/2;

h_lp1 = 2*f1/fs * (sin(2*pi*f1*n_bs/fs) ./ (2*pi*f1*n_bs/fs));
h_lp1((N_bs+1)/2) = 2*f1/fs;

h_lp2 = 2*f2/fs * (sin(2*pi*f2*n_bs/fs) ./ (2*pi*f2*n_bs/fs));
h_lp2((N_bs+1)/2) = 2*f2/fs;

h_bs = h_lp1 - h_lp2;
h_bs((N_bs+1)/2) = 1 + h_lp1((N_bs+1)/2) - h_lp2((N_bs+1)/2);

ecg_notch = conv(ecg_hp, h_bs, 'same');

figure;
plot(t, ecg_notch);
grid on;
title('ECG after FIR Band Stop Filter (50 Hz Removed)');
xlabel('Time (seconds)');
ylabel('Amplitude');

% --- STEP 6 Alternative Denoising (Moving Average) ---

windowSize = 5;
ecg_wavelet = movmean(ecg_notch, windowSize);

figure;
plot(t, ecg_wavelet);
grid on;
title('ECG after Moving Average Smoothing');
xlabel('Time (seconds)');
ylabel('Amplitude');

% --- STEP 7 IMPROVED MANUAL R PEAK DETECTION ---

signal = ecg_wavelet;

threshold = 0.5 * max(signal);
min_dist = round(0.7 * fs);   % ≥ 70 bpm upper limit control



locs = [];
pks  = [];

last_peak = -inf;

for i = 2:length(signal)-1
    if signal(i) > signal(i-1) && signal(i) > signal(i+1) ...
            && signal(i) > threshold ...
            && (i - last_peak) > min_dist

        locs = [locs i];
        pks  = [pks signal(i)];
        last_peak = i;
    end
end

figure;
plot(t, signal);
hold on;
plot(t(locs), pks, 'ro', 'MarkerSize', 8);
grid on;
title('Improved Manual R Peak Detection');
xlabel('Time (seconds)');
ylabel('Amplitude');

% --- STEP 8 HEART RATE CALCULATION ---

RR = diff(locs)/fs;
heart_rate = 60/mean(RR)


% --- STEP 9 Simple Performance Metrics ---

signal_power = mean(ecg_notch.^2);
noise_power  = mean((ecg_notch - ecg_wavelet).^2);

snr_simple = 10*log10(signal_power / noise_power)

RR = diff(locs)/fs;
figure;
stem(RR);
grid on;
title('RR Interval Variation');
xlabel('Beat Number');
ylabel('RR Interval (seconds)');
