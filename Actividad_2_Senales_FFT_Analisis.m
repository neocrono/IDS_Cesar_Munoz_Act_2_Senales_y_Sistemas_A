% fft_signals.m
% Genera señales elementales, calcula FFT, grafica magnitud y fase,
% y verifica linealidad y desplazamiento (uso de circshift).

clear; close all; clc;

%% Parámetros
fs = 1000;            % Hz
Ts = 1/fs;
T = 1;                % segundos
t = 0:Ts:T-Ts;
n = length(t);

%% Señales
f0 = 50;
x_sin = sin(2*pi*f0*t);

pulse_center = 0.5;
pulse_width = 0.1;
x_pulse = double(abs(t - pulse_center) <= pulse_width/2);

step_time = 0.3;
x_step = double(t >= step_time);

%% Mostrar en tiempo
figure('Name','Señales en tiempo');
subplot(3,1,1); plot(t,x_sin); grid on; title('Senoidal 50 Hz'); xlabel('t (s)');
subplot(3,1,2); plot(t,x_pulse); grid on; title('Pulso rectangular'); xlabel('t (s)');
subplot(3,1,3); plot(t,x_step); grid on; title('Escalón'); xlabel('t (s)');

%% FFT setup
Nfft = 2^nextpow2(n);
f = (-Nfft/2:Nfft/2-1)*(fs/Nfft);

%% Calcular y graficar FFT usando la función local (está al final)
[Xs_sin, mag_sin, ph_sin]   = compute_and_plot_fft(x_sin, Nfft, f, 'Senoidal 50 Hz');
[Xs_pulse, mag_pulse, ph_pulse] = compute_and_plot_fft(x_pulse, Nfft, f, 'Pulso rectangular');
[Xs_step, mag_step, ph_step] = compute_and_plot_fft(x_step, Nfft, f, 'Escalón');

%% Linealidad
x_sum = x_sin + x_pulse;
X_sum = fft(x_sum, Nfft);
X1 = fft(x_sin, Nfft);
X2 = fft(x_pulse, Nfft);
linearity_rel_error = norm(X_sum - (X1 + X2)) / norm(X_sum);
fprintf('Error relativo de linealidad: %.3e\n', linearity_rel_error);

%% Desplazamiento (usar circshift para propiedad DFT circular)
t0 = 0.01; % 10 ms
shift_samples = round(t0 * fs);
x_shift_circ = circshift(x_sin, [0 shift_samples]);

X_orig = fft(x_sin, Nfft);
X_shift_circ = fft(x_shift_circ, Nfft);

k = 0:(Nfft-1);
freqs = k * (fs / Nfft);
theoretical_phase = -2*pi * k * shift_samples / Nfft; % rad

phase_orig = unwrap(angle(X_orig));
phase_shift = unwrap(angle(X_shift_circ));
mag_orig = abs(X_orig);
mask = mag_orig > (max(mag_orig) * 1e-6);

measured_phase_diff = phase_shift(mask) - phase_orig(mask);
theoretical_phase_masked = theoretical_phase(mask);

phase_error_rms = sqrt(mean((measured_phase_diff - theoretical_phase_masked).^2));
fprintf('Error RMS fase (desplazamiento circular): %.3e rad\n', phase_error_rms);

%% Fin del script

% -------------------------
% Funciones locales (deben ir al final del archivo)
function [Xs, mag, ph] = compute_and_plot_fft(x, Nfft, f, label)
X = fft(x, Nfft);
Xs = fftshift(X);
mag = abs(Xs)/length(Xs);
ph = angle(Xs);
tol = max(mag)*1e-6;
ph(mag < tol) = 0;
figure('Name',['FFT - ' label]);
subplot(2,1,1); plot(f, mag); grid on; title([label ' - Magnitud']); xlabel('Frecuencia (Hz)');
subplot(2,1,2); plot(f, ph); grid on; title([label ' - Fase']); xlabel('Frecuencia (Hz)');
end