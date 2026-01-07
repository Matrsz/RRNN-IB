import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import correlate
from pint import UnitRegistry
import os

# --- Inicializar sistema de unidades ---
u = UnitRegistry()
Q_ = u.Quantity

fig_size = (4.8,3)

# --- Leer datos ---
spikes_data = np.loadtxt("spikes.dat")
stimulus_data = np.loadtxt("stimulus.dat")

t_stim = Q_(stimulus_data[:-1, 0], u.ms)
x_stim = stimulus_data[:-1, 1]

dt = (t_stim[1] - t_stim[0])
print(f"dt = {dt}")

# --- Funciones auxiliares ---
def realization_ISI(row, ts=Q_(0.1, u.ms)):
    indices = np.where(row != 0)[0]
    return np.diff(indices) * ts

def all_ISI(spikes, ts=Q_(0.1, u.ms)):
    return np.concatenate([realization_ISI(row, ts) for row in spikes])

def num_spikes(spikes):
    return np.sum(spikes != 0, axis=1)

# --- Calcular ISIs y número de spikes ---
isis = all_ISI(spikes_data)
nspikes = num_spikes(spikes_data)

isis_vals = np.array([isi.m for isi in isis])
cv = np.std(isis_vals) / np.mean(isis_vals)
fano = np.var(nspikes) / np.mean(nspikes)

print(f"Coeficiente de variabilidad (CV) = {cv:.3f}")
print(f"Factor de Fano (FF) = {fano:.3f}")
print(f"Es de renewal? FF = {fano:.3f} vs CV² = {cv**2:.3f}")

# --- Histograma de ISIs ---
fig, ax = plt.subplots(figsize=(3.6, 2.4))
ax.hist(isis_vals, bins=30, density=True, edgecolor='black')
ax.set_xlabel("Inter-spike interval [ms]")
ax.set_ylabel("Densidad")
plt.tight_layout()
plt.savefig("p3/pics/hist_isis.png", bbox_inches="tight")

# --- Histograma de número de spikes ---
fig, ax = plt.subplots(figsize=(3.6, 2.4))
ax.hist(nspikes, bins=30, density=True, edgecolor='black')
ax.set_xlabel("Número de spikes")
ax.set_ylabel("Densidad")
plt.tight_layout()
plt.savefig("p3/pics/hist_numspikes.png", bbox_inches="tight")


# --- Funciones de tasa ---
def time_dependent_rate(spikes, time, window):
    dt = (time[1] - time[0])
    window_len = int((window / dt).m)
    rate_vals = np.zeros(len(time))
    window_seconds = window.to(u.s).m

    for n in range(len(time)):
        start = max(0, n - window_len)
        rate_vals[n] = np.sum(spikes[start:n] != 0) / window_seconds

    return Q_(rate_vals, 1/u.s).to(u.Hz)

def time_dependent_rate_average(spikes, time, window):
    rate = Q_(np.zeros(len(time)), u.Hz)
    for row in spikes:
        rate += time_dependent_rate(row, time, window)
    return rate / spikes.shape[0]

# --- Calcular tasa ---
window = Q_(80, u.ms)
rate = time_dependent_rate_average(spikes_data, t_stim, window)

# --- Transitorio ---
transient_samples = int((window / dt).m)
transient_time = t_stim[transient_samples]
print(f"Tiempo transitorio: {transient_time:.2f}")
stationary_samples = len(t_stim) - transient_samples

stationary_rate = rate[-stationary_samples:]
stationary_stim = x_stim[-stationary_samples:]
stationary_t = t_stim[-stationary_samples:]

# --- Estímulo y tasa ---
fig, axs = plt.subplots(2, 1, figsize=fig_size, sharex=True)

# --- Estímulo ---
axs[0].plot(t_stim.m, x_stim, color='gray', alpha=0.6, label="")
axs[0].plot(stationary_t.m, stationary_stim, color='black')
axs[0].set_ylabel("Estímulo")
axs[0].legend(frameon=False)

# --- Tasa ---
axs[1].plot(t_stim.m, rate.m, color='gray', alpha=0.6)
axs[1].plot(stationary_t.m, stationary_rate.m, color='black')
axs[1].set_ylabel("Tasa [Hz]")
axs[1].set_xlabel("Tiempo [ms]")

# --- Limitar eje y al rango estacionario ---
ymin, ymax = np.min(stationary_rate.m), np.max(stationary_rate.m)
axs[1].set_ylim(ymin - 0.05*(ymax - ymin), ymax + 0.05*(ymax - ymin))

plt.tight_layout()
plt.savefig("p3/pics/tasa_y_estimulo.png", bbox_inches="tight")


# --- Filtro ---
x = stationary_stim - np.mean(stationary_stim)
r = stationary_rate.m - np.mean(stationary_rate.m)
h_full = correlate(r, x, mode='full') / np.sum(x**2)
lags = np.arange(-len(x) + 1, len(x)) * dt

positive_lags = lags.m >= 0
h_causal = h_full[positive_lags]
lags_causal = lags[positive_lags]

fig, axs = plt.subplots(1, 1, figsize= (4.8,2.4))

axs.plot(lags_causal.m, h_causal, color='black')
#axs.set_title("Parte causal h(τ ≥ 0)")
axs.set_xlabel(f"Retardo [{lags.u:~}]")
axs.set_ylabel("Respuesta al impulso")
axs.grid(True, alpha=0.3)
#axs.set_xlim(0, 500)

plt.tight_layout()
plt.savefig("p3/pics/filtro_causal.png", bbox_inches="tight")

# --- Respuesta en frecuencia del filtro causal ---
from scipy.fft import fft, fftfreq, fftshift

# FFT del filtro (magnitud y fase)
H = fft(h_causal)*dt.to(u.s).m
freqs = fftfreq(len(H), d=dt.to(u.s).m)  # frecuencias en Hz
H_shift = fftshift(H)
freqs_shift = fftshift(freqs)

# Magnitud y fase
mag = np.abs(H_shift)
phase = np.angle(H_shift)

# --- Gráficos ---
fig, axs = plt.subplots(2, 1, figsize=fig_size, sharex=True)

axs[0].plot(freqs_shift, mag, color='black')
axs[0].set_ylabel("Módulo")
axs[0].set_xlim(0, 200)  # solo mitad positiva
#axs[0].set_yscale('log')
axs[0].grid(True, alpha=0.3)

axs[1].plot(freqs_shift, phase, color='black')
axs[1].set_xlabel("Frecuencia [Hz]")
axs[1].set_ylabel("Fase [rad]")
axs[1].set_xlim(0, 200)
axs[1].grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig("p3/pics/filtro_frecuencia.png", bbox_inches="tight")


# --- Máximo del filtro ---
i_max = np.argmax(h_causal)
print(f"Máximo de h_causal: τ = {lags_causal[i_max]:.2f}, valor = {h_causal[i_max]:.4f}")

# --- Raster plot + estímulo ---
fig, axs = plt.subplots(2, 1, figsize=fig_size, sharex=True)

# Estímulo
axs[0].plot(t_stim.m, x_stim, color='black', lw=1)
axs[0].set_ylabel("Estímulo")

# Raster de spikes
n_show = max(10, spikes_data.shape[0])  # mostrar hasta 10 neuronas
for i in range(n_show):
    spike_times = t_stim[np.where(spikes_data[i] != 0)[0]]
    axs[1].vlines(spike_times.m, i + 0.5, i + 1.5, color='black', lw=0.6)

#axs[1].set_yticks([])
#axs[1].set_yticklabels([f"#{i+1}" for i in range(n_show)])
axs[1].set_xlabel("Tiempo [ms]")
axs[1].set_ylabel("Neurona")

plt.tight_layout()
plt.savefig("p3/pics/estimulo_y_spikes.png", bbox_inches="tight")
plt.close()
