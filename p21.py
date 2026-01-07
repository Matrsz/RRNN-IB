import numpy as np
import matplotlib.pyplot as plt
from scipy.signal import correlate
from scipy.integrate import odeint

# Parámetros y funciones (usando los que ya tienes)
V_Na = 50
V_K = -77
V_l = -54.4
g_Na = 120
g_K = 36
g_l = 0.3
C = 1
tau = 3
s_inf = lambda V: 0.5 * (1 + np.tanh(V / 5))

a_fun = {
    'm': lambda V: 0.1 * (V + 40) / (1 - np.exp(-(V + 40) / 10)),
    'h': lambda V: 0.07 * np.exp(-(V + 65) / 20),
    'n': lambda V: 0.01 * (V + 55) / (1 - np.exp(-(V + 55) / 10))
}
b_fun = {
    'm': lambda V: 4 * np.exp(-(V + 65) / 18),
    'h': lambda V: 1 / (1 + np.exp(-(V + 35) / 10)),
    'n': lambda V: 0.125 * np.exp(-(V + 65) / 80)
}
x_inf = lambda x, V: a_fun[x](V) / (a_fun[x](V) + b_fun[x](V))
tau_x = lambda x, V: 1 / (a_fun[x](V) + b_fun[x](V))

I_syn = lambda g_syn, s_j, V_i, V_syn: -g_syn * s_j * (V_i - V_syn)

def coupled_HH(y, t, I_ext, g_syn, V_syn=0):
    V1, m1, h1, n1, V2, m2, h2, n2, s1, s2 = y
    I_syn1 = I_syn(g_syn, s2, V1, V_syn)
    I_syn2 = I_syn(g_syn, s1, V2, V_syn)

    dV1dt = (I_ext + I_syn1 - g_Na * m1**3 * h1 * (V1 - V_Na) - g_K * n1**4 * (V1 - V_K) - g_l * (V1 - V_l)) / C
    dmdt1 = (x_inf('m', V1) - m1) / tau_x('m', V1)
    dhdt1 = (x_inf('h', V1) - h1) / tau_x('h', V1)
    dndt1 = (x_inf('n', V1) - n1) / tau_x('n', V1)
    ds1dt = (s_inf(V2) - s1) / tau

    dV2dt = (I_ext + I_syn2 - g_Na * m2**3 * h2 * (V2 - V_Na) - g_K * n2**4 * (V2 - V_K) - g_l * (V2 - V_l)) / C
    dmdt2 = (x_inf('m', V2) - m2) / tau_x('m', V2)
    dhdt2 = (x_inf('h', V2) - h2) / tau_x('h', V2)
    dndt2 = (x_inf('n', V2) - n2) / tau_x('n', V2)
    ds2dt = (s_inf(V1) - s2) / tau

    return [dV1dt, dmdt1, dhdt1, dndt1, dV2dt, dmdt2, dhdt2, dndt2, ds1dt, ds2dt]

# Condiciones iniciales y parámetros
y0 = [-65, 0.05, 0.6, 0.32, 0, 0.05, 0.6, 0.32, 0, 0]
I_ext = 10  # uA/cm^2
t = np.arange(0, 200, 0.01)

# Función para graficar los potenciales de membrana
def plot_membrane_potentials(t, V1, V2, g_syn, ax, title):
    ax.plot(t, V1, label='Neurona 1')
    ax.plot(t, V2, label='Neurona 2')
    ax.set_xlabel('Tiempo (ms)')
    ax.set_ylabel('Potencial de Membrana (mV)')
    ax.set_title(title)
    ax.legend()
    ax.grid()

# Simulación para g_syn = 0.01
g_syn_001 = 0.01
solution_001 = odeint(coupled_HH, y0, t, args=(I_ext, g_syn_001, 0))
V1_001 = solution_001[:, 0]
V2_001 = solution_001[:, 4]

# Simulación para g_syn = 2
g_syn_2 = 2
solution_2 = odeint(coupled_HH, y0, t, args=(I_ext, g_syn_2, 0))
V1_2 = solution_2[:, 0]
V2_2 = solution_2[:, 4]

# Crear subplots
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10))

# Subplot para g_syn = 0.01
plot_membrane_potentials(t, V1_001, V2_001, g_syn_001, ax1, f'Dinámica de Dos Neuronas HH Conectadas (g_syn = {g_syn_001})')

# Subplot para g_syn = 2
plot_membrane_potentials(t, V1_2, V2_2, g_syn_2, ax2, f'Dinámica de Dos Neuronas HH Conectadas (g_syn = {g_syn_2})')

plt.tight_layout()
plt.show()

def calculate_firing_frequency(V, t, threshold=-20):
    # Detect spikes: find indices where V crosses threshold from below
    spike_indices = np.where((V[:-1] < threshold) & (V[1:] >= threshold))[0]
    spike_times = t[spike_indices]

    # Calculate ISIs (in ms)
    ISIs = np.diff(spike_times)

    # Calculate frequency (in Hz)
    if len(ISIs) > 0:
        avg_ISI = np.mean(ISIs)
        frequency = 1000 / avg_ISI  # Convert to Hz
    else:
        frequency = 0

    return frequency

def estimate_phase_lag(V1, V2, t):
    correlation = correlate(V1, V2, mode='same')
    lags = t - t[-1]/2
    return lags[np.argmax(correlation)]

def estimate_phase_lag_and_frequency(g_syn_values):
    phase_lags = []
    frequencies = []
    for g_syn in g_syn_values:
        # Simular el sistema
        y0 = [-65, 0.05, 0.6, 0.32, 0, 0.05, 0.6, 0.32, 0, 0]
        solution = odeint(coupled_HH, y0, t, args=(I_ext, g_syn, 0))
        V1 = solution[:, 0]
        V2 = solution[:, 4]

        phase_lags.append(estimate_phase_lag(V1, V2, t))
        frequencies.append(calculate_firing_frequency(V1, t))


    return np.array(phase_lags)*np.array(frequencies), np.array(frequencies)

# Valores de g_syn para probar
g_syn_values = np.linspace(0.005, 2, 20)

phase_lags, frequencies = estimate_phase_lag_and_frequency(g_syn_values)

# Graficar en dos subplots
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10))

# Subplot superior: Frecuencia de disparo
ax1.plot(g_syn_values, frequencies, marker='o', color='tab:red')
ax1.set_xlabel('Conductancia Sináptica ($g_{syn}$)')
ax1.set_ylabel('Frecuencia de Disparo (Hz)')
ax1.set_title('Frecuencia de Disparo en Función de $g_{syn}$')
ax1.grid()

# Subplot inferior: Desfasaje
ax2.plot(g_syn_values, phase_lags, marker='o', color='tab:blue')
ax2.set_xlabel('Conductancia Sináptica ($g_{syn}$)')
ax2.set_ylabel('Desfasaje (ms)')
ax2.set_title('Desfasaje en Función de $g_{syn}$')
ax2.grid()

plt.tight_layout()
plt.show()