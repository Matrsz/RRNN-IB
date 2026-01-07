import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import odeint

# Parameters
V_Na = 50
V_K = -77
V_l = -54.4
g_Na = 120
g_K = 36
g_l = 0.3
C = 1
# Rate functions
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



# Input current (uA/cm^2)
I = 20.0

# Initial conditions: [V, m, h, n]
y0 = [-65, 0.05, 0.6, 0.32]


# Solve ODE
import numpy as np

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


def I_f_curve(Ivalues):
    fs = np.zeros(len(Ivalues))
    for j, I in enumerate(Ivalues):
        solution = odeint(HH, y0, t, args=(I,))
        V = solution[:, 0]
        fs[j] = calculate_firing_frequency(V, t)
    return fs

def HH(y, t, I_ext):
    V, m, h, n = y
    dVdt = (I_ext - g_Na * m**3 * h * (V - V_Na) - g_K * n**4 * (V - V_K) - g_l * (V - V_l)) / C
    dmdt = (x_inf('m', V) - m) / tau_x('m', V)
    dhdt = (x_inf('h', V) - h) / tau_x('h', V)
    dndt = (x_inf('n', V) - n) / tau_x('n', V)
    return [dVdt, dmdt, dhdt, dndt]

def HH_approx1(y, t, I_ext):
    V, h, n = y
    dVdt = (I_ext - g_Na * x_inf('m', V)**3 * h * (V - V_Na) - g_K * n**4 * (V - V_K) - g_l * (V - V_l)) / C
    dhdt = (x_inf('h', V) - h) / tau_x('h', V)
    dndt = (x_inf('n', V) - n) / tau_x('n', V)
    return [dVdt, dhdt, dndt]

def HH_approx2(y, t, I_ext, constant):
    V, n = y
    dVdt = (I_ext - g_Na * x_inf('m', V)**3 * (constant- n) * (V - V_Na) - g_K * n**4 * (V - V_K) - g_l * (V - V_l)) / C
    dndt = (x_inf('n', V) - n) / tau_x('n', V)
    return [dVdt, dndt]

y0 = [-65, 0.05, 0.6, 0.32]
y0_a1 = [-65, 0.6, 0.32]
y0_a2 = [-65, 0.32]

# Time points (ms)
t = np.arange(0, 100, 0.001)
t_noapprox = np.arange(0, 100, 0.00001)
def I_f_curve(Ivalues):
    fs = np.zeros(len(Ivalues))
    fs_a1 = np.zeros(len(Ivalues))
    fs_a2 = np.zeros(len(Ivalues))
    for j, I in enumerate(Ivalues):
        solution = odeint(HH, y0, t_noapprox, args=(I,))
        fs[j] = calculate_firing_frequency(solution[:, 0], t_noapprox)
        solution = odeint(HH_approx1, y0_a1, t, args=(I,))
        fs_a1[j] = calculate_firing_frequency(solution[:, 0], t)
        solution = odeint(HH_approx2, y0_a2, t, args=(I, y0[2]+y0[3]))
        fs_a2[j] = calculate_firing_frequency(solution[:, 0], t)
    return fs, fs_a1, fs_a2

I_values = np.linspace(0, 50, 50)  # input currents (uA/cm^2)

fs, fs_a1, fs_a2 = I_f_curve(I_values)

plt.plot(I_values, fs, label='Original HH Model')
plt.plot(I_values, fs_a1, label='Approximation 1')
plt.plot(I_values, fs_a2, label='Approximation 2')
plt.xlabel('Input Current (uA/cm^2)')
plt.ylabel('Firing Frequency (Hz)')
plt.title('F-I Curve')
plt.legend()
plt.show()
