using DifferentialEquations
using Plots
using Statistics
using Unitful

# --- Parámetros del modelo HH (con unidades) ---
V_Na = 50.0u"mV"
V_K  = -77.0u"mV"
V_l  = -54.4u"mV"
g_Na = 120.0u"mS/cm^2"
g_K  = 36.0u"mS/cm^2"
g_l  = 0.3u"mS/cm^2"
C    = 1.0u"μF/cm^2"

# --- Diccionarios de funciones alfa y beta ---
α = Dict(
    :m => (V -> 0.1 / u"ms*mV" * (V + 40u"mV") / (1 - exp(-(V + 40u"mV") / (10u"mV")))),
    :h => (V -> 0.07 / u"ms" * exp(-(V + 65u"mV") / (20u"mV"))),
    :n => (V -> 0.01 / u"ms*mV" * (V + 55u"mV") / (1 - exp(-(V + 55u"mV") / (10u"mV"))))
)

β = Dict(
    :m => (V -> 4.0 / u"ms" * exp(-(V + 65u"mV") / (18u"mV"))),
    :h => (V -> 1.0 / u"ms" / (1 + exp(-(V + 35u"mV") / (10u"mV")))),
    :n => (V -> 0.125 / u"ms" * exp(-(V + 65u"mV") / (80u"mV")))
)

# --- Funciones auxiliares ---
x_inf(x::Symbol, V) = α[x](V) / (α[x](V) + β[x](V))
tau_x(x::Symbol, V) = 1.0 / (α[x](V) + β[x](V))   # devuelve unidades de tiempo (ms)

# --- Modelo Hodgkin-Huxley ---
function HH!(du, u, p, t)
    V, m, h, n = u
    I_ext = p[1]
    
    dV = (I_ext -
          g_Na * m^3 * h * (V - V_Na) -
          g_K * n^4 * (V - V_K) -
          g_l * (V - V_l)) / C
    du[1] = dV
    du[2] = (x_inf(:m, V) - m) / tau_x(:m, V)
    du[3] = (x_inf(:h, V) - h) / tau_x(:h, V)
    du[4] = (x_inf(:n, V) - n) / tau_x(:n, V)
end

function HH_a1!(du, u, p, t)
    V, h, n = u
    I_ext = p[1]
    
    dV = (I_ext -
          g_Na * x_inf(:m, V)^3 * h * (V - V_Na) -
          g_K * n^4 * (V - V_K) -
          g_l * (V - V_l)) / C
    du[1] = dV
    du[2] = (x_inf(:h, V) - h) / tau_x(:h, V)
    du[3] = (x_inf(:n, V) - n) / tau_x(:n, V)
end

function HH_a2!(du, u, p, t)
    V, h = u
    I_ext = p[1]
    cte = p[2]
    
    dV = (I_ext -
          g_Na * x_inf(:m, V)^3 * h * (V - V_Na) -
          g_K * (cte-h)^4 * (V - V_K) -
          g_l * (V - V_l)) / C
    du[1] = dV
    du[2] = (x_inf(:h, V) - h) / tau_x(:h, V)
end

# --- Detección de spikes y cálculo de frecuencia ---
function calculate_firing_frequency(V, t; threshold = -20.0u"mV")
    spikes = findall((V[1:end-1] .< threshold) .& (V[2:end] .>= threshold))
    spike_times = t[spikes]
    if length(spike_times) < 2
        return 0.0
    end
    ISIs = diff(spike_times)
    return 1000 / mean(ISIs / u"ms")  # Hz
end

# --- Curva F-I ---
function I_f_curve(Ivalues)
    fs = zeros(length(Ivalues))
    fs_1 = zeros(length(Ivalues))
    fs_2 = zeros(length(Ivalues))
    y0 = [-65.0u"mV", 0.05u"1", 0.6u"1", 0.32u"1"]

    tspan = (0.0u"ms", 50.0u"ms")
    
    for (j, I_ext) in enumerate(Ivalues)
        prob = ODEProblem(HH!, y0, tspan, [I_ext])
        sol = solve(prob, Euler(), dt = 0.01u"ms")
        V = sol[1, :]
        t = sol.t
        fs[j] = calculate_firing_frequency(V, t)
        
        prob = ODEProblem(HH_a1!, y0[[1 3 4]], tspan, [I_ext])
        sol = solve(prob, Euler(), dt = 0.01u"ms")
        V = sol[1, :]
        t = sol.t
        fs_1[j] = calculate_firing_frequency(V, t)
        
        prob = ODEProblem(HH_a2!, y0[[1 3]], tspan, [I_ext, y0[3]+y0[4]])
        sol = solve(prob, Euler(), dt = 0.01u"ms")
        V = sol[1, :]
        t = sol.t
        fs_2[j] = calculate_firing_frequency(V, t)
    end
    return fs, fs_1, fs_2
end

# --- Corrientes de entrada ---
I_values = LinRange(0.0u"μA/cm^2", 50.0u"μA/cm^2", 30)
freqs, freqs_1, freqs_2 = I_f_curve(I_values)

# --- Gráfico F-I ---
plot(I_values ./ u"μA/cm^2", freqs,
     xlabel = "Corriente de entrada (μA/cm²)",
     ylabel = "Frecuencia de disparo (Hz)",
     title = "Curva F–I (Modelo Hodgkin–Huxley con Unitful)",
     label = "Modelo HH", lw = 2)

plot!(I_values ./ u"μA/cm^2", freqs_1,
     xlabel = "Corriente de entrada (μA/cm²)",
     ylabel = "Frecuencia de disparo (Hz)",
     title = "Curva F–I (Modelo Hodgkin–Huxley con Unitful)",
     label = "Approx 1", lw = 2)

plot!(I_values ./ u"μA/cm^2", freqs_2,
     xlabel = "Corriente de entrada (μA/cm²)",
     ylabel = "Frecuencia de disparo (Hz)",
     title = "Curva F–I (Modelo Hodgkin–Huxley con Unitful)",
     label = "Approx 2", lw = 2)