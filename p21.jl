using DifferentialEquations
using Unitful
using Plots
using Statistics

# ==== Parámetros con unidades ====
V_Na = 50u"mV"
V_K  = -77u"mV"
V_l  = -54.4u"mV"

g_Na = 120u"mS/cm^2"
g_K  = 36u"mS/cm^2"
g_l  = 0.3u"mS/cm^2"
C    = 1u"μF/cm^2"

τ = 3u"ms"

# ==== Funciones auxiliares ====
s_inf(V) = 0.5 * (1 + tanh(V / (5u"mV")))

α = Dict(
    :m => V -> 0.1 / u"ms*mV" * (V + 40u"mV") / (1 - exp(-(V + 40u"mV") / (10u"mV"))),
    :h => V -> 0.07 / u"ms" * exp(-(V + 65u"mV") / (20u"mV")),
    :n => V -> 0.01 / u"ms*mV" * (V + 55u"mV") / (1 - exp(-(V + 55u"mV") / (10u"mV")))
)

β = Dict(
    :m => V -> 4 / u"ms" * exp(-(V + 65u"mV") / (18u"mV")),
    :h => V -> 1 / u"ms" * (1 / (1 + exp(-(V + 35u"mV") / (10u"mV")))),
    :n => V -> 0.125 / u"ms" * exp(-(V + 65u"mV") / (80u"mV"))
)

x_inf(x, V) = α[x](V) / (α[x](V) + β[x](V))
τ_x(x, V)   = 1 / (α[x](V) + β[x](V))

I_syn(g_syn, s_j, V_i, V_syn) = -g_syn * s_j * (V_i - V_syn)

# ==== Ecuaciones diferenciales ====
function coupled_HH!(du, u, p, t)
    I_ext, g_syn, V_syn = p
    V1, m1, h1, n1, V2, m2, h2, n2, s1, s2 = u

    # --- Corrientes sinápticas ---
    I_syn1 = I_syn(g_syn, s2, V1, V_syn)  # corriente de la sinapsis 2→1
    I_syn2 = I_syn(g_syn, s1, V2, V_syn)  # corriente de la sinapsis 1→2

    # --- Dinámica de la neurona 1 ---
    dV1 = (I_ext + I_syn1 -
           g_Na * m1^3 * h1 * (V1 - V_Na) -
           g_K * n1^4 * (V1 - V_K) -
           g_l * (V1 - V_l)) / C

    dm1 = (x_inf(:m, V1) - m1) / τ_x(:m, V1)
    dh1 = (x_inf(:h, V1) - h1) / τ_x(:h, V1)
    dn1 = (x_inf(:n, V1) - n1) / τ_x(:n, V1)
    ds1 = (s_inf(V2) - s1) / τ     # sinapsis de la neurona 2 sobre la 1

    # --- Dinámica de la neurona 2 ---
    dV2 = (I_ext + I_syn2 -
           g_Na * m2^3 * h2 * (V2 - V_Na) -
           g_K * n2^4 * (V2 - V_K) -
           g_l * (V2 - V_l)) / C

    dm2 = (x_inf(:m, V2) - m2) / τ_x(:m, V2)
    dh2 = (x_inf(:h, V2) - h2) / τ_x(:h, V2)
    dn2 = (x_inf(:n, V2) - n2) / τ_x(:n, V2)
    ds2 = (s_inf(V1) - s2) / τ     # sinapsis de la neurona 1 sobre la 2

    # --- Vector de derivadas ---
    du .= [dV1, dm1, dh1, dn1, dV2, dm2, dh2, dn2, ds1, ds2]
end

# ==== Condiciones iniciales y simulación ====
y0 = [
    -50u"mV", 0.0, 0.6, 0.3,
    -70u"mV", 0.0, 0.5, 0.32,
     0.0, 0.0
]

I_ext = 10u"μA/cm^2"
tspan = (0u"ms", 400u"ms")
dt = 0.01u"ms"

# ==== Simulación para dos valores de g_syn ====
g_values = [1u"mS/cm^2", 5u"mS/cm^2"]
results = Dict()
times = Dict()

for g_syn in g_values
    prob = ODEProblem(coupled_HH!, y0, tspan, (I_ext, g_syn, -80u"mV"))
    sol = solve(prob, RK4(), dt=dt)
    results[g_syn] = sol
end


function detect_spikes(V, t; threshold=0u"mV")
    s = sign.(V .- threshold)      
    crossings = findall(diff(s) .> 0) 
    return t[crossings]
end


function calculate_firing_frequency(V, t; threshold=0u"mV")
    spike_times = detect_spikes(V, t; threshold)
    if length(spike_times) < 2
        return 0.0
    end
    ISIs = diff(spike_times)
    mean_ISI = mean(ISIs)
    return 1 / mean_ISI |> u"Hz"
end

function detect_desync(V1, V2, t; threshold=0u"mV")
    spike_times_1 = detect_spikes(V1, t; threshold)
    spike_times_2 = detect_spikes(V2, t; threshold)
    return spike_times_2 - spike_times_1, spike_times_1, spike_times_2
end


v1 = getindex.(results[g_values[1]].u, 1) .|> u"mV"
v2 = getindex.(results[g_values[1]].u, 5) .|> u"mV"
t = results[g_values[1]].t 


# ==== Graficar resultados ====
p1 = plot(t, v1, label="V₁", xlabel="t", ylabel="V",
    title="g_syn = $(g_values[1])", legend=:topright)
plot!(p1, t, v2, label="V₂")

println(1/calculate_firing_frequency(v1, t) |> u"ms")
time_offset, t1_spikes, t2_spikes = detect_desync(v1, v2, t)
#
p2 = plot(t, [ti in t1_spikes for ti in t], time_offset, linetype=:step)
plot!(t, [ti in t2_spikes for ti in t], time_offset, linetype=:step)
#
p12 = plot(p1,p2,layout=(2,1))
v1 = getindex.(results[g_values[2]].u, 1) .|> u"mV"
v2 = getindex.(results[g_values[2]].u, 5) .|> u"mV"
t = results[g_values[2]].t 




# ==== Graficar resultados ====
p2 = plot(t, v1, label="V₁", xlabel="t", ylabel="V",
    title="g_syn = $(g_values[2])", legend=:topright)
plot!(p2, t, v2, label="V₂")

plot(p1, p2, layout=(2,1))

savefig("disparos.png")

frequencies = []

g_values = 0.5u"mS/cm^2":0.1u"mS/cm^2":3u"mS/cm^2"

for g_syn in g_values
    prob = ODEProblem(coupled_HH!, y0, tspan, (I_ext, g_syn, 0u"mV"))
    sol = solve(prob, RK4(), dt=dt)
    results[g_syn] = sol
    v = getindex.(results[g_syn].u, 1) .|> u"mV"
    f = calculate_firing_frequency(v, results[g_syn].t) |> u"Hz"
    push!(frequencies, f)
end

# Graficar frecuencia vs g_syn
plot(g_values ./ u"mS/cm^2", frequencies./u"Hz", lw=2,
    xlabel="g_syn",
    ylabel="Frecuencia de disparo",
    title="Frecuencia de disparo vs g_syn",
    legend=false)