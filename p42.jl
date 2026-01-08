using Random, LinearAlgebra, Statistics, Plots, LaTeXStrings

figsize = (480, 220)
# === Parámetros ===
N = 2000             # número de neuronas
p = 20               # número de patrones almacenados
rng = MersenneTwister(1234)

# === 1. Generar patrones binarios ±1 ===
X = rand(rng, [-1, 1], N, p)

# === 2. Calcular matriz de conexiones (Hebb) ===
W = (X * X') / N
for i in 1:N
    W[i, i] = 0
end

# === 3. Definir actualización estocástica (Glauber dynamics) ===
function stochastic_sweep!(s, W, β, rng)
    N = length(s)
    for i in shuffle(rng, 1:N)  # recorrer toda la red una vez
        h = W[i, :]' * s
        p_1 = 1 / (1 + exp(-2 * β * h))  # probabilidad de s_i = +1
        s[i] = rand(rng) < p_1 ? 1 : -1
    end
end

coolplot_xaxis = -1.2:0.01:1.2
coolplot_fun(x, T) = 1 / (1 + exp(-2 * x / T))


plot(coolplot_xaxis, coolplot_fun.(coolplot_xaxis, 0.1), 
     ylim = (-0.01, 1.01),
     xlabel = L"h_i", 
     ylabel = L"P[s_i = +1]", 
     lw = 1.5, grid = true, label = "T = 0.1", size=figsize)
plot!(coolplot_xaxis, coolplot_fun.(coolplot_xaxis, 0.8), 
     lw = 1.5, grid = true, label = "T = 0.8", line=:dash)
plot!(coolplot_xaxis, coolplot_fun.(coolplot_xaxis, 2.0), 
     lw = 1.5, grid = true, label = "T = 2.0", line=:dashdot)
savefig("p4/pics/hopfield_stochastic_activation_function.png")
     # === 4. Simulación principal ===
temperaturas = 0.1:0.1:2.0
overlaps_por_patron = zeros(length(temperaturas), p)
overlap_medio = Float64[]
overlap_desvio = Float64[]

for (ti, T) in enumerate(temperaturas)
    β = 1 / T
    println("\n▶ Temperatura T = $T  (β = $β)")
    overlaps = Float64[]

    for μ in 1:p
        s = copy(X[:, μ])  # condición inicial = patrón μ
        for sweep in 1:10   # visitar cada sitio 10 veces
            stochastic_sweep!(s, W, β, rng)
        end
        m = mean(s .* X[:, μ])  # overlap con su patrón original
        overlaps_por_patron[ti, μ] = m
        push!(overlaps, m)
    end

    mean_m = mean(overlaps)
    std_m = std(overlaps)
    println("⟨m⟩ promedio = $mean_m")
    push!(overlap_medio, mean_m)
    push!(overlap_desvio, std_m)
end

# === 5. Graficar curvas ===
plt = plot(
    xlabel = "Temperatura T = 1/β",
    ylabel = "Overlap a t = 10",
    legend = :topright,
    size=figsize
)

plot!(plt, temperaturas, overlap_medio, lw = 2, label = "Overlap promedio")

# Curvas individuales
for μ in 1:p
    plot!(plt, temperaturas, overlaps_por_patron[:, μ],
          color = :gray, alpha = 0.4, lw = 1, label = μ==1 ? "Overlap de un patrón" : false)
end

savefig(plt, "p4/pics/hopfield_stochastic_overlap_vs_T_individual.png")
println("\n✅ Gráfico guardado en pics/hopfield_stochastic_overlap_vs_T_individual.png")


# Curva promedio
plt = plot(
    xlabel = "Temperatura T = 1/β",
    ylabel = "Overlap a t = 10",
    legend = :topright,
    size=figsize
)
plot!(plt, temperaturas, overlap_medio, lw = 2, label = "Overlap promedio")

plot!(plt, temperaturas, overlap_medio + overlap_desvio, color=:black, lw = 1, line=:dash, label="Desvío estándar")
plot!(plt, temperaturas, overlap_medio - overlap_desvio, color=:black, lw = 1, line=:dash, label=false)

# Guardar
savefig(plt, "p4/pics/hopfield_stochastic_overlap_vs_T_dispersion.png")
println("\n✅ Gráfico guardado en pics/hopfield_stochastic_overlap_vs_T_dispersion.png")


