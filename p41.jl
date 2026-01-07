using Random, LinearAlgebra, Statistics, Plots, Base.Threads

figsize = (480, 160)
scalefontsizes(0.8)

println("Threads disponibles: ", nthreads())

# === Inicialización de la red de Hopfield (regla de Hebb) ===
function initialize_hebb(N, α, rng=MersenneTwister(1234))
    p = Int(round(α * N))
    X = rand(rng, [-1, 1], N, p)
    W = sum(xμ * xμ' for xμ in eachcol(X)) / N
    for i in 1:N
        W[i, i] = 0
    end
    return X, W
end

# === Dinámica secuencial ===
function hopfield_sequential(W, s; max_iters=50)
    for t in 1:max_iters
        s_prev = copy(s)
        for i in eachindex(s)
            s[i] = sign(W[i, :]' * s)
        end
        if s == s_prev
            return s, t, true
        end
    end
    return s, max_iters, false
end

# === Dinámica paralela ===
function hopfield_parallel(W, s; max_iters=50)
    for t in 1:max_iters
        s_new = sign.(W * s)
        if s_new == s
            return s_new, t, true
        end
        s = s_new
    end
    return s, max_iters, false
end

# === Ejecución para todos los patrones almacenando resultados ===
function find_convergence(W, X; max_iters=50, method=hopfield_sequential)
    results = Dict{Any, Dict{Symbol, Any}}()
    for x in eachcol(X)
        s, t, conv = method(W, copy(x); max_iters=max_iters)
        if conv
            results[x] = Dict(
                :converged => conv,
                :steps => t,
                :fixed_point => s
            )
        end
    end
    return results
end

# === Análisis comparativo entre secuencial y paralelo ===
function analyze_convergence(results_seq, results_par; savepath="p4/pics/convergence_comparison.png")
    seq_steps = [r[:steps] for r in values(results_seq)]
    par_steps = [r[:steps] for r in values(results_par)]

    # --- calcular bins comunes ---
    bins = range(extrema(vcat(seq_steps, par_steps))..., length=25)

    # --- graficar ---
    plt = histogram(
        seq_steps;
        bins=bins,
        normalize=false,
        alpha=0.5,
        label="Secuencial",
        xlabel="Iteraciones hasta convergencia",
        ylabel="Frecuencia",
        legend=:topright, size=figsize,
    )

    histogram!(
        par_steps;
        bins=bins,  # 👈 mismos bins
        normalize=false,
        alpha=0.5,
        label="Paralela", size=figsize
    )
    savefig(plt, savepath)
    # Comparación de puntos fijos

    same_pattern = [results_par[μ][:fixed_point] == results_seq[μ][:fixed_point] for μ in intersect(keys(results_par), keys(results_seq))]

    println("Secuencial: $(length(results_seq)) convergieron")
    println("Paralela:   $(length(results_par)) convergieron")
 
    println("Convergencia al mismo punto fijo: $(length(same_pattern))")

    return plt
end

function analyze_overlap(results_seq; savepath="p4/pics/overlap.png")
    overlaps = [mean(r[:fixed_point] .* x) for (x, r) in results_seq]
    # --- calcular bins comunes ---
    bins = range(extrema(overlaps)..., length=25)

    # --- graficar ---
    plt = histogram(
        overlaps;
        bins=bins,
        normalize=true,
        xlabel="Overlap con el patrón original",
        ylabel="Frecuencia",
        legend=false, size=figsize
    )
    savefig(plt, savepath)

    return plt
end


# ===  BARRIDO DE PARÁMETROS  ===
N_vals = [500, 1000, 2000, 4000]
α_vals = [0.12, 0.14, 0.16, 0.18]
max_iters = 75

for (α,N) in Iterators.product(α_vals, N_vals)
    println("\n===  Análisis para N = $N, α = $α, p = $(Int(round(α * N))) ===")
    rng = MersenneTwister(1234)
    X, W = initialize_hebb(N, α, rng)

    println("→ Ejecutando dinámica secuencial...")
    results_seq = find_convergence(W, X; max_iters=max_iters, method=hopfield_sequential)

    filename = "p4/pics/overlap_N$(N)_alpha$(round(α, digits=2)).png"
    analyze_overlap(results_seq; savepath=filename)

    println("→ Ejecutando dinámica paralela...")
    results_par = find_convergence(W, X; max_iters=max_iters, method=hopfield_parallel)

    # Crear carpeta y guardar resultados
    filename = "p4/pics/convergence_N$(N)_alpha$(round(α, digits=2)).png"
    analyze_convergence(results_seq, results_par; savepath=filename)
end
