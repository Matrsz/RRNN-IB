using DifferentialEquations
using Unitful
using Plots
using LinearAlgebra

# ==== Parámetros ====
τ   = 3u"ms"

# conductancias efectivas (adimensionales)
g_ee = 4.0
g_ei = 3
g_ie = 2.2
g_ii = 0.5

# corrientes externas
I_e  = 15u"μA/cm^2"
I_i  = 12u"μA/cm^2"

# ==== Función de activación ====
# S(x) = x * H(x), con unidades preservadas
f_a(x) = x >= 0u"μA/cm^2" ? x : 0u"μA/cm^2"

# ==== Ecuaciones diferenciales ====
function rate_model!(du, u, p, t)
    I_e, I_i, g_ee, g_ei, g_ie, g_ii, τ = p
    h_e, h_i = u

    dh_e = (-h_e + g_ee*f_a(h_e) - g_ei*f_a(h_i) + I_e) / τ
    dh_i = (-h_i + g_ie*f_a(h_e) - g_ii*f_a(h_i) + I_i) / τ

    du .= [dh_e, dh_i]
end

# ==== Simulación ====
u0 = [0.1u"μA/cm^2", 0.2u"μA/cm^2"]
p = (I_e, I_i, g_ee, g_ei, g_ie, g_ii, τ)
tspan = (0u"ms", 1000u"ms")

prob = ODEProblem(rate_model!, u0, tspan, p)
sol = solve(prob, Tsit5(), dt=0.001u"ms")

# ==== Extraer datos para gráficos ====
t = sol.t .|> u"ms"
h_e = sol[1, :] .|> u"μA/cm^2"
h_i = sol[2, :] .|> u"μA/cm^2"

# --- Evolución temporal ---
p1 = plot(t, h_e, lw=2, label="hₑ(t)", xlabel="t [ms]",
          ylabel="h [μA/cm²]", title="Evolución temporal")
plot!(p1, t, h_i, lw=2, label="hᵢ(t)")

# --- Diagrama de fase ---
p2 = plot(h_e, h_i, lw=2, xlabel="hₑ [μA/cm²]",
          ylabel="hᵢ [μA/cm²]", title="Diagrama de fase", legend=false)

# ==== Punto fijo (región D) ====
detA = (1 - g_ee)*(1 + g_ii) + g_ei*g_ie
h_e_star = ((1 + g_ii)*I_e - g_ei*I_i)/detA
h_i_star = (g_ie*I_e + (1 - g_ee)*I_i)/detA
h_star = [h_e_star, h_i_star]

println("Punto fijo: h_e* = $h_e_star, h_i* = $h_i_star")

# ==== Jacobiano en la región D ====
J = (1/τ) * [ -1 + g_ee   -g_ei;
               g_ie       -1 - g_ii ]

println("\nJacobian:")
println(J)

# ==== Autovalores y autovectores ====
eigvals, eigvecs = eigen(ustrip(J))
eigvecs = eigvecs.|>real
println("\nAutovalores:")
println(eigvals)
println("\nAutovectores (columnas):")
println(eigvecs)

# ==== Graficar punto fijo y autovectores ====
scale = 0.2u"μA/cm^2"
vectors = scale .* eigvecs

# Graficar punto fijo
scatter!(p2, [h_e_star], [h_i_star], label="Punto fijo", color=:red, markersize=6)

# ==== Mostrar plots ====
plot(p1, p2, layout=(1,2), size=(900,400))
