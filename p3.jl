using DelimitedFiles
using Statistics
using Plots
using Unitful
using FFTW
using DSP

# --- Leer los datos ---
spikes_data = readdlm("spikes.dat")
stimulus_data = readdlm("stimulus.dat")

t_stim = stimulus_data[1:end-1, 1] .* u"ms"
x_stim = stimulus_data[1:end-1, 2]


stim_plot = plot(t_stim, x_stim)

Int(10u"ms" / (t_stim[2]-t_stim[1]))

# --- Funciones auxiliares ---
function realization_ISI(row, ts=0.1u"ms")
    return diff([k for (k, x) in enumerate(row) if x != 0]) * ts
end

function all_ISI(spikes, ts=0.1u"ms")
    return vcat(realization_ISI.(eachrow(spikes), ts)...)
end

function num_spikes(spikes)
    return [count(x .!= 0) for x in eachrow(spikes)]
end

# --- Calcular ISIs y número de spikes ---
isis = all_ISI(spikes_data)
nspikes = num_spikes(spikes_data)

# --- Calcular métricas ---
cv = std(isis) / mean(isis)
fano = var(nspikes) / mean(nspikes)

println("Coeficiente de variabilidad (CV) = ", round(cv, digits=3))
println("Factor de Fano (FF) = ", round(fano, digits=3))

# --- Graficar histogramas ---
plt1 = histogram(
    isis,
    xlabel="Inter-spike interval [ms]",
    ylabel="Densidad",
    legend=false,
    normalize=:pdf,
    linecolor=:black,
)

plt2 = histogram(
    nspikes,
    bins=32, # más bins que el default
    xlabel="Número de spikes por neurona",
    ylabel="Densidad",
    legend=false,
    normalize=:pdf,
    linecolor=:black,
)

plot(plt1, plt2, layout=(1,2))

println("Es de renewal? FF = $(round(fano, digits=3)) vs CV^2 = $(round(cv^2, digits=3))")



function time_dependent_rate(spikes, time, window)
    window_len = Int(window / (time[2] - time[1]))
    rate = [count(spikes[max(1,n-window_len):n] .!= 0)/window for n in eachindex(time)]
    return rate .|> u"Hz"
end

function time_dependent_rate_average(spikes, time, window)
#    window_len = Int(window / (time[2] - time[1]))
    rate = zeros(length(time)).*u"Hz"
    for row in eachrow(spikes)
        rate += time_dependent_rate(row, time, window) 
    end
    return rate / size(spikes, 1)
end


rate = time_dependent_rate_average(spikes_data, t_stim, 50u"ms")

rate_plot = plot(t_stim, rate)

plot(stim_plot, rate_plot, layout=(2,1))


# algo piola

h = xcorr(x_stim .- mean(x_stim), (rate .- mean(rate)).|> ustrip) 
lags = collect(-length(x_stim)+1:1:length(x_stim)-1)*(t_stim[2]-t_stim[1])

plot(lags, h)


## Cálculo de la transferencia: esto no sirve para una poronga

f = fftfreq(length(t_stim), 1/(t_stim[2]-t_stim[1])) .|> u"Hz" 

x_stim .-= mean(x_stim)
rate .-= mean(rate) 

stim_F = fft(x_stim) 
rate_F = fft(rate.|> ustrip) 
dep_stim = stim_F .* conj(stim_F)
dep_rate = rate_F .* conj(rate_F)
stim_plot_f = plot(f, abs.(dep_stim), xlims=(-0.2u"kHz", 0.2u"kHz"))

rate_plot_f = plot(f, abs.(dep_rate), xlims=(-0.2u"kHz", 0.2u"kHz"))

dep_cruzada = stim_F .* conj(rate_F)

cross_plot = plot(f, real.(dep_cruzada), xlims=(-0.2u"kHz", 0.2u"kHz"))
plot!(cross_plot, f, imag.(dep_cruzada), xlims=(-0.2u"kHz", 0.2u"kHz"))


plot(stim_plot_f, rate_plot_f, cross_plot,layout=(3,1))


sys_H = dep_cruzada ./ dep_stim

sys_H_plot = plot(f, abs.(sys_H), xlims=(-1u"kHz", 1u"kHz"))

plot(stim_plot_f, rate_plot_f, sys_H_plot, layout=(3,1))


sys_t = ifft(sys_H)

plot(t_stim, abs.(sys_t))