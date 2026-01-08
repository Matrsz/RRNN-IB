import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import t
import os

# =================================================
# DIRECTORIO DE SALIDA
# =================================================
os.makedirs("pics", exist_ok=True)

# =================================================
# CARGA DE DATOS
# =================================================
data = np.loadtxt("AlturaPeso.dat")
altura = data[:, 1]
peso   = data[:, 2]

rng = np.random.default_rng()

# =================================================
# FUNCIONES
# =================================================
def obtener_sample(n):
    if n == len(altura):
        print("rari")
        n -= 1
    idx = rng.choice(len(altura), size=n, replace=False)
    return altura[idx], peso[idx]

def regresion_lineal_normal(x, y):
    X = np.column_stack((np.ones(len(x)), x))
    return np.linalg.inv(X.T @ X) @ X.T @ y

def analisis_regresion(x, y, alpha=0.05):
    n = len(x)
    X = np.column_stack((np.ones(n), x))
    beta = np.linalg.inv(X.T @ X) @ X.T @ y

    y_hat = X @ beta
    resid = y - y_hat

    sigma2 = np.sum(resid**2) / (n - 2)
    cov_beta = sigma2 * np.linalg.inv(X.T @ X)

    se = np.sqrt(np.diag(cov_beta))

    tcrit = t.ppf(1 - alpha/2, df=n-2)
    ci = np.vstack([beta - tcrit * se,
                    beta + tcrit * se])

    tstat = beta[1] / se[1]
    pval = 2 * (1 - t.cdf(np.abs(tstat), df=n-2))

    return beta, se, ci, pval

# =================================================
# PARÁMETROS
# =================================================
n_values = np.unique(
    np.logspace(
        np.log10(10),
        np.log10(25000),
        num=30
    ).astype(int)
)

print(n_values)
Nrep = 1000
alpha = 0.05

plot_disp = False
plot_hist = False

beta1_mean = []
beta1_err  = []
ci_width   = []
pval_mean  = []

# =================================================
# LOOP PRINCIPAL
# =================================================
for n in n_values:
    print(f"\nProcesando n = {n}")

    # ---------------------------------------------
    # DISPERSIÓN + RECTA
    # ---------------------------------------------
    x, y = obtener_sample(n)
    beta = regresion_lineal_normal(x, y)

    xfit = np.linspace(x.min(), x.max(), 100)
    yfit = beta[0] + beta[1] * xfit

    if plot_disp:
        plt.figure()
        plt.scatter(x, y)
        plt.plot(xfit, yfit)
        plt.xlabel("Altura (inches)")
        plt.ylabel("Peso (pounds)")
        plt.title(f"Regresión lineal (n={n})")
        plt.grid(True)
        plt.savefig(f"pics/dispersion_regresion_n{n}.png", dpi=150)
        plt.close()

    # ---------------------------------------------
    # MONTE CARLO
    # ---------------------------------------------
    beta0 = np.zeros(Nrep)
    beta1 = np.zeros(Nrep)
    pvals = np.zeros(Nrep)
    ciw   = np.zeros(Nrep)

    for k in range(Nrep):
        x, y = obtener_sample(n)
        beta, se, ci, pval = analisis_regresion(x, y, alpha)

        beta0[k] = beta[0]
        beta1[k] = beta[1]
        pvals[k] = pval
        ciw[k]   = ci[1,1] - ci[0,1]

    # ---------------------------------------------
    # HISTOGRAMAS
    # ---------------------------------------------
    if plot_hist:
        fig, axs = plt.subplots(1, 2, figsize=(12,4))

        axs[0].hist(beta0, bins=40, density=True)
        axs[0].set_title(r"$\beta_0$")
        axs[0].grid(True)

        axs[1].hist(beta1, bins=40, density=True)
        axs[1].set_title(r"$\beta_1$")
        axs[1].grid(True)

        fig.suptitle(f"Distribución de parámetros (n={n})")
        plt.tight_layout()
        plt.savefig(f"pics/histogramas_beta_n{n}.png", dpi=150)
        plt.close()

    # ---------------------------------------------
    # MÉTRICAS
    # ---------------------------------------------
    beta1_mean.append(np.mean(beta1))
    beta1_err.append(np.std(beta1, ddof=1))
    ci_width.append(np.mean(ciw))
    pval_mean.append(np.mean(pvals))

# =================================================
# GRÁFICAS FINALES vs n
# =================================================
plt.figure()
plt.plot(n_values, beta1_err, marker='o')
plt.xscale("log")
plt.yscale("log")
plt.xlabel("n")
plt.ylabel("Error empírico β1")
plt.grid(True)
plt.savefig("pics/error_vs_n.png", dpi=150)
plt.close()

plt.figure()
plt.plot(n_values, ci_width, marker='o')
plt.xscale("log")
plt.yscale("log")
plt.xlabel("n")
plt.ylabel("Ancho IC 95%")
plt.grid(True)
plt.savefig("pics/ic_vs_n.png", dpi=150)
plt.close()

plt.figure()
plt.plot(n_values, pval_mean, marker='o')
plt.xscale("log")
plt.xlabel("n")
plt.ylabel("p-value medio")
plt.grid(True)
plt.savefig("pics/pvalue_vs_n.png", dpi=150)
plt.close()


def realizaciones_regresion_lineal(n, Nrep=1000):
    beta0 = np.zeros(Nrep)
    beta1 = np.zeros(Nrep)

    for k in range(Nrep):
        x, y = obtener_sample(n)
        beta = regresion_lineal_normal(x, y)

        beta0[k] = beta[0]
        beta1[k] = beta[1]

    return beta0, beta1

# =================================================
# HISTOGRAMAS COMPARATIVOS β0 y β1 (SUBPLOTS)
# =================================================
n_compare = [50, 500, 5000]
Nrep = 1000

beta0_dict = {}
beta1_dict = {}

for n in n_compare:
    print(f"Generando histogramas comparativos para n = {n}")
    beta0, beta1 = realizaciones_regresion_lineal(n, Nrep)
    beta0_dict[n] = beta0
    beta1_dict[n] = beta1

# ---------------------------------------------
# SUBPLOTS: β0 (izq) y β1 (der)
# ---------------------------------------------
fig, axs = plt.subplots(1, 2, figsize=(12, 5))

# ---- β0 ----
for n in n_compare:
    axs[0].hist(
        beta0_dict[n],
        bins=40,
        density=True,
        alpha=0.5,
        label=f"n = {n}"
    )

axs[0].set_xlabel(r"$\hat{\beta}_0$")
axs[0].set_ylabel("Densidad")
axs[0].set_title("Distribución del intercepto")
axs[0].grid(True)
axs[0].legend()

# ---- β1 ----
for n in n_compare:
    axs[1].hist(
        beta1_dict[n],
        bins=40,
        density=True,
        alpha=0.5,
        label=f"n = {n}"
    )

axs[1].set_xlabel(r"$\hat{\beta}_1$")
axs[1].set_ylabel("Densidad")
axs[1].set_title("Distribución de la pendiente")
axs[1].grid(True)
axs[1].legend()

plt.tight_layout()
plt.savefig("pics/hist_beta0_beta1_comparacion.png", dpi=150)
plt.close()
