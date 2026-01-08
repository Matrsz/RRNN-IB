import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

# =================================================
# CARGA Y LIMPIEZA
# =================================================
df = pd.read_csv("akc.csv")[['height', 'weight']].dropna()

x = df['height'].values
y = df['weight'].values

# =================================================
# GRAFICO PESO VS ALTURA
# =================================================
plt.figure(figsize=(7,5))
plt.scatter(x, y, alpha=0.7)
plt.xlabel("Height")
plt.ylabel("Weight")
plt.title("Dog weight vs height")
plt.grid(True)
plt.show()

# =================================================
# TRAIN / TEST SPLIT
# =================================================
rng = np.random.default_rng(0)
idx = rng.permutation(len(x))

n_train = int(0.8 * len(x))
train_idx = idx[:n_train]
test_idx  = idx[n_train:]

x_train, y_train = x[train_idx], y[train_idx]
x_test,  y_test  = x[test_idx],  y[test_idx]

# =================================================
# FUNCIONES DE REGRESIÓN
# =================================================
def design_matrix(x, degree):
    return np.column_stack([x**k for k in range(degree + 1)])

def poly_regression(x, y, degree):
    X = design_matrix(x, degree)
    beta = np.linalg.inv(X.T @ X) @ X.T @ y
    return beta

def ridge_regression(x, y, degree, lam):
    X = design_matrix(x, degree)
    I = np.eye(X.shape[1])
    beta = np.linalg.inv(X.T @ X + lam * I) @ X.T @ y
    return beta

def mse(y, yhat):
    return np.mean((y - yhat)**2)

# =================================================
# REGRESIONES POLINÓMICAS
# =================================================
degrees = range(1, 11)

train_err = []
test_err  = []

x_plot = np.linspace(x.min(), x.max(), 400)

plt.figure(figsize=(8,6))
plt.scatter(x_train, y_train, s=10, alpha=0.3, label="Train")

for d in degrees:
    beta = poly_regression(x_train, y_train, d)

    y_train_hat = design_matrix(x_train, d) @ beta
    y_test_hat  = design_matrix(x_test, d) @ beta

    train_err.append(mse(y_train, y_train_hat))
    test_err.append(mse(y_test, y_test_hat))

    if d in [1, 3, 6, 9]:
        y_plot = design_matrix(x_plot, d) @ beta
        plt.plot(x_plot, y_plot, label=f"degree {d}")

plt.xlabel("Height")
plt.ylabel("Weight")
plt.title("Polynomial regression fits")
plt.legend()
plt.grid(True)
plt.show()

# =================================================
# ERROR DE GENERALIZACIÓN VS GRADO
# =================================================
plt.figure(figsize=(7,5))
plt.plot(degrees, train_err, marker='o', label="Train error")
plt.plot(degrees, test_err, marker='o', label="Test error")
plt.xlabel("Polynomial degree")
plt.ylabel("MSE")
plt.title("Generalization error")
plt.legend()
plt.grid(True)
plt.show()

# =================================================
# RIDGE REGRESSION
# =================================================
lambdas = [0.0, 0.1, 1.0, 10.0, 100.0]
degree = 10

plt.figure(figsize=(8,6))
plt.scatter(x_train, y_train, s=10, alpha=0.3)

for lam in lambdas:
    beta = ridge_regression(x_train, y_train, degree, lam)
    y_plot = design_matrix(x_plot, degree) @ beta
    plt.plot(x_plot, y_plot, label=f"λ = {lam}")

plt.xlabel("Height")
plt.ylabel("Weight")
plt.title("Ridge regression (degree 10)")
plt.legend()
plt.grid(True)
plt.show()

# =================================================
# ERROR VS LAMBDA
# =================================================
ridge_test_err = []

for lam in lambdas:
    beta = ridge_regression(x_train, y_train, degree, lam)
    y_test_hat = design_matrix(x_test, degree) @ beta
    ridge_test_err.append(mse(y_test, y_test_hat))

plt.figure(figsize=(7,5))
plt.plot(lambdas, ridge_test_err, marker='o')
plt.xscale("log")
plt.xlabel("λ")
plt.ylabel("Test MSE")
plt.title("Ridge regularization effect")
plt.grid(True)
plt.show()
