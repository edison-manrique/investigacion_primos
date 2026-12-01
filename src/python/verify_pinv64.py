"""Verifica el ajuste de 64 ceros con emcp-ml (pinv + svd).

Usa los 64 primeros ceros canonicos de zeros_1000.npy.
SINDy admite como maximo 64 columnas de entrada (32 ceros con cos+sin).
Para 64 ceros (128 columnas + constante) se resuelven las ecuaciones
normales G = A^T A (129x129) con la pseudoinversa de emcp-ml.
"""
import json
import subprocess
import numpy as np

ML = r"C:\EMC\GDRIVE\app-center\GITHUB\e-mcp\emcp\mcps\mcp-ml\mcp-ml.exe"
DIR = r"D:\MISION\primos"

d = np.loadtxt(rf"{DIR}\riemann_points.csv", delimiter=",", skiprows=1)
t, x, pi, R, errR, normR = d[:, 0], d[:, 1], d[:, 2], d[:, 4], d[:, 6], d[:, 8]
sqrtx_over_t = np.sqrt(x) / t

zeros = np.load(rf"{DIR}\zeros_1000.npy")[:64]

A = np.column_stack(
    [np.cos(g * t) for g in zeros]
    + [np.sin(g * t) for g in zeros]
    + [np.ones_like(t)]
)

# --- SVD de A con emcp-ml (m=2000 >= n=129) ---
np.savetxt(rf"{DIR}\A_verify64.csv", A, delimiter=",", fmt="%.12g")
svd = json.loads(subprocess.check_output([ML, "--svd", "--data", rf"{DIR}\A_verify64.csv"], text=True))
print("SVD emcp-ml: rango =", svd["rank"], " m =", svd["m"], " n =", svd["n"])
print("  sigma_max =", svd["singular_values"][0])
print("  sigma_min =", svd["singular_values"][-1])
print("  condicion =", svd["singular_values"][0] / svd["singular_values"][-1])

# --- ecuaciones normales G = A^T A, b = A^T y ---
G = A.T @ A
b = A.T @ normR
np.savetxt(rf"{DIR}\G_verify64.csv", G, delimiter=",", fmt="%.12g")

out = json.loads(subprocess.check_output([ML, "--pinv", "--data", rf"{DIR}\G_verify64.csv"], text=True))
r, c = out["rows"], out["cols"]
Ginv = np.array(out["data"], dtype=float).reshape(r, c)
coef_pinv = Ginv @ b
coef_np = np.linalg.solve(G, b)

print("\npinv emcp-ml devolvio", f"{r}x{c}")
print("  max |coef_pinv - coef_numpy| =", float(np.max(np.abs(coef_pinv - coef_np))))

# --- metricas ---
for name, coef in (("numpy", coef_np), ("emcp-pinv", coef_pinv)):
    e = errR - sqrtx_over_t * (A @ coef)
    print(f"  {name:10s}: RMSE={np.sqrt(np.mean(e**2)):.4f}  max={np.max(np.abs(e)):.4f}  MAE={np.mean(np.abs(e)):.4f}")

# --- formula cerrada teorica con los mismos ceros ---
gam = zeros
corr_th = (1.0 / (0.25 + gam**2))[None, :] * np.cos(np.outer(t, gam)) \
        + (2.0 * gam / (0.25 + gam**2))[None, :] * np.sin(np.outer(t, gam))
e_th = pi - (R - sqrtx_over_t * corr_th.sum(axis=1))
print("\nformula cerrada teorica (sin ajuste):")
print(f"  RMSE={np.sqrt(np.mean(e_th**2)):.4f}  max={np.max(np.abs(e_th)):.4f}  MAE={np.mean(np.abs(e_th)):.4f}")

# --- ley de amplitud (A esta en bloques: [cos...][sin...][1]) ---
amp = np.hypot(coef_np[0:64], coef_np[64:128])
print("\nley de amplitud: amp*gamma/2 media =", float(np.mean(amp * gam / 2)),
      " desv =", float(np.std(amp * gam / 2)))
