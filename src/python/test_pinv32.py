"""Valida la ruta pinv/svd de emcp-ml con la base de 32 ceros ya construida.

basis32_target.csv = [cos/sin de 32 ceros (64) | normR]
SINDy resolvio A (2000x64) directamente; aqui se resuelve via ecuaciones
normales G = A^T A (64x64) para confirmar que el metodo escala a 64 ceros.
"""
import json
import subprocess
import numpy as np

ML = r"C:\EMC\GDRIVE\app-center\GITHUB\e-mcp\emcp\mcps\mcp-ml\mcp-ml.exe"
DIR = r"D:\MISION\primos"

B = np.loadtxt(rf"{DIR}\basis32_target.csv", delimiter=",", skiprows=1)
A = B[:, :64]
y = B[:, 64]

d = np.loadtxt(rf"{DIR}\riemann_points.csv", delimiter=",", skiprows=1)
t, x, errR = d[:, 0], d[:, 1], d[:, 6]
sq = np.sqrt(x) / t

# SVD de A (2000x64)
np.savetxt(rf"{DIR}\A32.csv", A, delimiter=",", fmt="%.12g")
svd = json.loads(subprocess.check_output([ML, "--svd", "--data", rf"{DIR}\A32.csv"], text=True))
print("SVD emcp-ml: rango =", svd["rank"], " cond =",
      svd["singular_values"][0] / svd["singular_values"][-1])

# Ecuaciones normales
G = A.T @ A
b = A.T @ y
np.savetxt(rf"{DIR}\G32.csv", G, delimiter=",", fmt="%.12g")
out = json.loads(subprocess.check_output([ML, "--pinv", "--data", rf"{DIR}\G32.csv"], text=True))
Ginv = np.array(out["data"], dtype=float).reshape(out["rows"], out["cols"])
coef_ml = Ginv @ b
coef_np, *_ = np.linalg.lstsq(A, y, rcond=None)
print("max |coef_ml - coef_numpy| =", float(np.max(np.abs(coef_ml - coef_np))))

e = errR - sq * (A @ coef_ml)
m = json.load(open(rf"{DIR}\model32.json"))
e2 = errR - sq * (A @ np.array(m["weights"][:64]))
print(f"pinv/normal : RMSE={np.sqrt(np.mean(e**2)):.4f}  max={np.max(np.abs(e)):.4f}")
print(f"SINDy       : RMSE={np.sqrt(np.mean(e2**2)):.4f}  max={np.max(np.abs(e2)):.4f}")
print("coinciden los coeficientes activos:",
      np.allclose(coef_ml, np.array(m["weights"][:64]), atol=1e-6))
