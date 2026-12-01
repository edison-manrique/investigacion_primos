"""Informe final: convergencia, tabla, desglose por cero y verificacion emcp-ml."""
import json
import subprocess
import time
import numpy as np

T0 = time.time()
DIR = r"D:\MISION\primos"
ML = r"C:\EMC\GDRIVE\app-center\GITHUB\e-mcp\emcp\mcps\mcp-ml\mcp-ml.exe"

d = np.loadtxt(rf"{DIR}\riemann_points.csv", delimiter=",", skiprows=1)
t, x, pi, Li, R, errR, normR = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 6], d[:, 8]
sq = np.sqrt(x) / t
z = np.load(rf"{DIR}\zeros_1000.npy")
NZ = len(z)
n = len(t)

def metrics(e):
    return float(np.sqrt(np.mean(e ** 2))), float(np.max(np.abs(e))), float(np.mean(np.abs(e)))

def theory(N):
    g = z[:N]
    w = 1.0 / (0.25 + g ** 2)
    corr = (np.cos(np.outer(t, g)) * w[None, :]
            + np.sin(np.outer(t, g)) * (2 * g * w)[None, :]).sum(axis=1)
    return R - sq * corr

print(f"ceros disponibles: {NZ} (T={z[-1]:.1f})")
print("\n== convergencia (formula teorica, sin parametros libres) ==")
print(f"{'N':>4} {'RMSE':>9} {'max':>9} {'MAE':>8}")
curve = {}
N_LIST = (0, 1, 2, 4, 8, 12, 20, 32, 48, 64, 96, 138, 200, 300, 500, NZ)
for N in N_LIST:
    if N == 0:
        m = metrics(errR)
    else:
        m = metrics(pi - theory(N))
    curve[N] = m
    print(f"{N:4d} {m[0]:9.4f} {m[1]:9.3f} {m[2]:8.3f}")

print("\n== comparacion de metodos (RMSE sobre 2000 puntos) ==")
for name, m in [("x/ln x", metrics(pi - x / t)), ("Li(x)", metrics(pi - Li)),
                ("R(x)", metrics(errR)), ("R + 32 ceros", curve[32]),
                ("R + 64 ceros", curve[64]), (f"R + {NZ} ceros", curve[NZ])]:
    print(f"  {name:16s} RMSE={m[0]:10.4f}  max={m[1]:9.3f}  MAE={m[2]:8.3f}")

# --- desglose por cero (N=138) ---
g = z[:138]
A = np.empty((n, 2 * 138 + 1))
A[:, 0:276:2] = np.cos(np.outer(t, g))
A[:, 1:276:2] = np.sin(np.outer(t, g))
A[:, -1] = 1.0
c = np.linalg.solve(A.T @ A, A.T @ normR)
amp = np.hypot(c[0:276:2], c[1:276:2])
energy = amp ** 2 / 2
share = energy / energy.sum()
cum = np.cumsum(share)
print("\n== desglose del error por cero (N=138) ==")
for frac in (0.5, 0.8, 0.9, 0.99):
    k = int(np.searchsorted(cum, frac) + 1)
    print(f"  {frac*100:4.0f}% de la energia del error explicada por los primeros {k} ceros")
print(f"  ley de amplitud: amp*gamma/2 media={np.mean(amp*g/2):.4f} desv={np.std(amp*g/2):.4f}")
print("  primeros 6:", np.round((amp*g/2)[:6], 4))

# --- tabla potencias ---
print("\n== tabla en potencias de 10 ==")
p = np.loadtxt(rf"{DIR}\riemann_powers.csv", delimiter=",", skiprows=1)
rows = []
for row in p:
    k, xx, pp, lii, rr = int(row[0]), row[1], row[2], row[3], row[4]
    tt = np.log(xx)
    def est(N):
        gg = z[:N]; w = 1.0 / (0.25 + gg ** 2)
        corr = np.sum(np.cos(gg * tt) * w + np.sin(gg * tt) * (2 * gg * w))
        return rr - (np.sqrt(xx) / tt) * corr
    vals = [est(N) for N in (32, 64, NZ)]
    rows.append((k, xx, pp, lii, rr, *vals))
    print(f"  1e{k}: pi={int(pp):9d} | x/lnx={pp-xx/tt:+9.2f} | Li={pp-lii:+9.2f} | R={pp-rr:+8.2f}"
          f" | N32={pp-vals[0]:+7.2f} | N64={pp-vals[1]:+7.2f} | N{NZ}={pp-vals[2]:+7.2f}")

np.savetxt(rf"{DIR}\final_table.csv", np.array(rows), delimiter=",",
           header=f"k,x,pi,Li,R,N32,N64,N{NZ}", comments="", fmt="%.10g")

# --- verificacion emcp-ml con N=64 ---
g64 = z[:64]
A64 = np.empty((n, 129))
A64[:, 0:128:2] = np.cos(np.outer(t, g64))
A64[:, 1:128:2] = np.sin(np.outer(t, g64))
A64[:, -1] = 1.0
np.savetxt(rf"{DIR}\A_verify64.csv", A64, delimiter=",", fmt="%.12g")
svd = json.loads(subprocess.check_output([ML, "--svd", "--data", rf"{DIR}\A_verify64.csv"], text=True))
G = A64.T @ A64
b = A64.T @ normR
np.savetxt(rf"{DIR}\G_verify64.csv", G, delimiter=",", fmt="%.12g")
out = json.loads(subprocess.check_output([ML, "--pinv", "--data", rf"{DIR}\G_verify64.csv"], text=True))
Ginv = np.array(out["data"], dtype=float).reshape(out["rows"], out["cols"])
c_ml = Ginv @ b
c_np = np.linalg.solve(G, b)
e_ml = errR - sq * (A64 @ c_ml)
print("\n== verificacion emcp-ml (N=64) ==")
print(f"  svd: rango={svd['rank']}  cond={svd['singular_values'][0]/svd['singular_values'][-1]:.2f}")
print(f"  pinv vs numpy: max|dc|={np.max(np.abs(c_ml-c_np)):.2e}")
print(f"  RMSE con pinv de emcp-ml: {np.sqrt(np.mean(e_ml**2)):.4f}  max={np.max(np.abs(e_ml)):.3f}")
print(f"[tiempo: {time.time() - T0:.2f} s]")
