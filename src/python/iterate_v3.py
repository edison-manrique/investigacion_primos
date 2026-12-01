"""Deteccion de ceros por variable projection + coordinate descent.

Idea: para una frecuencia gamma, el mejor ajuste [a*cos+b*sin] sobre el
residuo (con las demas frecuencias ya descontadas) se resuelve en forma
cerrada con la matriz de Gram 2x2. La rejilla de frecuencias se evalua
de golpe -> todo vectorizado y rapido.
"""
import json
import time
import numpy as np

T0 = time.time()
DIR = r"D:\MISION\primos"
d = np.loadtxt(rf"{DIR}\riemann_points.csv", delimiter=",", skiprows=1)
t, x, pi, Li, R, errR, normR = d[:, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 6], d[:, 8]
dt = t[1] - t[0]
sq = np.sqrt(x) / t
n = len(t)
y = normR
yy = float(y @ y)

KNOWN = np.array([
    14.134725141734693, 21.022039638771555, 25.010857580145688, 30.424876125859513,
    32.935061587739189, 37.586178158825671, 40.918719012147495, 43.327073280914999,
    48.005150881167159, 49.773832477672302, 52.970321477714460, 56.446247697063394,
    59.347044002602353, 60.831778524609809, 65.112544048081606, 67.079810529494173,
    69.546401711173979, 72.067157674481907, 75.704690699083933, 77.144840068874805,
    79.337375020249367, 82.910380854086030, 84.735492980517050, 87.425274613125229,
    88.809111207634465, 92.491899270558484, 94.651344040519886, 95.870634228245309,
    98.831194218193692, 101.31785100573139, 103.72553804047834, 105.44662305232609,
])


def metrics(e):
    return float(np.sqrt(np.mean(e ** 2))), float(np.max(np.abs(e))), float(np.mean(np.abs(e)))


def build(z):
    z = np.asarray(z, float)
    A = np.empty((n, 2 * len(z) + 1))
    A[:, 0:2 * len(z):2] = np.cos(np.outer(t, z))
    A[:, 1:2 * len(z):2] = np.sin(np.outer(t, z))
    A[:, -1] = 1.0
    return A


def full_solve(z):
    A = build(z)
    c = np.linalg.solve(A.T @ A, A.T @ y)
    return A, c, A @ c


def eval_grid(res, gs):
    C = np.cos(np.outer(t, gs))
    S = np.sin(np.outer(t, gs))
    cc = np.einsum("ij,ij->j", C, C)
    ss = np.einsum("ij,ij->j", S, S)
    cs = np.einsum("ij,ij->j", C, S)
    cr = C.T @ res
    sr = S.T @ res
    det = cc * ss - cs * cs
    a = (cr * ss - sr * cs) / det
    b = (sr * cc - cr * cs) / det
    return (a * cr + b * sr), a, b  # ganancia (mayor = mejor)


def best_freq(res, f0):
    cur = f0
    bg, ba, bb = f0, 0.0, 0.0
    for step, half in ((0.02, 0.45), (0.004, 0.05), (0.0008, 0.008)):
        gs = np.arange(cur - half, cur + half + step / 2, step)
        gain, a, b = eval_grid(res, gs)
        k = int(np.argmax(gain))
        cur, bg, ba, bb = float(gs[k]), float(gs[k]), float(a[k]), float(b[k])
    return bg, ba, bb


def polish(z, A, c, idx, sweeps=2):
    """Coordinate descent: reajusta frecuencia y amplitud de cada indice."""
    for _ in range(sweeps):
        for j in idx:
            base = y - A @ c + A[:, 2 * j] * c[2 * j] + A[:, 2 * j + 1] * c[2 * j + 1]
            g, a, b = best_freq(base, z[j])
            z[j] = g
            A[:, 2 * j] = np.cos(g * t)
            A[:, 2 * j + 1] = np.sin(g * t)
            c[2 * j] = a
            c[2 * j + 1] = b
    return z, A, c


PAD = 1 << int(np.ceil(np.log2(8 * n)))


def peak_freq(res, z, mind=1.0, fmax=340.0):
    rp = np.concatenate([(res - res.mean()) * np.hanning(n), np.zeros(PAD - n)])
    P = np.abs(np.fft.rfft(rp))
    f = np.fft.rfftfreq(PAD, d=dt) * 2 * np.pi
    ok = (f > max(z) - 4.0) & (f < fmax)
    for g in z:
        ok &= np.abs(f - g) > mind
    if not np.any(ok):
        return None
    i = np.where(ok)[0]
    return float(f[i[np.argmax(P[i])]])


print("== curva con ceros conocidos ==")
curve = {}
for N in (0, 1, 2, 4, 8, 12, 20, 32):
    if N == 0:
        e = errR
    else:
        _, _, fv = full_solve(KNOWN[:N])
        e = errR - sq * fv
    curve[N] = metrics(e)
    print(f"  N={N:2d}  RMSE={curve[N][0]:9.4f}  max={curve[N][1]:9.4f}  MAE={curve[N][2]:8.4f}")

z = list(KNOWN)
A, c, fv = full_solve(z)
res = y - fv
next_idx = len(KNOWN)

print("\n== deteccion (variable projection) ==")
for upto in (40, 48, 56, 64):
    while len(z) < upto:
        f0 = peak_freq(res, z)
        if f0 is None:
            break
        # inicializar la nueva frecuencia
        g, a, b = best_freq(res, f0)
        z.append(g)
        A = build(z)
        c = np.linalg.solve(A.T @ A, A.T @ y)
        fv = A @ c
        res = y - fv
        # pulir la nueva y sus vecinas
        idx = [j for j, gg in enumerate(z) if abs(gg - g) < 9.0]
        z, A, c = polish(z, A, c, idx, sweeps=3)
        fv = A @ c
        res = y - fv
    m = metrics(errR - sq * fv)
    curve[len(z)] = m
    new = z[next_idx:]
    next_idx = len(z)
    amp = np.hypot(c[0:2 * len(z):2], c[1:2 * len(z):2])
    print(f"  N={len(z):2d}  RMSE={m[0]:9.4f}  max={m[1]:9.4f}  MAE={m[2]:8.4f}")
    print("       gamma:", [round(gg, 3) for gg in new])
    print("       amp*g/2:", [round(float(amp[j] * z[j] / 2), 3) for j, gg in enumerate(z) if gg in new])

print(f"\n[tiempo deteccion: {time.time() - T0:.2f} s]")

# reajuste global final
z, A, c = polish(z, A, c, list(range(len(KNOWN), len(z))), sweeps=3)
c = np.linalg.solve(A.T @ A, A.T @ y)
fv = A @ c
res = y - fv
m = metrics(errR - sq * fv)
print(f"\n== tras pulido global: RMSE={m[0]:.4f}  max={m[1]:.4f}  MAE={m[2]:.4f}")

print("\n== oscilacion vs sesgo suave ==")
for deg in (0, 1, 2, 3):
    cols = [np.cos(gg * t) for gg in z] + [np.sin(gg * t) for gg in z] + [t ** k for k in range(deg + 1)]
    B = np.column_stack(cols)
    cc = np.linalg.solve(B.T @ B, B.T @ y)
    mm = metrics(errR - sq * (B @ cc))
    print(f"  grado {deg}: RMSE={mm[0]:9.4f}  max={mm[1]:9.4f}  MAE={mm[2]:8.4f}")

json.dump({"zeros": [float(gg) for gg in z], "weights": [float(v) for v in c]},
          open(rf"{DIR}\model64.json", "w"), indent=1)
np.save(rf"{DIR}\zeros64.npy", np.array(z))

amp = np.hypot(c[0:2 * len(z):2], c[1:2 * len(z):2])
r_amp = amp * np.array(z) / 2
print("\n== ley de amplitud ==")
print(f"  amp*gamma/2: media={r_amp.mean():.4f} desv={r_amp.std():.4f} min={r_amp.min():.3f} max={r_amp.max():.3f}")
print("  ultimos 8:", [round(float(v), 3) for v in r_amp[-8:]])

rp = np.concatenate([(res - res.mean()) * np.hanning(n), np.zeros(PAD - n)])
P = np.abs(np.fft.rfft(rp))
f = np.fft.rfftfreq(PAD, d=dt) * 2 * np.pi
ok = (f > 0) & (f < 400)
for gg in z:
    ok &= np.abs(f - gg) > 1.2
i = np.where(ok)[0]
print("\n== picos restantes (rad/t) ==")
print([round(float(f[j]), 2) for j in i[np.argsort(P[i])[::-1][:10]]])

print("\n== tabla en potencias de 10 ==")
p = np.loadtxt(rf"{DIR}\riemann_powers.csv", delimiter=",", skiprows=1)
rows = []
for row in p:
    k, xx, pp, lii, rr = int(row[0]), row[1], row[2], row[3], row[4]
    tt = np.log(xx)
    fv2 = c[-1] + sum(c[2 * j] * np.cos(z[j] * tt) + c[2 * j + 1] * np.sin(z[j] * tt)
                      for j in range(len(z)))
    est = rr + (np.sqrt(xx) / tt) * fv2
    rows.append((k, xx, pp, lii, rr, est))
    print(f"  1e{k}: pi={int(pp):9d} | x/lnx={pp-xx/tt:+9.2f} | Li={pp-lii:+9.2f}"
          f" | R={pp-rr:+8.2f} | R+{len(z)}={pp-est:+7.2f}")
np.savetxt(rf"{DIR}\final_table64.csv", np.array(rows), delimiter=",",
           header="k,x,pi,Li,R,final64", comments="", fmt="%.10g")

print("\n== resumen ==")
for N in sorted(curve):
    print(f"  N={N:2d}  RMSE={curve[N][0]:9.4f}  max={curve[N][1]:9.4f}")
print(f"[tiempo total: {time.time() - T0:.2f} s]")
