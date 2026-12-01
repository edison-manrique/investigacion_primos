"""Prueba del termino de segundo orden y extension a mas ceros (T=1000)."""
import numpy as np
import time

T0 = time.time()
DIR = r"D:\MISION\primos"
d = np.loadtxt(rf"{DIR}\riemann_points.csv", delimiter=",", skiprows=1)
t, x, pi, R, errR = d[:, 0], d[:, 1], d[:, 2], d[:, 4], d[:, 6]
sq = np.sqrt(x) / t
q4 = x ** 0.25 / t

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
rs = np.load(rf"{DIR}\zeros_rs.npy")
rs = rs[(rs > 105.44662305232609 + 0.5)]
zeros = np.concatenate([KNOWN, rs])

def metrics(e):
    return float(np.sqrt(np.mean(e ** 2))), float(np.max(np.abs(e))), float(np.mean(np.abs(e)))

def theory(N, n2=False):
    g = zeros[:N]
    w = 1.0 / (0.25 + g ** 2)
    main = (np.cos(np.outer(t, g)) * w[None, :]
            + np.sin(np.outer(t, g)) * (2 * g * w)[None, :]).sum(axis=1)
    est = R - sq * main
    if n2:
        g2 = g / 2.0
        w2 = 1.0 / (0.25 + g2 ** 2)
        n2t = (np.cos(np.outer(t, g2)) * w2[None, :]
               + np.sin(np.outer(t, g2)) * (2 * g2 * w2)[None, :]).sum(axis=1)
        est = est + q4 * n2t
    return est

print("== efecto del termino n=2 (x^(rho/2)) ==")
for N in (32, 64, 138, len(zeros)):
    a = metrics(pi - theory(N, False))
    b = metrics(pi - theory(N, True))
    print(f"  N={N:3d}: sin n2 RMSE={a[0]:8.4f} max={a[1]:8.3f} | con n2 RMSE={b[0]:8.4f} max={b[1]:8.3f}")

# donde esta el error maximo
e = pi - theory(len(zeros))
i = int(np.argmax(np.abs(e)))
print(f"\n  error maximo N={len(zeros)}: {e[i]:+.3f} en x={x[i]:.3e} (t={t[i]:.2f})")
print(f"  x de los mayores |e|: {[f'{v:.2e}' for v in x[np.argsort(np.abs(e))[::-1][:6]]]}")

# --- extension a T=1000 ---
def theta(tt):
    return (tt / 2) * np.log(tt / (2 * np.pi)) - tt / 2 - np.pi / 8 + 1.0 / (48 * tt)

def Z(tt):
    N = int(np.sqrt(tt / (2 * np.pi)))
    th = theta(tt)
    s = 0.0
    for n in range(2, N + 1):
        s += np.cos(th - tt * np.log(n)) / np.sqrt(n)
    s += np.cos(th)
    p = np.sqrt(tt / (2 * np.pi)) - N
    den = np.cos(2 * np.pi * p)
    C0 = 0.0 if abs(den) < 1e-8 else np.cos(2 * np.pi * (p * p - p - 1 / 16)) / den
    return 2 * s + ((-1) ** (N - 1)) * (tt / (2 * np.pi)) ** (-0.25) * C0

def find_zeros(tmin, tmax, step=0.08):
    ts = np.arange(tmin, tmax, step)
    zs = np.array([Z(v) for v in ts])
    out = []
    for i in range(len(ts) - 1):
        if zs[i] * zs[i + 1] < 0:
            a, b, fa = ts[i], ts[i + 1], zs[i]
            for _ in range(36):
                m = 0.5 * (a + b)
                fm = Z(m)
                if fa * fm <= 0:
                    b = m
                else:
                    a, fa = m, fm
            out.append(0.5 * (a + b))
    return np.array(out)

z2 = find_zeros(106.0, 1000.0, 0.08)
z_all = np.concatenate([KNOWN, z2])
print(f"\n== ceros hasta T=1000: {len(z_all)} ==")
for N in (138, 300, 500, len(z_all)):
    if N > len(z_all):
        continue
    g = z_all[:N]
    w = 1.0 / (0.25 + g ** 2)
    est = R - sq * (np.cos(np.outer(t, g)) * w[None, :]
                    + np.sin(np.outer(t, g)) * (2 * g * w)[None, :]).sum(axis=1)
    m = metrics(pi - est)
    print(f"  N={N:3d}: RMSE={m[0]:8.4f}  max={m[1]:8.3f}  MAE={m[2]:7.3f}")

np.save(rf"{DIR}\zeros_1000.npy", z_all)
print(f"[tiempo: {time.time() - T0:.2f} s]")
