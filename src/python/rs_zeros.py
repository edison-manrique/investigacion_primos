"""Ceros de zeta por la formula de Riemann-Siegel (Z(t)) y validacion.

Z(t) = 2 * sum_{n<=N} cos(theta(t) - t ln n)/sqrt(n) + R(t)
N = floor(sqrt(t/(2*pi)))
R(t) = (-1)^(N-1) (t/(2*pi))^(-1/4) C0(p),  p = sqrt(t/(2*pi)) - N
C0(p) = cos(2*pi*(p^2 - p - 1/16)) / cos(2*pi*p)
"""
import numpy as np

def theta(t):
    return (t / 2) * np.log(t / (2 * np.pi)) - t / 2 - np.pi / 8 + 1.0 / (48 * t) + 7.0 / (5760 * t ** 3)

def Z(t):
    t = float(t)
    N = int(np.sqrt(t / (2 * np.pi)))
    if N < 1:
        return 0.0
    th = theta(t)
    s = 0.0
    for n in range(1, N + 1):
        if n == 1:
            ln_n = 0.0
        else:
            ln_n = np.log(n)
        s += np.cos(th - t * ln_n) / np.sqrt(n)
    p = np.sqrt(t / (2 * np.pi)) - N
    den = np.cos(2 * np.pi * p)
    if abs(den) < 1e-8:
        return 2 * s
    C0 = np.cos(2 * np.pi * (p * p - p - 1.0 / 16.0)) / den
    R = ((-1) ** (N - 1)) * (t / (2 * np.pi)) ** (-0.25) * C0
    return 2 * s + R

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

# validacion contra los 32 primeros
print("validacion Riemann-Siegel (Z) vs ceros conocidos:")
errs = []
for g in KNOWN:
    z = Z(g)
    # derivada numerica para estimar el error en t
    h = 1e-4
    d = (Z(g + h) - Z(g - h)) / (2 * h)
    est = g - z / d
    errs.append(est - g)
errs = np.array(errs)
print(f"  error maximo de posicion: {np.max(np.abs(errs)):.2e}")
print(f"  error medio: {np.mean(errs):.2e}")
print("  Z(gamma) en los ceros conocidos:", np.round([Z(g) for g in KNOWN[:6]], 4))

# buscar ceros por cambio de signo
def find_zeros(tmin, tmax, step=0.05):
    ts = np.arange(tmin, tmax, step)
    zs = np.array([Z(v) for v in ts])
    out = []
    for i in range(len(ts) - 1):
        if zs[i] == 0 or zs[i] * zs[i + 1] < 0:
            a, b = ts[i], ts[i + 1]
            fa = Z(a)
            for _ in range(40):
                m = 0.5 * (a + b)
                fm = Z(m)
                if fa * fm <= 0:
                    b = m
                else:
                    a, fa = m, fm
            out.append(0.5 * (a + b))
    return np.array(out)

if __name__ == "__main__":
    import sys
    zs = find_zeros(10.0, 300.0, 0.05)
    print(f"\nceros encontrados en [10,300]: {len(zs)}")
    print("primeros:", np.round(zs[:12], 6))
    if len(zs) >= 32:
        d = zs[:32] - KNOWN
        print(f"comparacion con los 32 conocidos: max|d|={np.max(np.abs(d)):.2e}")
    np.save(r"D:\MISION\primos\zeros_rs.npy", zs)
    json_txt = ", ".join(f"{v:.6f}" for v in zs)
    open(r"D:\MISION\primos\zeros_rs.txt", "w").write(json_txt)
    print("guardados zeros_rs.npy / zeros_rs.txt")
