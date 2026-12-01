import math, json
import numpy as np

N = 100_000_000
GAMMA = 0.5772156649015328606

print("cribando hasta", N, "...", flush=True)
sieve = np.ones(N + 1, dtype=bool)
sieve[:2] = False
for i in range(2, math.isqrt(N) + 1):
    if sieve[i]:
        sieve[i*i::i] = False
primes = np.flatnonzero(sieve)
print("primos:", len(primes), flush=True)

def li_vec(x):
    x = np.asarray(x, dtype=np.float64)
    t = np.log(x)
    s = GAMMA + np.log(t) + t
    a = t.copy()
    k = 1
    while k < 250:
        k += 1
        a = a * t * (k - 1) / (k * k)
        s = s + a
        if np.max(np.abs(a)) < 1e-16:
            break
    return s

LI2 = float(li_vec(np.array([2.0]))[0])

def mobius_upto(n):
    mu = np.ones(n + 1, dtype=np.int64)
    is_prime = np.ones(n + 1, dtype=bool)
    is_prime[:2] = False
    for p in range(2, n + 1):
        if is_prime[p]:
            for m in range(p, n + 1, p):
                if m > p:
                    is_prime[m] = False
                mu[m] *= -1
            pp = p * p
            for m in range(pp, n + 1, pp):
                mu[m] = 0
    return mu

MU = mobius_upto(64)

def R_vec(x):
    x = np.asarray(x, dtype=np.float64)
    out = np.zeros_like(x)
    nmax = int(math.floor(math.log2(float(np.max(x))))) + 1
    for n in range(1, nmax + 1):
        if MU[n] != 0:
            y = np.power(x, 1.0 / n)
            out += (MU[n] / n) * li_vec(y)
    return out

def pi_of(xs):
    return np.searchsorted(primes, xs.astype(np.int64), side="right").astype(np.int64)

# puntos uniformes en t = ln x
M = 2000
t = np.linspace(math.log(1e4), math.log(N), M)
x = np.round(np.exp(t)).astype(np.int64)
x = np.unique(x)
t = np.log(x.astype(np.float64))
pi = pi_of(x)
Li = li_vec(x.astype(np.float64)) - LI2
R = R_vec(x.astype(np.float64))
errLi = pi - Li
errR = pi - R
normLi = errLi * t / np.sqrt(x)
normR = errR * t / np.sqrt(x)

with open(r"D:\MISION\primos\riemann_points.csv", "w", encoding="utf-8") as f:
    f.write("t,x,pi,Li,R,errLi,errR,normLi,normR\n")
    for i in range(len(x)):
        f.write(f"{t[i]:.12f},{int(x[i])},{int(pi[i])},{Li[i]:.10f},{R[i]:.10f},"
                f"{errLi[i]:.10f},{errR[i]:.10f},{normLi[i]:.10f},{normR[i]:.10f}\n")

rows = []
for k in range(3, 9):
    xx = 10**k
    p = int(pi_of(np.array([xx]))[0])
    li = float(li_vec(np.array([float(xx)]))[0]) - LI2
    rr = float(R_vec(np.array([float(xx)]))[0])
    rows.append((k, xx, p, li, rr, p - li, p - rr))
    print(f"1e{k}: pi={p}  Li={li:.3f} (err {p-li:+.3f})  R={rr:.3f} (err {p-rr:+.3f})")

with open(r"D:\MISION\primos\riemann_powers.csv", "w", encoding="utf-8") as f:
    f.write("k,x,pi,Li,R,errLi,errR\n")
    for k, xx, p, li, rr, e1, e2 in rows:
        f.write(f"{k},{xx},{p},{li:.10f},{rr:.10f},{e1:.10f},{e2:.10f}\n")

print("\nResumen sobre", len(x), "puntos:")
print(f"Li: RMSE={np.sqrt(np.mean(errLi**2)):.4f}  max|e|={np.max(np.abs(errLi)):.4f}")
print(f"R : RMSE={np.sqrt(np.mean(errR**2)):.4f}  max|e|={np.max(np.abs(errR)):.4f}")
print(f"normLi rango: [{normLi.min():.4f}, {normLi.max():.4f}]")
print(f"normR  rango: [{normR.min():.4f}, {normR.max():.4f}]")
