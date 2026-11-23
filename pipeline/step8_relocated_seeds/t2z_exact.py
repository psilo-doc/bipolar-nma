"""Exact t -> z conversion for any |t| (no overflow), matching FSL's T2z: z = -Phi^{-1}(P(T > |t|)) with sign.
log P(T>|t|) = log(0.5) + a*log(x) + b*log(1-x) - log(a) - betaln(a,b) + log(2F1(a+b,1;a+1;x)),  x = df/(df+t^2), a = df/2, b = 1/2.
Then z from log p: ndtri(exp(lp)) where representable, otherwise Newton on the normal log-survival function."""
import numpy as np
from scipy import special, stats
def log_t_sf(t, dof):
    t = np.abs(np.asarray(t, float)); a = dof / 2.0; b = 0.5
    x = dof / (dof + t * t)
    # series S = sum_n (a+b)_n/(a+1)_n x^n
    S = np.ones_like(x); term = np.ones_like(x)
    for n in range(0, 2000):
        term = term * (a + b + n) / (a + 1 + n) * x
        S = S + term
        if np.all(term < 1e-17 * S): break
    return np.log(0.5) + a * np.log(x) + b * np.log1p(-x) - np.log(a) - special.betaln(a, b) + np.log(S)
def z_from_logsf(lsf):
    lsf = np.asarray(lsf, float); z = np.empty_like(lsf)
    ok = lsf > -700
    z[ok] = -special.ndtri(np.exp(lsf[ok]))
    if (~ok).any():
        lp = -lsf[~ok]
        zz = np.sqrt(np.maximum(2 * lp - np.log(2 * lp) - np.log(2 * np.pi), 1.0))
        for _ in range(6):
            f = stats.norm.logsf(zz) + lp                                   # want logsf(z) = -lp
            fprime = -np.exp(stats.norm.logpdf(zz) - stats.norm.logsf(zz))  # d/dz logsf
            zz = zz - f / fprime
        z[~ok] = zz
    return z
def t_to_z(t, dof):
    """Signed z for an array of t; exact for small |t| (uses scipy directly) and for extreme |t| (series)."""
    t = np.asarray(t, float); out = np.empty_like(t)
    small = np.abs(t) < 30
    out[small] = np.sign(t[small]) * stats.norm.isf(stats.t.sf(np.abs(t[small]), dof))
    if (~small).any(): out[~small] = np.sign(t[~small]) * z_from_logsf(log_t_sf(t[~small], dof))
    return out
if __name__ == '__main__':
    dof = 1198
    for tt in [1, 5, 10, 20, 29.9, 30.1, 40, 60, 80, 100, 145.6]:
        ex = stats.norm.isf(stats.t.sf(tt, dof)) if tt < 37 else float('nan')
        print(f't={tt:6.1f}  z_series={t_to_z(np.array([tt]), dof)[0]:9.4f}  z_scipy_direct={ex:9.4f}')
