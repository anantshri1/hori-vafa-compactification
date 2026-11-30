"""Gate: batched JAX engine vs CPU fourier_sector (exact, ladder LG, branch, Bessel switch) on random sectors."""
import numpy as np, time, fourier_sector as FS, fs_jax as FJ, sys
eps, r = float(sys.argv[1]) if len(sys.argv) > 1 else 0.3, 0.3
x = np.exp(-eps/2); ns = int(round(2*np.log(1/eps)/eps)); n = 4*ns
FS.set_r(r)
y3 = np.exp(1j*np.array([0.4, 1.1, -0.6])); y = list(y3) + [1/np.prod(y3)]; e = np.exp(0.9j); rat = [y[i+1]/y[i] for i in range(3)]
fl = {'eta': 1/e, 'f1': rat[0], 'fT': rat[1]*x**(r/2), 'fB': rat[1]*x**(-r/2), 'f3': rat[2]}
rng = np.random.default_rng(1)
M = np.array([-2, -1, -3, -2])*ns + rng.integers(-2*ns, ns, (24, 4))
fb = FJ.make(eps, r, n, fl); t0 = time.time(); ex, lg, br, bs, nu = [np.asarray(v) for v in fb(M)]; tj = time.time() - t0
err = [0, 0, 0, 0]; refs = []
for i, m in enumerate(M):
    m = tuple(int(v) for v in m)
    ref = [FS.sector(m, x, fl, n, 12, 128), FS.sector_lg(m, x, fl, n, 12, 128), FS.sector_branch(m, x, fl, n, 12, 128), FS.sector_bessel(m, x, fl, n, 12, 128, 1.0)]
    refs.append(ref)
refs = np.array(refs); got = np.stack([ex, lg, br, bs], 1)
for k in range(4):
    ok_ = np.isfinite(refs[:, k]); err[k] = np.abs(got[ok_, k] - refs[ok_, k]).max()/np.abs(refs[ok_, k]).max()
print(f"eps={eps}: max |JAX-CPU| / max|CPU|  exact {err[0]:.1e}  ladderLG {err[1]:.1e}  branch {err[2]:.1e}  Bessel {err[3]:.1e}  (jax batch {tj:.1f}s incl. compile)")
ok = max(err) < 1e-8
print("JAX GATE", "PASSED" if ok else "FAILED"); sys.exit(0 if ok else 1)
