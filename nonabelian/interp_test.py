"""Option 1, step 1: can sectors be INTERPOLATED? Demodulate by the FI carrier (S * prod_a f_a^{m_a}, f = FI fugacity of
node a, i.e. undo the omega^{-m} factor) and test cubic interpolation from stride-s samples along lines, eps = 0.2."""
import numpy as np, fourier_sector as FS
from scipy.interpolate import CubicSpline
FS.set_r(0.3); eps = 0.2; x = np.exp(-eps/2); ns = int(round(2*np.log(1/eps)/eps)); n = 4*ns
y3 = np.exp(1j*np.array([0.4, 1.1, -0.6])); y = list(y3) + [1/np.prod(y3)]; e = np.exp(0.9j); rat = [y[i+1]/y[i] for i in range(3)]
fl = {'eta': 1/e, 'f1': rat[0], 'fT': rat[1]*x**0.15, 'fB': rat[1]*x**-0.15, 'f3': rat[2]}
FI = np.array([fl['f1'], fl['fT'], fl['fB'], fl['f3']]); FI = FI/np.abs(FI)
rng = np.random.default_rng(0)
for trial in range(4):
    c = np.array([-2, -1, -3, -2])*ns + rng.integers(-12, 12, 4); d = np.zeros(4); d[trial] = 1   # axis-aligned (integer steps)
    ks = np.arange(-24, 25); pts = [tuple(np.round(c + k*d).astype(int)) for k in ks]
    S = np.array([FS.sector(p, x, fl, n, 12, 128) for p in pts])
    D = S*np.array([np.prod(FI**np.array(p)) for p in pts])          # demodulated
    for s in (2, 3):
        idx = np.arange(0, len(ks), s)
        best = min(((np.abs(CubicSpline(ks[idx], (D*np.exp(1j*w*ks))[idx])(ks) - D*np.exp(1j*w*ks))[s:-s].max()/np.abs(D).max(), w) for w in np.linspace(-np.pi, np.pi, 73)))
        print(f'   trial {trial} stride {s}: best extra carrier w={best[1]:.2f}: err {best[0]:.2e}', flush=True)
        for name, V in ():
            cs = CubicSpline(ks[idx], V[idx]); err = np.abs(cs(ks) - V)[s:-s].max()/np.abs(V).max()
            print(f"trial {trial} dir {np.round(d,2)} stride {s} {name:5s}: max interp err / max|S| = {err:.2e}", flush=True)
