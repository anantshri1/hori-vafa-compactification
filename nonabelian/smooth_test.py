"""Option 1 groundwork: is the exact sector S(m), after removing its explicit FI/eta phases, smooth in u = eps m?
Scan a line through the ladder point along each node direction at eps = 0.3; print |S| and the phase increments."""
import numpy as np, fourier_sector as FS
FS.set_r(0.3); eps = 0.3; x = np.exp(-eps/2); n = 32
y3 = np.exp(1j*np.array([0.4, 1.1, -0.6])); y = list(y3) + [1/np.prod(y3)]; e = np.exp(0.9j); rat = [y[i+1]/y[i] for i in range(3)]
fl = {'eta': 1/e, 'f1': rat[0], 'fT': rat[1]*x**0.15, 'fB': rat[1]*x**-0.15, 'f3': rat[2]}
c = np.array([-16, -8, -24, -16])
for a, nm in enumerate('LTBR'):
    vals = []
    for k in range(-6, 7):
        m = c.copy(); m[a] += k; vals.append(FS.sector(tuple(m), x, fl, n, 12, 128))
    v = np.array(vals); dph = np.angle(v[1:]/v[:-1])
    print(f"{nm}: |S| {np.round(np.abs(v)/np.abs(v).max(), 2)}\n   dphase {np.round(dph, 2)}")
