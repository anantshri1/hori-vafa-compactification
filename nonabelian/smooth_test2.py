import numpy as np, fourier_sector as FS
FS.set_r(0.3)
for eps in (0.3, 0.2, 0.15):
    x = np.exp(-eps/2); ns = int(round(2*np.log(1/eps)/eps)); n = 4*ns
    y3 = np.exp(1j*np.array([0.4, 1.1, -0.6])); y = list(y3) + [1/np.prod(y3)]; e = np.exp(0.9j); rat = [y[i+1]/y[i] for i in range(3)]
    fl = {'eta': 1/e, 'f1': rat[0], 'fT': rat[1]*x**0.15, 'fB': rat[1]*x**-0.15, 'f3': rat[2]}
    c = np.array([-2, -1, -3, -2])*ns
    v = []
    for k in range(-15, 16):
        m = c.copy(); m[0] += k; v.append(FS.sector(tuple(m), x, fl, n, 12, 128))
    a = np.abs(np.array(v)); a /= a.max()
    mins = [k for k in range(1, 30) if a[k] < a[k-1] and a[k] < a[k+1]]
    print(f"eps={eps} nu*={ns}: |S| along L minima at k = {[m-15 for m in mins]}  spacing {np.diff(mins)}  (in u: {np.round(eps*np.diff(mins),2)})")
