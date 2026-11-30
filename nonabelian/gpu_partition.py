"""LOG 68: full-lattice totals at small eps on GPU (fs_jax): exact, bare ladder LG, branch, Bessel-switch models,
plus the four END pieces (tanh weights on nu_B, nu_-T, width w). Coverage vs the electric total (elec_fourier).
Usage: python gpu_partition.py eps hLRB Tlo Thi batch"""
import sys, time, numpy as np, jax, jax.numpy as jnp
import fs_jax as FJ, elec_fourier as EF
eps, h, Tlo, Thi, Bt = float(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
r = 0.3; x = np.exp(-eps/2); ns = int(round(2*np.log(1/eps)/eps)); n = 4*ns; w = 2.0
y3 = np.exp(1j*np.array([0.4, 1.1, -0.6])); y = list(y3) + [1/np.prod(y3)]; e = np.exp(0.9j); rat = [y[i+1]/y[i] for i in range(3)]
fl = {'eta': 1/e, 'f1': rat[0], 'fT': rat[1]*x**(r/2), 'fB': rat[1]*x**(-r/2), 'f3': rat[2]}
print(f"devices {jax.devices()}; eps={eps} nu*={ns} n={n} box L,R,B in [{-n-h},{h}] T in [{Tlo},{Thi}]", flush=True)
pre = (x**(3*(1-r))*e*(y[0]*y[1])**2)**(n/2); Tel = EF.index(y, e, n, x, r, 40, Nf=1024)/pre
print(f"electric-side total T = {Tel:.10e}", flush=True)
fb = FJ.make(eps, r, n, fl)
rngLRB = np.arange(-n - h, h + 1)
G = np.stack(np.meshgrid(rngLRB, rngLRB, rngLRB, indexing='ij'), -1).reshape(-1, 3)   # (L, B, R)
tot = np.zeros(4, complex); pieces = {k: np.zeros(4, complex) for k in ('B+T+', 'B-T+', 'B+T-', 'B-T-')}
t0 = time.time(); done = 0; ntot = len(G)*(Thi - Tlo + 1)
for mT in range(Tlo, Thi + 1):
    Mall = np.column_stack([G[:, 0], np.full(len(G), mT), G[:, 1], G[:, 2]])
    for s0 in range(0, len(Mall), Bt):
        M = Mall[s0:s0 + Bt]
        if len(M) < Bt: M = np.vstack([M, np.tile(M[-1:], (Bt - len(M), 1))]); pad = Bt - len(Mall[s0:s0 + Bt])
        else: pad = 0
        vals = [np.asarray(v) for v in fb(M)]; nu = vals[4]
        keep = slice(0, Bt - pad)
        V = np.stack(vals[:4], 1)[keep]; V = np.where(np.isfinite(V), V, 0)
        tot += V.sum(0)
        sB = 0.5*(1 + np.tanh(nu[keep, 0]/w)); sT = 0.5*(1 + np.tanh(nu[keep, 3]/w))
        for k, wt in (('B+T+', sB*sT), ('B-T+', (1-sB)*sT), ('B+T-', sB*(1-sT)), ('B-T-', (1-sB)*(1-sT))):
            pieces[k] += (wt[:, None]*V).sum(0)
        done += Bt - pad
    el = time.time() - t0
    print(f"  m_T={mT:4d} done {done}/{ntot} [{el:.0f}s, eta {el/done*(ntot-done)/3600:.2f} h]  exact {tot[0]:.6e}  ladder {tot[1]:.6e}  branch {tot[2]:.6e}  Bessel {tot[3]:.6e}", flush=True)
print(f"COVERAGE: exact lattice total {tot[0]:.8e} vs T {Tel:.8e}  rel {abs(tot[0]/Tel-1):.2e}")
for k, nm in ((1, 'bare ladder'), (2, 'branch'), (3, 'Bessel switch')):
    print(f"MODEL {nm:14s}: total {tot[k]:.8e}  |model/lattice-exact - 1| = {abs(tot[k]/tot[0]-1):.3e}")
for p, v in pieces.items():
    print(f"  piece {p}: exact {v[0]:.6e} ({abs(v[0])/abs(tot[0]):.3f}) | |ex-ladder| {abs(v[0]-v[1])/abs(tot[0]):.3f} | |ex-branch| {abs(v[0]-v[2])/abs(tot[0]):.3f} | |ex-Bessel| {abs(v[0]-v[3])/abs(tot[0]):.3f}")
