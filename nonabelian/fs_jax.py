"""Batched JAX version of fourier_sector.py (exact sector + models), for GPU runs at small eps (LOG 68).
One call evaluates a batch of flux sectors m (B x 4) and returns exact, ladder-LG, branch and Bessel-switch values.
Conventions identical to fourier_sector.bookkeeping / coeffs / sector_* (validated by fs_jax_check.py)."""
import numpy as np
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)

Q = np.array([(0,0,1,0), (1,0,-1,0), (-1,1,0,0), (0,-1,0,0), (0,0,-1,1), (0,1,0,-1), (0,-1,1,0)])  # B,L-B,T-L,-T,R-B,T-R,B-T
CYC = np.array([[0,1,1,0,0,0,1], [0,0,0,0,1,1,1], [1,1,1,1,0,0,0]])
BASIS = [0, 1, 3, 4]
QbInv = np.round(np.linalg.inv(Q[BASIS].T.astype(float))).astype(int)
assert np.all(QbInv @ Q[BASIS].T == np.eye(4, dtype=int))
LADDER = [1, 2, 4, 5]; ENDS = [0, 3]; VERT = 6
L, T, B, R = 0, 1, 2, 3
K = np.eye(4)
for a, b, v in [(L, B, -.5), (L, T, -.5), (R, B, -.5), (R, T, -.5), (T, B, .5)]: K[a, b] += v; K[b, a] += v

def make(eps, r, n, fl, Kc=12, Nf=128):
    x = np.exp(-eps/2); q = x*x
    Rch = np.array([r]*6 + [2 - 2*r])
    Kq = int(np.ceil(np.log(1e-18)/np.log(q))) + 4
    th = 2*np.pi*np.arange(Nf)/Nf
    lfi = np.log(np.array([fl['f1'], fl['fT'], fl['fB'], fl['f3']], complex)); leta = np.log(complex(fl['eta']))
    ph = np.ones(7, complex); ph[0] = np.exp(-leta)                          # B carries eta^{-1}
    t = np.arange(-Kc, Kc + 1); T1, T2, T3 = [g.ravel() for g in np.meshgrid(t, t, t, indexing='ij')]
    KI = jnp.asarray((CYC.T[:, :, None]*np.stack([T1, T2, T3])[None]).sum(1))    # (7, Nt): CYC_i . t
    nst = 2*np.log(1/eps)/eps
    qk = jnp.asarray(q**np.arange(Kq)); E = jnp.exp(1j*jnp.asarray(th))
    Qj = jnp.asarray(Q); Kj = jnp.asarray(K); QbI = jnp.asarray(QbInv); Rj = jnp.asarray(Rch); phj = jnp.asarray(ph)

    def lqp(a):  # log (a; q)_inf, a: (..., Nf)
        return jnp.sum(jnp.log1p(-a[..., None]*qk), axis=-1)

    @jax.jit
    def batch(m):                                     # m: (Bt, 4) int
        mf = m.astype(jnp.float64)
        nu = m @ Qj.T + jnp.array([n, 0, 0, 0, 0, 0, 0])            # (Bt, 7)
        an = jnp.abs(nu).astype(jnp.float64)
        ez = mf @ Kj.T + jnp.array([0, 0, n/2, 0]) - 0.5*(an @ Qj)  # integers
        ezi = jnp.round(ez).astype(jnp.int64)
        ef_eta = -0.5*mf[:, B] + 0.5*an[:, 0]
        ex = jnp.sum((Rj - 1)*(-an/2), axis=1)
        logc = ef_eta*leta - mf @ lfi + ex*np.log(x)
        C = jnp.exp(logc)
        s = jnp.where(nu % 2 == 0, 1.0, -1.0)
        zeta = (s*phj)[:, :, None]*E[None, None, :]                     # (Bt, 7, Nf)
        Fex = jnp.exp(lqp(x**(2 - Rj[None, :, None] + an[:, :, None])/zeta) - lqp(zeta*x**(Rj[None, :, None] + an[:, :, None])))
        Flg = jnp.exp(x**(1 + nu[:, :, None])*(zeta - 1/zeta)/(1 - q))      # symmetric LG, signed nu
        cex = jnp.fft.fft(Fex, axis=-1)/Nf; clg = jnp.fft.fft(Flg, axis=-1)/Nf
        delta = jnp.zeros_like(cex).at[..., 0].set(1.0)
        idx = jnp.arange(7)
        isL = jnp.isin(idx, jnp.array(LADDER)); isE = jnp.isin(idx, jnp.array(ENDS))
        # models: per chiral coefficient arrays
        c_lad = jnp.where((isL | isE)[None, :, None], clg, delta)                       # bare ladder: 6 LG, vertical 1
        c_br = jnp.where(isE[None, :, None] | (isL[None, :] & (nu <= 0))[:, :, None], cex,
                         jnp.where(isL[None, :, None], clg, delta))
        sw = 0.5*(1 + jnp.tanh((nu - nst)/(nst/8)))
        c_bs = jnp.where(isE[None, :, None], cex, jnp.where(isL[None, :, None], sw[:, :, None]*clg + (1 - sw[:, :, None])*cex, delta))
        k0 = jnp.zeros((m.shape[0], 7), jnp.int64).at[:, jnp.array(BASIS)].set(-(ezi @ QbI.T))
        kk = jnp.mod(k0[:, :, None] + KI[None], Nf)                                   # (Bt, 7, Nt)
        def tsum(c):
            g = jnp.take_along_axis(c, kk, axis=2)
            return jnp.sum(jnp.prod(g, axis=1), axis=1)
        return C*tsum(cex), C*tsum(c_lad), C*tsum(c_br), C*tsum(c_bs), nu
    return batch
