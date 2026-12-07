# STATUS: U(2)_{(0,-2)} [4,0] <-> planar abelian mirror (as of 7 Dec 2026, after LOG 69)

Read this first. LOG.md (items 1-69) has every number; read individual items only when needed.
Conventions: thesis Unitary_Mirrors_1.tex (figure + caption of the planar mirror are right; eq. mirpartfun is wrong for N=2, F=4).
Summary of statements as integral identities: tldr_u2_4.tex.

## Established (computed, with scripts)
- 3d index identity electric <-> mirror, ~1e-5, also with background flux: I_el(n) = (x^{3(1-r)} w (y1y2)^2)^{n/2} I_mir(-n), n = 2,4,6 (LOG 1-8, 51-53).
- Higgs limit of the electric side -> Gr(2,4) GLSM on S^2, flux sector by flux sector, O(eps) (LOG 4, 9-12). This is the target Z_A.
- Bessel limit of the mirror (x^{|nu|} ~ eps): each chiral -> (x^R w^Q - x^{2-R} wbar^Q)/(1-q) for nu > 0, inverse form -1/w^Q for nu < 0 (LOG 34, 45);
  triangle rule drops one chiral per triangle; ladder chart gives X + Y/X + Z/X + W/Y + W/Z + q/W + mu.log w (LOG 28-32, 35).
- Ladder vacua = Gr(2,4) equivariant QC vacua, 1e-13 (LOG 32). rho = 1 exactly, ln q = kappa_el/2 (LOG 34). R-mixing cancels exactly, needs vertical R = 2-2r and the monopole R-mixing (LOG 33).
- 3d Bethe counts with the superpotential constraints: mirror 6 = electric 6 (LOG 44).
- Elliptic genus: ladder toric GLSM = small resolution of the conifold toric degeneration (index 8, Hodge 1,2,2,2,1); rho = 1 is the flop wall;
  EG_res - EG_Gr = D_loc{12} + D_loc{34} exactly; at FI = 0 the two local vacua run away (LOG 36-42). The naive endpoint EG overcounts by these 2 states.

## Established negative results (S^2 level)
- The bare ladder LG is NOT the S^2-level mirror: on the exact flux lattice it carries 2-7% of the index and misses 89% of the total (LOG 57, 69).
- ~90% of the index sits where the end chirals B and/or -T are on their inverse branch (K_eff = 1 on B or T) (LOG 57).
- Keeping inverse-branch chirals exact ("branch" model): 1.5% (eps 0.4), 19.6% (eps 0.3) off lattice-exact; Bessel-switch variant 6.4%, 12.9% (LOG 61-65, 69).
  The abelian benchmark is itself 30-96% off at eps 0.3-0.4 and 8-18% at 0.2 (LOG 66), so these trends are not evidence either way.
- eps = 0.2 partial GPU run: far tail improves with eps, region near s = m_T/n ~ -1.3 does not; not decisive (LOG 69).
- Sectors cannot be interpolated (LOG 68). Brute force at eps <= 0.1 is out of reach (~70x the eps = 0.2 cost).

## Open question
What is the 2d theory whose S^2 partition function equals Z_S2[Gr(2,4)] and which the mirror index flows to? Candidates:
  (C0) bare ladder LG (EHX/BCFKvS) with twisted masses: vacua right, S^2 lattice evidence says wrong;
  (C1) ladder with K-theoretic / CS-level-1 end sectors at B and T (LOG 58-60), whose 2d form is not derived;
  (C2) the 2d limit is a sum of several 2d sectors (regions of the 3d Coulomb branch on the circle), as in Aharony-Razamat-Willett-type 3d -> 2d reductions;
  (C3) the Marsh-Rietsch (Plucker-coordinate) LG of Gr(2,4), of which the ladder is one cluster torus chart; the flipped regions may be the other chart(s).

## Plan for the next round (method change)
1. Literature first (an afternoon, before any code): Marsh-Rietsch on Grassmannian LG mirrors; Gu-Sharpe nonabelian mirrors (their S^2 / vacuum checks);
   Aharony-Razamat-Willett on 3d -> 2d duality reductions; Closset et al. on 3d A-model on Sigma x S^1 and its 2d limit. Verify each citation; record what each says about (C0)-(C3).
2. eps-free test (the decisive one): compute Z_S2[Gr(2,4)] (End A, residue sum) at 3-4 points (xi, theta, mu). Compute Z_S2 of candidate (C0) directly in 2d:
   the integrals over Y and Z are Bessel-type (as for CP^1, README claim 15), leaving a low-dimensional integral. If Z[C0] != Z[Gr(2,4)], quantify the
   difference and test whether it is the conifold correction (LOG 41-42) or the end-sector contribution (C1).
3. Derive the 2d limit of an end sector analytically, using the abelian CS-pair results already proven (README claims 13-21: U(1)_{1/2}+Phi, J0 formula).
4. Optional side data: pruned B-T- partition at eps = 0.2 on Anant's M2 Mac (8 cores; needs resume-by-slab + weight pruning added to gpu_partition.py;
   validate the pruned eps = 0.4 run against the full one first; 5-min benchmark on the Mac before committing a night).

## Compute
- Cloud workspace: 2 cores, JAX CPU 125 sectors/s at eps 0.2; background jobs die after a reply; 10 min foreground.
- Anant's Mac M2 base, 8 cores: he runs commands, saves logs to ~/Downloads; read them via the device bridge.
- HF credits: exhausted. Kaggle free GPU (~30 h/week, 12 h sessions; T4s, weak in FP64) is a fallback. Ask before any paid compute.

## Key files
fourier_sector.py (CPU exact engine + models), fs_jax.py (batched JAX engine), gpu_partition.py, partition.py, elec_fourier.py (electric total),
eg*.py (elliptic genus), bme_constr.py (Bethe counts), ladder_cmp.py / count_mass.py (vacua), tldr_u2_4.tex.
