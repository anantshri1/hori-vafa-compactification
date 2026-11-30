#!/bin/bash
# LOG 68: GPU full-lattice totals. Gate 1: JAX vs CPU sector engine (1e-8). Gate 2: reproduce the CPU eps = 0.4 lattice
# totals (exact -0.87614514+2.59807327i, branch -0.84393122+2.57132311i, Bessel -0.94778150+2.75778861i). Then eps = 0.2.
set -e; date -u; nvidia-smi -L || true
python fs_jax_check.py 0.3
python gpu_partition.py 0.4 5 -30 8 512
python gpu_partition.py 0.2 16 -96 24 512; date -u
