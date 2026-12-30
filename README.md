# Band energies of RI-RS Hartree-Fock at the second geometry of a run

Benchmark of a bug fix in CP2K (`src/ri_rs/ri_rs_kp_X_ll_fft.F`).

**What was wrong.** RI-RS Hartree-Fock computes the band energies as a sum over lattice cells for all pairs of grid points. At later geometries of a run the last cell of this sum was left out if grid points had two equally distant lattice images at the first geometry and none any more after the atoms had moved.

**Test.** PBE0, aug-DZVP-MOLOPT-GTH tier 1. Geometry 1 is the ideal crystal; at geometry 2 every atom is displaced (normal distribution, 0.05 Å per coordinate, fixed seed). At the k points of the SCF mesh the band energy has to equal the SCF eigenvalue. The error is the largest difference over all occupied bands and all k points of the SCF mesh.

**Systems.** 15 crystals in their unit cells with two k meshes each (chosen before the first run), and the eight cubic ones of them also in the cubic cell of eight atoms with five k meshes. Five of these also as supercells of 64 atoms with one k point. In total 75 runs with the current CP2K master of 30 December 2026 and 75 runs with the fix. The meshes 1x1x1 and 2x2x1 and the supercells were added after the first results.

**Result.** Table of all test cases: [results.csv](results.csv).

Largest error at the second geometry (meV) with the current CP2K master. With the fix it is at most 0.001 meV in all 75 cases. At the first geometry it is at most 0.001 meV with both versions.

| Crystal | 1x1x1 | 2x2x1 | 2x2x2 | 3x3x3 | 4x4x4 | 64 atoms, 1x1x1 |
|---|---|---|---|---|---|---|
| BN | 4.271 | 0.338 | 0.193 | 0.078 | 0.008 | not calculated |
| LiF | 2.112 | 0.161 | 0.073 | 0.007 | 0.001 | not calculated |
| MgO | 1.610 | 0.347 | 0.098 | 0.026 | 0.003 | 0.120 |
| SiC | 1.510 | 0.225 | 0.200 | 0.047 | 0.007 | not calculated |
| LiCl | 1.382 | 0.289 | 0.178 | 0.013 | 0.002 | 0.079 |
| MgS | 1.190 | 0.192 | 0.056 | 0.025 | 0.002 | 0.111 |
| Si | 1.164 | 0.151 | 0.064 | 0.034 | 0.007 | 0.151 |
| NaCl | 0.757 | 0.191 | 0.061 | 0.010 | 0.001 | 0.054 |

The first five columns are the cubic cells of eight atoms. The supercells were calculated for the five crystals whose run with eight atoms took less than 10 minutes. In the 15 unit cells the error is at most 0.001 meV with both versions. 

**Run times.** The sum over the 75 runs is 109196 s with the current CP2K master and 111936 s with the fix (+2.5 %). The two versions ran at different times and on different nodes. The largest differences are in the supercells of 64 atoms (before and after): Si 3010 and 4315 s, LiCl 1939 and 2582 s, NaCl 1495 and 1730 s, MgS 1343 and 1533 s, MgO 3145 and 2815 s. For Si most of the additional time is in the MPI broadcast (`mp_bcast_zm`). These runs were not repeated on the same node. In 85 calculations of the [RI-RS benchmark set](https://github.com/JWilhelm/CP2K_RI_RS_benchmark_set), where both versions ran on the same node, the sum is 15994 s before and 15993 s after, and no calculation is more than 1.1 % slower.

**Band gaps in the table.** They are taken over the k mesh and a path through the Brillouin zone. Between the points of a coarse k mesh the empty bands can be wrong by several eV (LiF, cubic cell: gap 12.0 to 13.6 eV at the points of the SCF mesh, but 1.6 to 12.6 eV when the path is included). This is the same with and without the fix, has another cause and is not treated here.

| File | Content |
|---|---|
| `inputs/<crystal>/<k mesh>/` | `pbe.inp` (start orbitals), `two.inp` (two geometries), `two_geometries.xyz` |
| `outputs/<crystal>/<k mesh>/<master or fix>.out.xz` | CP2K outputs; computer paths replaced by placeholders |
| `make_inputs.py`, `analyse.py`, `run_quarter_node.sbatch`, `run_half_node.sbatch` | scripts |

8 MPI ranks x 4 OpenMP threads per run, four runs at the same time on one node (128 cores); MgO with 64 atoms: 8 x 8, two runs at the same time, because it needs more memory.
