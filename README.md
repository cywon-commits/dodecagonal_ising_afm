# dodecagonal_ising_afm

Ground state of the nearest-neighbour Ising antiferromagnet on the ideal
twelvefold (dodecagonal) square-triangle tiling: exact ground-state energy,
residual entropy, and dependence on the tiling.

## Main results

- Number of frustrated bonds on the n-th inflation: `N_f = N_tri/2 + c1 + c4 = N_tri/2 + 2 V_{n-1}`
  (`c1`: isolated triangles, `c4`: four-triangle clusters, `V_{n-1}`: vertices of the parent tiling).
- Limit: `N_f/N_b = 2 - sqrt(3)`, `E_0/(J N_b) = -(2 sqrt(3) - 3) = -0.4641`.
- Ground states = perfect matchings of a planar graph; residual entropy `s_0 = 0.1354 k_B` per spin.
- For any orientation `tau` of the hexagons in the dodecagon decoration, `c1 + c4 = 2 V_{n-1}` is invariant and the
  excess `X = N_f - N_tri/2` obeys `X >= (3/2) V_{n-1}`; the ideal (majority-rule) tiling has `X = 2 V_{n-1}`,
  the lowest value found numerically is about `1.75 V_{n-1}`; see `paper/`, Sec. 6.

- Finite temperature (tiling free to rearrange): the spin free energy favours demixing into triangular + square
  domains; with the random-tiling entropy 0.12 k_B per vertex the dodecagonal phase is estimated to be unstable below
  `k_B T* = 1.5 J` for antiferromagnetic coupling and stable at all temperatures for ferromagnetic coupling.

- Triangle + 30-degree-rhombus tilings (the actual lambda* tilings of the hard-core square-shoulder model), couplings
  `J_lam` on tile edges and `J_1` on core contacts: the tiling is selected at T = 0 only when the frustration cannot be
  put on one kind of bond; for antiferromagnetic `J_1 >= J_lam` the random tiling is stable at all temperatures.

## Layout

- `paper/` – LaTeX draft (`ising_dodecagonal_groundstate.tex`) and figures.
- `code/` – Python scripts (flat imports; run from inside `code/`).
- `data/` – triangle-rhombus tilings generated with the code of `cywon-commits/hardcore_square_shoulder`.

| script | purpose |
|---|---|
| `st.py` | Stampfli inflation on periodic approximants (majority / uniform / random rule), cluster statistics |
| `gs.py` | exact minimum T-join (networkx) = ground-state energy, n <= 3 |
| `cert.py` | lower-bound certificate (fractional T-cut packing), load check |
| `lemma.py` | exhaustive check of the structural lemmas, n = 0..5 |
| `vtypes.py` | parent-tile statistics (m of triangles, square patterns, bond types) |
| `lab.py` | two-level classification of tiles |
| `rule.py` | local construction of a ground state (upper bound), full verification |
| `chain.py` | chains of Mm bonds (squares / m=1 triangles) |
| `ent.py`, `ent2.py` | Kasteleyn-Pfaffian count of ground states (residual entropy) |
| `bf.py` | brute-force check on the smallest approximant |
| `figs.py` | figures of the paper (`python3 figs.py ../paper/figures`) |
| `tdep.py`, `fast.py`, `feat.py` | excess X for arbitrary hexagon orientations (exact matching), local statistics |
| `anneal.py`, `anneal2.py` | simulated annealing of the exact X (`anneal_cont_22.json`: best orientation found, X = 316 at V' = 181) |
| `oddgraph.py` | odd-cluster matching estimate versus exact X |
| `csp.py`, `csp_eval.py` | search for orientations with prescribed local environments (frustration of the local rules) |
| `kw.py` | Ising free energy on periodic tilings from Kac-Ward determinants on the torus (the curves use the largest of the four terms: an estimate, not the signed sum), tiling constructors, local counts |
| `kw_path.py`, `kw_path_ideal3.py`, `kw_path_tr.py`, `kw_path_check_tr.py` | signed four-term sum for large tori by continuation of the square roots in the complex K plane; comparison with the largest-term estimate on the 2521-spin approximant and on triangle-rhombus samples at the stability boundary |
| `kw_signed.py`, `kw_check181.py` | signed four-term sum from the eigenvalues of the Kac-Ward matrices (small systems), validation against enumeration, comparison with the largest-term estimate on the 181-spin approximant |
| `ftemp.py`, `tstar.py`, `ferro.py`, `fig_ftemp.py` | free-energy curves, stability temperature T*, ferromagnetic comparison, figure |
| `tr_samples.py` | generate triangle-rhombus tilings from the square-shoulder repository (needs `numba`) |
| `tr.py`, `tr_ground.py` | two-coupling Ising model on triangle-rhombus tilings, T = 0 energies versus the demixed state |
| `tr_kw.py`, `fig_tr.py` | free-energy estimates (largest Kac-Ward term) and stability figure for triangle-rhombus tilings |
| `tr_core.py`, `tr_protected.py`, `fig_tr_chains.py` | protected regime J_1 > J_lam: core-contact chains, effective chain model, residual entropy (Kasteleyn), frozen edges |
| `tr_r.py`, `tr_phase.py`, `fig_tr_phase.py` | all-antiferromagnetic model: energy cost versus r = J_1/J_lam, stability boundary T*(r) |
| `enum_small.py` | exhaustive minimum of X over all orientations on the 13-vertex parent |

## Requirements

Python 3 with `numpy`, `scipy`, `networkx`, `matplotlib`, `pymatching`.

## Reproduce

```
cd code
python3 lemma.py            # lemmas, n = 0..5
python3 cert.py 3 pm        # lower bound + independent matching
python3 rule.py 2 3 4 5     # constructive upper bound
python3 ent2.py 4           # ln g and entropy per spin
```
