# Methods note: how the powder-averaged T1 was computed

Every T1 in this package is the inverse of an orientation-averaged relaxation rate. Per-orientation lifetimes were
never averaged.

## Procedure
1. **Field orientations.** The 0.345 T field was applied along each point of a 14-point Lebedev grid on the unit sphere:
   - 6 octahedral directions (±x, ±y, ±z), weight 1/15 each;
   - 8 cube-diagonal directions (±1, ±1, ±1)/√3, weight 3/40 each.
   The weights sum to 1.
2. **Rate per orientation.** For each direction, the ion Hamiltonian in that field is diagonalized. The two-phonon
   spin-flip rates are then summed over all phonon pairs, giving W = W_up + W_down (= 1/T1 for that orientation).
3. **Average the rates.** The weighted arithmetic mean of the 14 rates is taken: ⟨W⟩ = Σᵢ wᵢ Wᵢ.
4. **Invert once.** The reported powder value is T1 = 1/⟨W⟩. This equals the weighted harmonic mean of the 14
   per-orientation T1 values; it is not their arithmetic mean.

## Where this is in the code (El Agente repository, commit 91594fcc)
- `gamma2_powder` (`Hypothesis_generation/skill_library/periodic_dft/excited_state_raman.py`, line 350) loops over the
  directions, calls `gamma2_direction` (line 339) for each, and accumulates the weighted rate.
- `lebedev14` (`Hypothesis_generation/skill_library/periodic_dft/spin_relaxation.py`, line 484) gives the grid and
  weights.
- The same `gamma2_powder` call produced every T1 reported:
  - `compute_excited_state_spin_relaxation` (the T1 tool): T1 = 1/rate at line 1263 of `excited_state_raman.py`;
  - `judge_t1_loop` (the independent validator; `t1_loop.py`, lines 95 and 150);
  - `t1_sampling.py`, which produced the dense-sampling, σ-resolved values in `data/t1_vs_sigma.csv` (line 124).

## Sentence for the Methods
"The powder-averaged rate was obtained as the weighted mean of 1/T1 over a 14-point Lebedev grid of field orientations
(6 points with weight 1/15, 8 with weight 3/40), and the reported T1 is the inverse of this mean rate."
