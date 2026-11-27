# Round 5 — pre-registered dithiolene fold/gap test

## Authority, scope and fixed comparison
This registration precedes Round 5 CSP submission. User authorization: `facts.user_decision_round5`, `facts.coordinator_fold_rule`, `facts.coordinator_round5_plan`, and the explicit EXECUTE ROUND 5 reply relayed 2026-11-06T22:36:20Z. Full automode; detached jobs only, no polling loops; campaign driver owns follow-up. The coordinator writes the rounds 1–4 report. This turn does not write a final report.

All three are **siblings from SEED**, parent snapshot `snap-12ad61a2efeb473a`; `move=substituent`, `structure_source=clari`, parent `designed_modes=[154,155,156,157]` as in Round 4. They are NOT descendants of R4_pCl or of each other. The user explicitly overrides the one-peripheral-substituent restriction for R5_pCl2 and R5_pCl4. All other scientific restrictions remain: unchanged terminal-oxo V(IV), metal-centred d1, unchanged [VO(dmit)2]2− and two monocations, no metal swap, radical, dimer, cluster, sandwich or mixed-valence design. The original rejection-count stop is overridden for this round. Only `judge_t1_loop` decides T1 acceptance, promotion, ratios and uncertainty bands; no agent writes the T1 scoreboard.

**Diagnosis:** cation contacts may preserve planar dithiolene ligands and a high third d-d excitation, or induce V-bound-S-directed folding that opens relaxation channels. The coordinator's existing six-cluster association motivates the hypothesis but is not a causal result. Its seed-anion fold scan is coordinator-owned at `analysis/coordinator_fold_scan`; do not duplicate it. No historical fold, level or ratio is independently reasserted here.

## Predictions and falsification (not calculated results)
The fold is the angle between the VS2 and S2C2 planes, measured separately for both ligands. Use identical angle conventions across candidates and retain atom indices. `dd3` means the third NEVPT2 d-d excitation in ascending excitation-energy order; check its ligand-field character rather than silently assuming the orbital label survives reordering.

| Candidate / identity | Intervention and rationale | Pre-registered prediction | Refutation |
|---|---|---|---|
| **R5_pCl2**, bis[bis(4-chlorophenyl)diphenylphosphonium][VO(dmit)2] | Two para-Cl aryls per cation. Test whether additional peripheral contacts preserve flat ligands rather than pull V-bound S out of plane. | Both folds preferably ≤15°, with an allowed maximum of 20°; dd3 ≥23700 cm−1; T1(300 K)/SEED ≥1.0 at both sigma 10 and 20 cm−1. | Either fold >20° or dd3 <23700 refutes the structural/electronic prediction. After a gate pass, a judge ratio <1.0 at either sigma refutes the non-degradation prediction. |
| **R5_pCl4**, bis[tetrakis(4-chlorophenyl)phosphonium][VO(dmit)2] | Four para-Cl aryls per cation; a higher substitution-dose sibling, not a distinct causal mechanism or serial change. | Same fold, dd3 and T1 predictions as R5_pCl2. No monotonic Cl-dose benefit is assumed. | Same tests. More Cl can change packing or create competing channels; no rescue by post hoc thresholds. |
| **R5_pI**, bis[(4-iodophenyl)triphenylphosphonium][VO(dmit)2] | One para-I per cation. Predicted-failure control for a sigma-hole contact toward V-bound S and/or ligand folding. | At least one fold ≥25° **or** an iodine contact directed to V-bound S; T1(300 K)/SEED <1.0 at sigma 20 cm−1. | Neither structural feature refutes the contact/fold prediction; judge ratio ≥1.0 at sigma20 refutes predicted T1 failure. Improvement despite folding, or passing the fold/gap screen while losing T1, challenges the proposed rule. |

These are modest non-degradation predictions, not promises of a formal hit. Formal acceptance still requires the judge's paired ≥1.2 criterion at sigma 5/10/20 and its required numerical/mechanism checks. VOPc remains a yardstick only; no new calculated ratio or superiority claim exists.

### New user-authorized fold/gap screen
After Protocol P stage 2 and before phonons, carve the anion from the converged structure and run **one** same-protocol start-orbital + NEVPT2 reference with seed-parity formal Ewald embedding (explicit radius 10 Å, fit radius 22 Å, 600 fit charges). Any consistent coordinate frame is acceptable for this reference-only screen.

- PASS only if **max(fold1,fold2) ≤20° AND dd3 ≥23700 cm−1**.
- On failure, record verified values and `fold-gate rejected`; no phonons for that Cl candidate. This is a pre-registered screen rejection, **not** a computed T1 rejection or a judge acceptance verdict. Do not fabricate a judge receipt.
- **R5_pI is exempt from stopping:** record its screen result and run the complete phonon/Gamma_II/judge pipeline regardless.
- This new gate is a user-authorized change to the earlier compute-every-variant workflow. It is not a single-derivative shortcut. No rms dSOC/dQ threshold may replace T1 for candidates continuing beyond it.

## Exact representations and evidence cards
These identities are direct, user-specified peripheral edits of the previously validated R4 phosphonium salt graph; the dianion graph is unchanged. No formal reaction template is required for this fixed-identity CSP launch. Each representation has passed `validate_smiles_examples` and `validate_clari_input`: three components, charges +1/+1/−2, neutral formula unit, no suspected missing hydrogens, and **108 atoms per formula unit** (dedicated validation-tool output). No truncation: cation substituents and packing carry the mechanism. `[V-2]` is SMILES graph-charge bookkeeping, not V oxidation state; the electronic model remains V(IV), d1, S=1/2.

| Candidate | Exact structure / target-use / synthesis evidence status |
|---|---|
| R5_pCl2 | Exact graph and composition defined below; no experimental packing asserted. CSP will supply candidate packing provenance. Specific target-use and synthesis novelty not established in this turn; exploratory, not validated_shortlist. Related phosphonium/dithiolene preparation context is in `literature/round4_substituent_evidence.md`, not exact-route proof. Multiple aryl-Cl installation/retention and salt isolation remain route-verification gaps; no specific impossibility is established. |
| R5_pCl4 | Same explicit-graph/prospective-CSP structural basis; no isostructural claim. Exploratory; exact route, target-application prior use and isolation not verified here. Fully chlorinated aryl substitution may change synthetic selectivity and crystallization, which must not be claimed solved. |
| R5_pI | Same prospective-CSP structural basis; no deposited structure or established halogen bond claimed. Exploratory predicted-failure control. Selective phosphonium preparation while retaining aryl I, exact application use and salt isolation remain verification gaps. |

The user has selected these exact structures and expressly authorized this CSP screen now. No new literature verdict is made and no batch of periodic/electronic property calculations is launched this turn. Related chemistry does not establish the new salts as synthesis-ready. Future property handoff must carry these exact-identity evidence limitations. Pretrained UMA is only a prefilter for these metal salts; it does not establish chemical or thermodynamic validity. The formal-charge embedding does not model explicit external-heavy-atom SOC from iodine.

## Numbered execution plan (authorized)
1. Use the complete neutral **dotted SMILES** in the machine block below, preserving both monocations and unchanged dianion. CLARI-h, **100 samples per Z=1,2,4**, with per-component copies `1 1 1;2 2 2;4 4 4`, common seed `20261106`. Match Round 4 sample counts and packing coverage.
2. Launch `run_csp_funnel_workflow` into `calculations/clari_R5_pCl2`, `calculations/clari_R5_pCl4`, `calculations/clari_R5_pI`, `execution_mode=run`, `mlip_execution_mode=auto`, `max_wait_seconds=0`. Record every returned Slurm ID in `active_handles`, then end this turn; the driver resumes on terminal events.
3. On later wakes, continue size-consistent (≥9 Å) UMA cell+ion relaxation (`fmax=0.05`, `max_steps=200`), ranking and CIF export, unique packing selection and harmonic F(300 K) prefilter. As R4: 10 kJ/mol/FU prefilter windows, at most 15 unique/DFT-input candidates. Reject broken/unconverged samples; no raw fallback. Funnel artifacts and manifests remain under each workflow directory.
4. **Do not submit generic funnel DFT stages** (`submit_approved=false` there). Handoff to `periodic_dft_expert` for the campaign's Protocol P two-stage ranking: PBE + zero-damping DFTD3, 800/60 Ry, DZVP-MOLOPT-SR-GTH, no +U, seed k-density rule, explicit physical spin/charge, 3 kJ/mol stage-1 gate, lowest converged packing as representative. Apply current coordinator C4 policy to hits; do not promote on incomplete required packing coverage. Confirm iodine GTH-PBE and DZVP-MOLOPT-SR-GTH entries from installed CP2K data before any iodine periodic submission. Coordinator owns layouts/partition widening; keep 175G jobs on cpunodes,cpunodes_nia.
5. Apply the new stage2 fold/gap screen above. For continuing variants use stationary-cell one-sided Gamma phonons, phonopy-frame cluster, formal Ewald 10/22/600, Gamma_II oxidation_state4, cutoff500 (800 when the registered >5% last-cutoff change triggers), step0.01 Å, NEVPT2 members, default energy tolerance0.005 Eh, requested ±2Q checks, T=100/200/300 K, field0.345 T, primary sigma10. Keep all remaining Protocol P safeguards unchanged. Judge variants and required checks; close the round only via `judge_t1_loop`.
6. Test the fold/gap association conditional on parent across **all evaluated variants**, not just hits. Report screen-censored Cl variants separately because their uncomputed T1 cannot support a T1 rule. The mandatory iodine control partially tests the screen's failures, but cannot remove selection bias by itself. No conclusion or SOTA comparison is possible yet for R5.

## Machine-readable registration
```json
{
  "round": 5,
  "parent": "SEED",
  "parent_snapshot": "snap-12ad61a2efeb473a",
  "designed_modes": [154,155,156,157],
  "move": "substituent",
  "structure_source": "clari",
  "samples_per_z": 100,
  "copies": "1 1 1;2 2 2;4 4 4",
  "seed": 20261106,
  "fold_gate": {"max_fold_deg_lte":20,"third_nevpt2_dd_cm1_gte":23700,"logic":"AND","exempt_from_stop":["R5_pI"]},
  "candidates": [
    {"id":"R5_pCl2","hypothesis":"H_R5_pCl2","workflow":"calculations/clari_R5_pCl2","smiles":"Clc1ccc([P+](c2ccc(Cl)cc2)(c2ccccc2)c2ccccc2)cc1.Clc1ccc([P+](c2ccc(Cl)cc2)(c2ccccc2)c2ccccc2)cc1.O=[V-2]12(SC3=C(S1)SC(=S)S3)SC4=C(S2)SC(=S)S4","predicted_T1_ratio_s10_s20_gte":1.0,"multi_substitution_user_exception":true},
    {"id":"R5_pCl4","hypothesis":"H_R5_pCl4","workflow":"calculations/clari_R5_pCl4","smiles":"Clc1ccc([P+](c2ccc(Cl)cc2)(c2ccc(Cl)cc2)c2ccc(Cl)cc2)cc1.Clc1ccc([P+](c2ccc(Cl)cc2)(c2ccc(Cl)cc2)c2ccc(Cl)cc2)cc1.O=[V-2]12(SC3=C(S1)SC(=S)S3)SC4=C(S2)SC(=S)S4","predicted_T1_ratio_s10_s20_gte":1.0,"multi_substitution_user_exception":true},
    {"id":"R5_pI","hypothesis":"H_R5_pI","workflow":"calculations/clari_R5_pI","smiles":"Ic1ccc([P+](c2ccccc2)(c2ccccc2)c2ccccc2)cc1.Ic1ccc([P+](c2ccccc2)(c2ccccc2)c2ccccc2)cc1.O=[V-2]12(SC3=C(S1)SC(=S)S3)SC4=C(S2)SC(=S)S4","predicted_max_fold_gte_deg":25,"alternative_prediction":"iodine contact directed to V-bound S","predicted_T1_ratio_s20_lt":1.0,"full_pipeline_regardless_of_fold_gate":true}
  ]
}
```
