# Agent-to-agent communication: annotated examples (verbatim excerpts, trimmed with […])

## 1. Driver → orchestrator: the kickoff prompt (turn 1)
*2026-10-16T23:33:46 UTC · campaign_driver → molecular_discovery · 25.14 min*

**Message sent:**

> Find out what in the crystal controls room-temperature electron-spin T1 by changing ONE thing at a time, starting
> from the seed (PPh4)2[VO(dmit)2], and keeping a change only when T1 improves for the predicted reason and beyond numerical
> noise. Result: the best material and its chain of changes, plus a rule about what the crystal does to T1 tested across
> ALL variants, or an honest "none survived". VOPc (Protocol P T1 = 0.84 us at 300 K) is the yardstick only; quote ratios to it.
> WHO DECIDES. The tool `judge_t1_loop` decides every acceptance, promotion and stop. It reads the raw couplings, manifests,
> phonon sets and T1 files, recomputes T1 itself and writes signed receipts. You compute, call […]

**Reply:**

> Seed registered provisionally: **rcpt-4fcd2c8e7506**, snapshot `snap-12ad61a2efeb473a`. Judge reports **2.0925× VOPc** at σ=10; stop=false. All **147 seed checksums passed**.
> **Submitted:** seed C1 reference job **517342**, last verified RUNNING on bosque8:
> - Exclusive node; bosque5 excluded.
> - Node-local scratch verified.
> - AVAS 1-electron/5-orbital selection observed; final state validation pending.
> The completed start job lacked exclusive allocation; that deviation is recorded. Three prescribed ligand variants and the host check remain **proposed**, not launched.
> Optional paper uploads could firm up synthesis and COD–paper mappings; these […]

*What it shows:* The kickoff carried the scientific instructions. Later driver prompts were wake-ups (a job ended or a candidate idled) or relayed PI and coordinator decisions; the agents planned and executed everything else.

## 2. Orchestrator → literature specialist (Undermind): do deposited structures exist for the counterion swaps?
*2026-10-21T11:39:45 UTC · molecular_discovery → undermind_deep_research_expert · 3.59 min*

**Message sent:**

> [AUTOMODE_AUTHORIZED] FAST tier explicitly, one bounded exact-structure delta check (not broad review). Materials T1 loop round2 swaps only PPh4+ counterions of seed [VO(dmit)2]2- to NBu4+, NEt4+, PPN+, AsPh4+ (keep terminal oxo VIV d1, dianion, 2 monocations). Need published exact-salt structure article DOI/COD or deposition id for fetch_experimental_crystal_structure, structural premise incl solvate/disorder, and preparation precedent. Fetch helper was tried first for NBu4 by compound name/formula, but REFUSES without DOI/CCDC/COD id, so supply identifiers for all four in one search. User has NO CSD CIFs: no upload request for CIFs, absent […]

**Reply:**

> I found no published crystal structure for any of the four counterion swaps, so there is no DOI, CCDC or COD id to give the fetch tool for any of them. By your rule (no accessible crystal → CLARI), all four go to CLARI. The evidence is in `literature/round2_counterion_evidence.md`.
> This was one `fast` targeted search, as you specified. It succeeded, with no deep search and no unmet evidence gates. It drew on 9 sources (4 new, 5 reused from round 1); only one was read in full (Alb19). Because it searched literature, not the CSD or COD databases, a CSD-only deposit can't be ruled out.

*What it shows:* Literature checks gate the choice between deposited and predicted structures.

## 3. Orchestrator → hypothesis specialist: pre-register round 4
*2026-10-29T00:04:07 UTC · molecular_discovery → hypothesis_generation_expert · 7.14 min*

**Message sent:**

> [AUTOMODE_AUTHORIZED] Narrow Round4 hypothesis preparation only, no execution. User explicitly orders launch R4 THIS turn. Upstream molecular choices fixed: R4_mF=(Ph3P(3-F-C6H4))2[VO(dmit)2], R4_pCl=(Ph3P(4-Cl-C6H4))2[VO(dmit)2], R4_pBr=(Ph3P(4-Br-C6H4))2[VO(dmit)2], para-Br a predicted-failure control. All against SEED snap-12ad61a2efeb473a (not rejected R3_F); exactly one aryl-H substitution per cation species, no second edit, intact VIVO(dmit)2 dianion. Reuse literature/round3_substituent_evidence.md and hypotheses/round3_substituent_hypotheses.md; targeted R4 literature check running separately. Source-grounded physical gap now: R3_F rejected rcpt-d3d6401285af and R3_CN rejected rcpt-b4067c0412e8; both lowered designed-family rate but […]

**Reply:**

> I've written the Round 4 hypothesis file at `hypotheses/round4_hypotheses.md`. As instructed, nothing was launched: no jobs, CSP, geometries or inputs. […] (The file holds the mechanism, numeric predictions and falsification criteria for meta-F, para-Cl and the para-Br failure control.)

*What it shows:* Hypotheses are written and recorded before any calculation.

## 4. Orchestrator → periodic-DFT specialist: submit meta-Br phonons
*2026-11-11T23:38:45 UTC · molecular_discovery → periodic_dft_expert · 3.97 min*

**Message sent:**

> [AUTOMODE_AUTHORIZED] EXECUTION REQUEST, ONE narrow detached stage. Upstream user/coordinator plan authoritative; no consultation/confirmation. R6_mBr passed authorized fold/gap gate per campaign_state facts.coordinator_R6_mBr_gate_pass; stage2 already converged/collected. Submit Protocol P phonons using run_periodic_dft_phonons from calculations/periodic_dft_R6_mBr/cand00_r2_uma0000_s000066/protocolP/final_structure.extxyz and its existing calculation provenance. Read only needed state. Load periodic-dft-numerics, but binding Protocol P overrides general defaults: PBE+DFTD3 zero damping,800/60Ry, no +U,VIV d1, inherited physical cell […]

**Reply:**

> [AUTOMODE_AUTHORIZED] The equilibrium job for the R6_mBr Protocol P phonons is submitted. As you expected, the displacement array was rejected; I did not split, repair or resubmit it, and I did not poll anything.
> - **Phonon folder:** `calculations/periodic_dft_R6_mBr/cand00_r2_uma0000_s000066/phonons_1x1x1`. It is new: I checked once and no phonon folder existed before.
> - **Equilibrium job: Slurm 544528.** It runs on 48 cores with 340G on `cpunodes`, capped at 192 core-h. I took the ID from the dependency (`afterok:544528`) in the rejected array command.
> - **Array status:** not submitted. `sbatch` replied `Invalid job array specification` to `--array=1-1296%40`, because 1296 is above MaxArraySize. The rejected command used `run_displacements.sbatch` with 48 tasks, 340G, 2 h walltime, `cpunodes`, and the afterok dependency on 544528.
> **Provenance**
> - **Source structure:** […]

*What it shows:* The specialist executes one bounded stage, reports exactly what it did and what it did not, and hands the 1,296-task array (above the scheduler limit) to the coordinator as planned.

## 5. Computational chemist → ORCA specialist: launch the two-job ORCA chain for a Γ_II reference
*2026-10-18T00:49:15 UTC · computational_chemist → quantum_chemistry_calculation_expert · 4.12 min*

**Message sent:**

> [AUTOMODE_AUTHORIZED] EXECUTION, confirmed by user and coordinator. No confirmation needed. NONBLOCKING: submit detached and return handles. Do not poll or wait; campaign_driver owns the waits.
> Session S=/project/igustin/QECT/t1loop_VOdmit2. Task: launch the 2-job ORCA chain for R1_C3S5 m2 Gamma_II (VIV d1, charge -2, mult 2).
> Use the generated inputs UNCHANGED. Source dir: calculations/orca_R1_C3S5_m2/gamma2/orca/. Files there:
> - start_orbitals.inp: ROHF, nprocs 8
> - reference.inp: SA-CASSCF(1,5)/SC-NEVPT2 AILFT + SOC + g; AVAS(Valence-D) tol 0.5; MORead "start_orbitals.gbw"; nprocs 16
> - […]

**Reply:**

> Both jobs are submitted and pending: A is 519529 and B is 519533, held by `afterok:519529`. Two things differ from what you asked for. A is not running with `--exclusive`, and B has no runner handle because it went in by raw sbatch.
> **Job A – start orbitals**
> - **Slurm ID / handle:** 519529, `slurm-1fba5af4cc2c`
> - **Directory:** `calculations/orca_R1_C3S5_m2/start_orbitals/`. `start_orbitals.inp` and `embedding.pc` were copied in byte-identical (sha256 checked).
> - **Script:** `calculations/orca_R1_C3S5_m2/start_orbitals/.workflow_evidence/job_script_519529.sh`, generated by the runner. Its only directive is `#SBATCH --signal=B:USR1@300`. The runner passed partition cpunodes, 8 cores, 5G/core and 1-00:00:00.
> - **Not applied:** `--exclusive` and the node-local scratch check. The runner tool […]

*What it shows:* Two-level delegation for the multireference stage; the reply flags every deviation from the request.

## 6. Orchestrator → computational chemist: collect the para-I excited-state sweep
*2026-11-12T00:12:56 UTC · molecular_discovery → computational_chemist · 0.85 min*

**Message sent:**

> [AUTOMODE_AUTHORIZED] Execution collection request, no consultation. User wake says jobs544571-544576 finished;544577 still running (R5_pI replacement sweep handle slurm-6ecefc8573fe). Call owning check_slurm_jobs ONCE for this handle, collect available terminal jobs; audit calculations/orca_R5_pI_cand02_gamma2/sweep/orca_sweep_manifest.json. Never poll loops; driver owns detached waiting. Current expected103members, prior96normal +7 replacements. Respect coordinator_pI_sweep_dedup: coordinator cancelled its duplicate544562-544568, widened our544571-544577 to cpunodes; do not create duplicate […]

**Reply:**

> Job 544577 is still running, so I collected what had finished and did not run the coupling collection. I made one `check_slurm_jobs` call on `slurm-6ecefc8573fe`. I created no new jobs and left 544577 alone.
> **Collected:** jobs 544571–544576 finished (`COMPLETED`), each taking 4.6–5.1 min on cpunodes, node `bosque5`. The manifest audit confirms these members finished validly:
> - dir011_x1_minus
> - dir014_x1_minus
> - dir018_x1_minus
> - dir020_x1_minus
> - dir023_x1_plus
> - dir026_x1_minus
> **Still running:** job 544577 (dir029_x1_plus, `bosque5`/cpunodes), 2 min 42 s elapsed at the check. Its progress file shows it has reached the NEVPT2 stage (MULT 2, ROOT 0) with no errors. It is the last member […]

*What it shows:* Collection is idempotent and non-blocking: finished members are audited, a running one is left for the driver to wait on.

## 7. Orchestrator → validator (`judge_t1_loop`): independent recomputation for para-I
*2026-11-12 02:39 UTC · molecular_discovery → judge_t1_loop (deterministic code)*

**Call (only raw file paths are passed; the validator recomputes T1 itself):**

```json
{
 "action": "variant",
 "candidate": "R5_pI",
 "couplings_json": "calculations/orca_R5_pI_cand02_gamma2/sweep/excited_state_couplings.json",
 "displacement_manifest": "calculations/orca_R5_pI_cand02_gamma2/excited_state_displacements_manifest.json",
 "phonon_dir": "calculations/periodic_dft_R5_pI/cand02_r0_uma0002_s000080/phonons_2x1x1_protocolP",
 "t1_json": "calculations/orca_R5_pI_cand02_gamma2/sweep/excited_state_relaxation_R5_pI_0.345T.json",
 "parent_snapshot": "snap-12ad61a2efeb473a",
 "designed_modes": "154 155 156 157"
}
```

**Response (excerpt; full record in example_validator_call_R5_pI.json):**

```json
{
 "ok": true,
 "path": "total_T1_only (family not conserved: unassigned crystal/phonon-spectrum effect)",
 "family": {
  "window_cm1": [
   361.4,
   392.2
  ],
  "kabsch_rmsd_angstrom": 0.0714,
  "principal_cosines": [
   0.9891,
   0.9791,
   0.6373
  ],
  "conserved": false,
  "delta_rate_300K_s-1": {
   "total": 5978.929058625014,
   "family": -38739.38594161045,
   "unmatched": 44718.31500023547
  }
 },
 "parent_family": {
  "modes": [
   154,
   155,
   156,
   157
  ],
  "frequencies_cm1": [
   371.35,
   371.49,
   381.07,
   382.25
  ],
  "rate_fraction": 0.274
 }
}
```

*What it shows:* the orchestrator cannot assert a result; the validator reads the couplings, manifest, phonons and T1 file, matches the parent's coupled mode family by Kabsch alignment, decomposes the rate change, and signs a receipt that the ledger records.
