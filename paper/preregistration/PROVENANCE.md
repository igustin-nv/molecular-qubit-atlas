# Round 5 pre-registration: provenance and prediction vs result

## Files in this folder
| File | What |
|---|---|
| `round5_hypotheses_ORIGINAL.md` | The pre-registration exactly as the agent wrote it (unmodified copy of `hypotheses/round5_hypotheses.md` in the campaign session; 11,450 bytes; sha256 `7fd7f8a1cc1f1dd78466261db142f8833911a33a82741d6911370c9be5e0c353`; last modified 2026-11-06 22:40:55 UTC and never changed since) |
| `ledger_export_round5.json` | The same hypotheses as recorded in the campaign ledger (`H_R5_pCl2`, `H_R5_pCl4`, `H_R5_pI`), the PI decision that opened round 5, and the later coordinator records of the gates and of the para-I outcome; exported unmodified |
| `judge_receipt_R5_pI_rcpt-f0670a4fa30c.json` | The independent validator's signed receipt for para-I (2026-11-12 02:39:18 UTC) |
| `R5_pCl4_gate_result.json` | The pre-phonon gate result for para-Cl₄ (folds, NEVPT2 levels) |

## Timeline (UTC; Slurm times converted from the cluster's EST clock)
| Time | Event | Record |
|---|---|---|
| 2026-11-06 22:36:20 | PI decision to run round 5 relayed to the orchestrator | ledger `user_decision_round5`; driver relay text in the agent invocation log |
| 2026-11-06 22:36:26 – 22:42:11 | Orchestrator turn that wrote the pre-registration | agent invocation log (MongoDB `content_log`) |
| 2026-11-06 22:40:55 | `round5_hypotheses.md` written (file modification time; unchanged since) | filesystem |
| 2026-11-06 22:51:51 | First round-5 crystal-structure-prediction job starts (Slurm 543239) | Slurm accounting |
| 2026-11-07 03:21:13 | First para-I DFT job starts (Slurm 543274) | Slurm accounting |
| 2026-11-12 02:39:18 | para-I T1 recomputed and receipt signed by `judge_t1_loop` | `judge_receipt_R5_pI_rcpt-f0670a4fa30c.json` |

The forecasts were therefore written before any round-5 structure, DFT or T1 calculation existed, and 5.2 days before
the para-I result.

The authors attribute the proposal to test iodine after bromine to the discovery agent. The dated archive begins with the investigator’s instruction naming the exact salts to run. It documents the agent’s subsequent forecast and its timing. An earlier proposal identifying iodine is not included in this release.

## Prediction vs result
| Salt | Pre-registered prediction (2026-11-06) | Result | Outcome |
|---|---|---|---|
| para-I (designed failure control) | at least one ligand fold ≥ 25° or an iodine contact to a V-bound S; T1/seed < 1.0 at σ = 20 cm⁻¹ | DFT ligand folds 39.6° / 6.5°; upper dπ level 22,142 cm⁻¹; T1/seed at σ = 20: 0.81 (validator, Γ sampling) and 0.80 (dense sampling, `data/t1_vs_sigma.csv`) | prediction held |
| para-Cl₂ | both folds ≤ 20°, third d–d excitation ≥ 23,700 cm⁻¹, T1/seed ≥ 1.0 at σ = 10 and 20 | lowest packing folds 38.4° (alternative packing 38–41°) → stopped at the pre-phonon gate | structural prediction refuted |
| para-Cl₄ | same as para-Cl₂ | folds 29.9° / 13.5°; third d–d excitation 23,227 cm⁻¹ → stopped at the pre-phonon gate | structural and electronic predictions refuted |

The registered round-5 chlorine screen used the third d–d excitation in energy order, with an orbital-character check if the levels reordered. Round 6 used the upper dπ level as described in Supplementary Table S10 and the accompanying text.

The iodine receipt records two outcomes. Its zone-centre lifetime ratio of 0.81 at 20 cm⁻¹ confirmed the forecast loss. The validator recorded “rejected” under the campaign’s separate advancement rule. The same receipt gave an unexpected ratio of 1.46 at 5 cm⁻¹. The later matched-grid comparison in Fig. 5 and Supplementary Tables S3–S4 found longer calculated lifetimes for iodine and fluorine at each of the three sampled narrow broadenings (3, 5 and 7 cm⁻¹).
