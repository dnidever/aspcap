# HGE irregular synthetic grid: scripts used to build it

These are the scripts that made the HGE cool-giant irregular grid and the compressed RBF + element-response
model read by `aspcap.rbf.SpectralModel`. They are kept as a record: they were run on the MSU Tempest
cluster (Slurm, `unsafe` partition) with synspec54, the DR17 line lists and the APOGEE MARCS_v3_2016 grid,
and contain site-specific paths. They are not part of the `aspcap` package.

Environment: `slurm/hge-env.sh` (sets `HGE_ROOT`, synspec executable, template, python helpers).
Synthesis: `scripts/run_pilot.py <run dir> <workers> [<task> <ntasks>]`, driven by `slurm/array40.sbatch`
(`HGE_R=40000 HGE_DLOG=3e-6 HGE_VAC=1`: R = 40,000, vacuum log-lambda grid with every second pixel on
the DR17 pixels). Each spectrum is `float32 [normalized flux, continuum]`. `scripts/synth.py` sets up
and runs one synspec case.

## Order of the final (runs40) build

| Step | Scripts | Output |
|---|---|---|
| Node designs (Sobol, C/O <= 0.54 first) | `full_design.py`, `full_resp_design.py`, `design_pairs.py` | `full1`, `full2`, `fresp` |
| C/O > 0.54 and pairs | `big_design.py`, `big_resp_design.py` | `full3a`, `fresp3`, `fpair2`, `fresp4` |
| Atmospheres at the nodes (hole filling on each side of C/O = 1) | `full_atm.py` (`marcs_interp*.py` earlier), `cool_atm.py` (Teff < 3000 K) | `design/atm_nodes.npz` |
| Adaptive nodes where leave-out error is large | `big_adapt.py` | `full3b` |
| Cool extension (2800-3050 K) | `cool_design.py`, `cool_atm.py`, `cool_core.py` | `full4a` |
| Core RBF analysis (regions split at C/O = 1, Teff bins) | `big_lib.py`, `big_final2.py`, `big_resp_final.py` | error tables |
| Abundance-recovery weights and fits | `ab40_prep.py`, `ab40_fit.py`, `pca40.py` | `abund/`, `pca/` |
| Compressed model | `build_spectral_model.py` | `model_200` (about 1.1 GB) |
| +-0.5 dex response runs, cubic/quartic terms | `resp05_design.py`, `extend_model_hi.py` | `model_200h` |
| 2800-3000 K core bin | `add_cool_bins.py` | `model_200c`, `model_200hc` |
| Blind mock stars | `mock_synth2.py` (env `MOCK_*` ranges) | `mock*` sets |

Earlier scripts (8k pilot on Hulk/Thing, R = 22,500 air runs, tests) are kept for reference: `design*.py`,
`analyze_*.py`, `fill_check*.py`, `full_final.py`, `big_final.py`, `t_*.py`, `chk40.py`.
`slurm/` holds the batch files used for each step. `inputs/marcs_bad_models.csv` lists MARCS models flagged
as bad by the grid check and treated as holes.
