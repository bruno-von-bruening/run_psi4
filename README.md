# run_psi4

This package builds input files for <tt>psi4</tt>[^1].
Automatic basis set generation, for e.g. doubly-augmented functions not included in <tt>psi4</tt> are implemented
through the <tt>basis-set-exchange</tt> package[^2].

## Install
From the repository root, create the Conda environment. This also installs the local package and fetches its pinned dependencies using GitHub SSH access.

```bash
conda env create -f install/run_psi4_env.yml
conda activate run_psi4
```

For a custom environment name, add `-n YOUR_NAME` to the create command and activate that name.

## Tests

Run the full suite from the repository root. Add `--durations=5` to see the five slowest tests.

```bash
pytest
```

| Test | Molecule | Level of theory | Integrals | What it checks |
| --- | --- | --- | --- | --- |
| [Single-point energy and gradient](tests/run_each_job/single_point/test_single_point.py) | H₂ | PBE0/cc-pVDZ and MP2/cc-pVDZ | DF | Both methods produce a negative energy and save a gradient for each atom. |
| [Optimization and Hessian](tests/run_each_job/optimization/test_optimization.py) | H₂ | HF/STO-3G | PK | A stretched bond relaxes to the expected length and energy. The Hessian gives one stretch along the bond and preserves the optimized XYZ frame. |
| [Checkpoint after a Hessian](tests/run_each_job/optimization/test_optimization.py) | H₂ | PBE0/cc-pVTZ | PK | The stretch is near 4409 cm⁻¹ and the formatted checkpoint contains the Cartesian gradient. |
| [Water geometry](tests/run_each_job/optimization/test_optimization.py) | H₂O | PBE0/pcseg-1 | DF | Both optimized O–H lengths agree with the NIST geometry within 0.01 Å and the H–O–H angle within 1°. |
| [Saddle-point displacement](tests/run_each_job/optimization/test_optimization.py) | NH₃ | HF/STO-3G | DF | The saved modes satisfy the Cartesian Hessian eigenproblem. Displacing planar ammonia along its imaginary mode leads to a lower-energy pyramidal minimum with six positive frequencies. |
| [Automatic restart](tests/run_each_job/optimization/test_optimization.py) | NH₃ | HF/STO-3G | DF | The CLI finds a minimum in a restart directory and can reuse the saved saddle point on a later invocation. |
| [Linear-response polarizability](tests/run_each_job/polarizability_linear_response/test_polarizability_linear_response.py) | H₂ | HF/STO-3G | DF | The polarizability along the bond agrees with a standalone Psi4 response calculation. |
| [Finite-field polarizability](tests/run_each_job/polarizability_finite_field/test_polarizability_finite_field.py) | H₂ | MP2/STO-3G | DF | The field steps are applied, the moments are computed, and the polarizability along the bond agrees with the reference value. |

DF denotes density fitting. PK is Psi4’s conventional integral algorithm.

## Run Psi4

Pass the job type as the first argument. Use `--help` after the job type to see its shared and job-specific options.

```bash
run_psi4_exe.py --help
run_psi4_exe.py optimization --help
run_psi4_exe.py optimization config.yaml --geom-maxiter 100 --execute
run_psi4_exe.py polarizability_finite_field --geom dummy_h2 --method hf --basis sto-3g --delta-dip 0.001 --generate
```

Omit the config path to write `run_psi4_config.yaml`. Add `--generate` to also write the Psi4 input, or `--execute` to run it.

`method.freeze_core` defaults to `false` and only applies to correlated methods such as MP2 and CCSD.

Omitting `method.scf_type` or setting it to `default` selects density fitting for HF, DFT, MP2, and MP3.
MP4, CCSD, and CI default to conventional integrals. To request conventional HF or DFT explicitly,
set `scf_type: pk` under `method` in the input YAML. The results YAML records the applied SCF algorithm in
`settings.psi4_options.SCF_TYPE` when the job sets it. [Psi4 algorithm defaults](https://psicode.org/psi4manual/master/scf.html#convergence-and-algorithm-defaults)

Generated inputs define three stages. `setup_job()` applies the configuration and saves the input geometry and
explicit Psi4 options in the results YAML under `settings.input_geometry` and `settings.psi4_options`. Memory
and thread count are recorded under `about_the_run`. `run_job()` performs the calculation and collects its
results. Its elapsed time is `about_the_run.timings.total_run_time`. `validate_job()` checks any requested
constraints, such as positive vibrational frequencies for an optimized geometry.

## Optimization

The optimized XYZ uses the Cartesian coordinates returned by the optimization. The optional Hessian check runs
at that geometry, so the XYZ and the normal-mode displacements share a coordinate frame.

For an optimization with a Hessian check, `results.modes_below_100_cm1` in the YAML output lists all imaginary modes
and all other vibrational modes below 100 cm⁻¹. Each entry pairs the signed frequency with a normalized Cartesian mode
in bohr, represented by one displacement vector per atom. Entries follow the order of `results.vibrational_frequencies_cm1`.
Edit `soft_mode_cutoff_cm1` in the generated Psi4 input to change the cutoff and the corresponding YAML key.
In `STORAGE_<jobname>.yaml`, `about_the_run.exit_code` records the internal `run_psi4` job status.
The shell wrapper reports Psi4's process return code separately. The stored status starts at `-1` for generated input and changes to `-2`
when the job starts. A completed calculation awaiting Hessian validation writes `-5`. Success writes `0`,
including jobs without a Hessian check. Generic failures write `1`, and a nonpositive frequency writes `101`.
Regenerate older Psi4 inputs to use these codes.
The YAML entry `files.normal_modes` points to `<jobname>.normal_modes.tsv`, which contains every vibrational mode.
Each row gives the one-based mode index, signed frequency in cm⁻¹, one-based atom index, and Cartesian displacement
components `x`, `y`, and `z` in bohr. Rows follow `results.vibrational_frequencies_cm1`, then optimized-molecule atom order.
The file starts with `#` comments describing this layout.

To restart an optimization from a saddle point, take the saved `<jobname>.xyz` and select a normal mode with a negative
frequency from the matching TSV. Both files use the same Cartesian frame and atom order. For example, let `xyz` be the
optimized coordinates in angstroms and `mode` the selected mode’s three displacement columns. Use
`xyz + 0.10 * mode / np.linalg.norm(mode, axis=1).max()` to move the most displaced atom by 0.10 Å. Write the new
coordinates to an XYZ file and rerun the optimization with `--check-hessian`. Either sign of the displacement can be
used to explore the two directions. Check for a lower energy and positive vibrational frequencies at the new geometry.
If the input that produced an older XYZ used `Molecule.from_string` to reorient the optimized geometry, regenerate the
XYZ and modes together before applying this displacement.

### Automatic restart

Automatic restart is off by default. Enable it for an optimization with a Hessian check:

```bash
run_psi4_exe.py optimization config.yaml --execute --check-hessian --restart auto_restart --max-restarts 3
```

The equivalent job settings are

```yaml
job_settings:
  check_hessian: true
  restart: auto_restart
  max_restarts: 3
```

A retry requires exit code `101` and at least one strictly negative frequency. For each retry,
`perturb_imaginary_modes` takes every negative mode from the preceding Hessian, normalizes each Cartesian
displacement vector, and sums them with equal weight using their saved signs. It scales the combined step so
the furthest-moving atom moves **0.10 Å** from the preceding optimized geometry.

Each attempt gets a sibling directory in the original working directory, starting with `opt-restart-1/`.
Existing directories are skipped. Each contains the displaced XYZ, a replayable `restart.yaml`, the Psi4
input and output, and its own results YAML. The XYZ comment identifies the modes used. After a Hessian
calculation, `opt-restart-1/opt-restart-1.normal_modes.tsv`, for example, contains **both the signed frequencies
and the corresponding normal-mode vectors** for that attempt, including the positive modes.

A successful Hessian check ends the loop. If the Hessian still has imaginary modes, another retry requires
**at least one fewer imaginary mode** than in the immediately preceding calculation. An unchanged or increased
count, a zero frequency alone, or an unrelated job failure stops the run. `max_restarts` limits retries per
invocation and defaults to **3**, in addition to the original calculation.

You can also enable restart after a saddle-point run. Keep the original Psi4 input, optimized XYZ, modes TSV,
and results YAML together. The runner reuses them when the requested calculation matches the saved input.

# References
[^1]: Smith, D. G. A.; Burns, L. A.; Simmonett, A. C.; Parrish, R. M.; Schieber, M. C.; Galvelis, R.; Kraus, P.; Kruse, H.; Di Remigio, R.; Alenaizan, A.; James, A. M.; Lehtola, S.; Misiewicz, J. P.; Scheurer, M.; Shaw, R. A.; Schriber, J. B.; Xie, Y.; Glick, Z. L.; Sirianni, D. A.; O’Brien, J. S.; Waldrop, J. M.; Kumar, A.; Hohenstein, E. G.; Pritchard, B. P.; Brooks, B. R.; Schaefer, H. F.; Sokolov, A. Yu.; Patkowski, K.; DePrince, A. E.; Bozkaya, U.; King, R. A.; Evangelista, F. A.; Turney, J. M.; Crawford, T. D.; Sherrill, C. D. P SI4 1.4: Open-source software for high-throughput quantum chemistry. *The Journal of Chemical Physics* **2020**, 152 (18), 184108. https://doi.org/10.1063/5.0006002.
See github project: https://github.com/psi4/psi4/
[^2]: Pritchard, B. P.; Altarawy, D.; Didier, B.; Gibson, T. D.; Windus, T. L. New Basis Set Exchange: an open, Up-to-Date resource for the molecular sciences community. *Journal of Chemical Information and Modeling* **2019**, 59 (11), 4814–4820. https://doi.org/10.1021/acs.jcim.9b00725.
See github project: https://github.com/MolSSI-BSE/basis_set_exchange
