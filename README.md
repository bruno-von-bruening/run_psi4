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

Run the tests from the repository root.

```bash
pytest
```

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

In `STORAGE_<jobname>.yaml`, `about_the_run.exit_code` records the internal `run_psi4` job status.
The shell wrapper reports Psi4's process return code separately. The stored status starts at `-1` for generated input and changes to `-2`
when the job starts. A completed calculation awaiting Hessian validation writes `-5`. Success writes `0`,
including jobs without a Hessian check. Generic failures write `1`, and a nonpositive frequency writes `101`.
Regenerate older Psi4 inputs to use these codes.

# References
[^1]: Smith, D. G. A.; Burns, L. A.; Simmonett, A. C.; Parrish, R. M.; Schieber, M. C.; Galvelis, R.; Kraus, P.; Kruse, H.; Di Remigio, R.; Alenaizan, A.; James, A. M.; Lehtola, S.; Misiewicz, J. P.; Scheurer, M.; Shaw, R. A.; Schriber, J. B.; Xie, Y.; Glick, Z. L.; Sirianni, D. A.; O’Brien, J. S.; Waldrop, J. M.; Kumar, A.; Hohenstein, E. G.; Pritchard, B. P.; Brooks, B. R.; Schaefer, H. F.; Sokolov, A. Yu.; Patkowski, K.; DePrince, A. E.; Bozkaya, U.; King, R. A.; Evangelista, F. A.; Turney, J. M.; Crawford, T. D.; Sherrill, C. D. P SI4 1.4: Open-source software for high-throughput quantum chemistry. *The Journal of Chemical Physics* **2020**, 152 (18), 184108. https://doi.org/10.1063/5.0006002.
See github project: https://github.com/psi4/psi4/
[^2]: Pritchard, B. P.; Altarawy, D.; Didier, B.; Gibson, T. D.; Windus, T. L. New Basis Set Exchange: an open, Up-to-Date resource for the molecular sciences community. *Journal of Chemical Information and Modeling* **2019**, 59 (11), 4814–4820. https://doi.org/10.1021/acs.jcim.9b00725.
See github project: https://github.com/MolSSI-BSE/basis_set_exchange
