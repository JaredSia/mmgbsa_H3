# Fresh PABPC1 MD and MM/GBSA notebooks with progress

This set starts a separate modification run named `muller_progress_v6`. It uses the supplied five-parent workbook and PDB ZIP, and includes three MD and three matching MM/GBSA replica notebooks. Existing runs are not removed or changed. If a run with this name already exists, choose a different shared run name before starting; do not reuse a name with different inputs, settings or code.

Run each MD notebook on a GPU. The batch output identifies the replica, case number, gene, modification type, stage and periodic GROMACS step count. For MD stages the percentage is the current stage's step fraction, not the total progress of all cases or evidence of equilibration. Minimization displays steps without a percentage because convergence can stop it early. GROMACS must emit a step update before one can be displayed; the complete command output is also retained in each case directory. Repair, solvation, topology checks and trajectory QA may take time between updates.

The MD cell automatically repeats up to four batch calls after scheduled time-limit pauses. After a batch returns, it stops if any case failed; the underlying batch can continue to another case before it returns. Colab can interrupt or disconnect; restart the same notebook with exact same workbook, ZIP, replica, run name and settings to resume. Do not run a replica in two runtimes simultaneously. Do not bypass failed checks. Review `run_status.json` and case logs. Fresh uploads and fingerprints are still enforced.

Run the matching MM/GBSA notebook after the associated replica's MD and trajectory checks complete. The chemistry, force-field assets, repair, solvent, dynamics parameters and scientific limitations are unchanged by progress reporting. The progress display cannot guarantee a complete run, a correct pose, force-field accuracy, sufficient sampling or an experimental binding affinity.

Build with `python -m pabpc1_progress_notebooks.build_notebooks --revision <full-core-sha>`; `python -m unittest discover -s pabpc1_progress_notebooks/tests` tests generation and automatic checkpoint-pass logic.
