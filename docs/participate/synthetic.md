# Reproduce a synthetic result

**Effort and tools.** Allow 15–30 minutes with Git, Python 3 and a writable directory. Installing the requirements needs package access. No instrument, GPU or specimen is needed.

From a terminal with a fresh checkout, run the study from its published revision.

```sh
git clone https://github.com/khmccall04-dot/mpit-research.git
cd mpit-research
git checkout --detach 90639aa6be3f01027cf3f09d58fa6506fa2c3d35
python -m venv .venv
```

On Windows PowerShell, use `py -3` for environment creation if `python` is unavailable. Use these commands after creating it.

```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe mpit.py --validate
.\.venv\Scripts\python.exe mpit.py --demo --seed 42
```

On macOS or Linux, use `python3` for environment creation if needed.

```sh
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python mpit.py --validate
.venv/bin/python mpit.py --demo --seed 42
```

Validation should print `"passed": true` with eight passing checks. The seed-42 demo writes `runs/<run-id>/manifest.json` and `data.npz`. In the manifest, `results.one_band.rmse` should be about 0.14350 and `results.two_bands.rmse` about 0.04527. Record actual values and versions if they differ. Save console output and the manifest, and keep the NPZ available for diagnosis. If validation fails, preserve the output and stop the demo. If the demo fails, report that outcome at the same revision. Package installation and operation of the desktop GUI are separate checks.

**Submit and receive.** Start a [GitHub issue](https://github.com/khmccall04-dot/mpit-research/issues) for discovery or a failure. Include `git rev-parse HEAD`, OS, Python version, exact command, expected and observed outcome, and a shareable manifest or redacted error excerpt. Check logs for tokens, private paths and unrelated files. MPIT can compare the metrics with a pinned replay and identify reproducibility differences. Cite this study revision and the [MPIT citation record](../../CITATION.cff). Submit attachments only when you have rights to share them and specify attribution and any reuse limits.

This replay verifies a synthetic software path. Its sample truth, counting model and coefficients are generated and its results apply to those conditions.
