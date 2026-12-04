# MPIT Research

MPIT investigates how much useful information existing and affordable microscopy and imaging hardware can recover through better measurements, calibration and reconstruction. The first fixed-path optical question asks whether two bands earn their time compared with either band alone, once darks, references, switching, settling, handling and readout are accounted for.

| Research track | What it investigates |
| --- | --- |
| Software | Calibration, reconstruction, and acquisition choices that could improve existing instruments. |
| Lite | Whether an affordable fixed-path reader or readily available lab bench can make the required measurements. |
| Research | Longer-term instrument concepts, contingent on a demonstrated advantage and independent replication. |

## Evidence so far

- **Published measurements.** The 440 nm neutral-glass example checks an attenuation prediction using published values. The optical CT replay checks geometry and held-out projection predictions on one measured single-band scan. The electron backscatter work tests separate published measurements. See the [desktop guide](DESKTOP_GUIDE.md) and [sources](REFERENCES.md).
- **Simulations and negative results.** Some synthetic material-region outcomes change with calibration, references and the reconstruction method. The [B2 exercise](education/b2-session-exercise/README.md) shows how individual preparation errors and adverse session rates differ. The [decision study](OPTICAL_DECISION_STUDY.md) records model and failure cases.
- **External candidates.** [ISIS neutron tomography](https://doi.org/10.5281/zenodo.19387166) can help investigate angular sampling and dwell. The [walnut photon-counting CT archive](https://doi.org/10.1038/s41597-025-06246-4) can help investigate simultaneous spectral information. Reference validity, independent targets, and comparator isolation must be established for the questions they address.
- **Physical status.** The fixed-path equal-elapsed-time material advantage remains unverified. Installed band response, preparation transfer, actual timing and independent blank stability are open.

## Participate

| Start with | Typical effort |
| --- | --- |
| [Reproduce a synthetic result](docs/participate/synthetic.md) | 15–30 minutes after Python is available |
| [Contribute measurements you already have](docs/participate/existing-data.md) | 15–45 minutes for one export and settings |
| [Plan a reviewed blank-only session](docs/participate/blank-commissioning.md) | About 1–2 hours of bench time once the setup and procedure are agreed |
| [Plan an independent physical replication](docs/participate/physical-replication.md) | Multiple independent sessions, after engineering and calibration qualification |

For a software failure, open a [GitHub issue](https://github.com/khmccall04-dot/mpit-research/issues) with the commit, commands, versions, exit code and a shareable error excerpt. For a measurement contribution, use the existing-data route and agree on permissions before sending files. Cite the [software record](CITATION.cff), exact study revision and original data records.

Use the [desktop and developer guide](DESKTOP_GUIDE.md) for installation, CLI options, reconstruction and benchmark procedures. It retains the original versioned desktop documentation.

The project overview and participation guides were drafted with assistance from Codex.
