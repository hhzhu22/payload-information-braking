# Payload information in sampled-data robot braking

Code and numerical records for *The value of payload information in sampled-data robot braking under actuation delay*.

A stopped arm can move again if its holding torque does not match the load. This study asks which loads must be distinguished, what a single report can guarantee, and how long a controller can wait for that report.

**[Download the complete reproducibility package](https://github.com/hhzhu22/payload-information-braking/releases/download/v1.0.0/Paper2_CNSNS_Reproduction25.zip)** · [Zenodo archive](https://doi.org/10.5281/zenodo.25521368) · [Evidence map](EVIDENCE.md) · [Release notes](https://github.com/hhzhu22/payload-information-braking/releases/tag/v1.0.0)

## Run the checks

Download `Paper2_CNSNS_Reproduction25.zip` from the release assets. The file contains the complete source tree, numerical inputs, reference histories and MATLAB plotting scripts. The automatic GitHub source archives contain the repository files only.

With 64-bit Python 3.12, install NumPy 2.3.5 in a virtual environment. Either unpack the asset and run `python -B verify25.py` in its root, or place the intact ZIP beside [check_release.py](check_release.py) and run the commands below.

```sh
python -m pip install numpy==2.3.5
python -B check_release.py --digest-only
python -B check_release.py --quick
python -B check_release.py
```

The launcher verifies the SHA-256 digest before extracting into a temporary directory. The quick check recomputes selected paired counts, percentiles and a certified gap. The full check also evaluates archived enclosures, sensitivity cases, recorded trajectories and grid inputs. The checks run offline once the dependencies and archive are in place.

## Read the results

| Experiment | Result to check | Scope |
| --- | --- | --- |
| Work measurements | The bounds on normalized worst-case loss at 309 ms differ by at least 0.052792. | One decision with common feedback, the specified local uncertainty set and a four-tick drive delay. |
| Reporting time | A first reading allows 21 ms when it suffices. Waiting for the second reading leaves 3 ms. | Only the two scheduled messages are available. |
| Mandatory updates | On 894 paired histories, 437 miss the deadline with either policy. Full-window failures rise from 443 to 884. | A separate velocity-report experiment with a finite horizon. |

These are model results. The gap is in normalized loss units. The time budgets depend on the reporting protocol. Sample frequencies do not estimate hardware failure probabilities.

## Regenerate the experiments

The release contains an offline guide in `README.md`. Start in `verification/auditbase` for fixed-delay propagation, `verification/simpackage` for the paired velocity tests, and `verification/gridaudit` for the dense grids. For the native C++ replay, follow the documented Windows x64, AVX2 and Visual Studio toolchain requirements. To regenerate the 21 numerical figures in MATLAB R2018b, run `run(fullfile(pwd,'MATLAB','render24.m'))` from the extracted package root.

The files in this repository include selected source files for inspection. Run them in the directory structure supplied in the release. Historical script names identify the corresponding numerical inputs.

## Archive integrity

```text
42f96028274cd7c22f696b34596e56852e046d9faf5ba70e75e65525f98b8ff6  Paper2_CNSNS_Reproduction25.zip
```

## Source files

| Repository file | Path in the complete archive |
| --- | --- |
| [verify25.py](verify25.py) | `verify25.py` |
| [audit_pairs.py](audit_pairs.py) | `verification/gridaudit/audit_pairs.py` |
| [audit.py](audit.py) | `verification/simpackage/audit.py` |
| [w3395.cpp](w3395.cpp) | `verification/simpackage/W359/w3395.cpp` |
| [draw24.m](draw24.m) | `MATLAB/draw24.m` |

## Citation and reuse

Junwei Zhu (2026). *The value of payload information in sampled-data robot braking under actuation delay*. Software and numerical records, version 1.0.0. [doi:10.5281/zenodo.25521368](https://doi.org/10.5281/zenodo.25521368)

The [MIT License](LICENSE) covers the code and its documentation. The [CC BY 4.0 license](DATA_LICENSE.txt) covers the numerical inputs and results. This division also applies to the files within the release asset and its nested archives.
