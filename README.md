# Plate normalization for the Opentrons OT-2

[![Planner and OT-2 simulation](https://github.com/sahib44/liquid-handler-normalizer/actions/workflows/tests.yml/badge.svg)](https://github.com/sahib44/liquid-handler-normalizer/actions/workflows/tests.yml)

A Python tool for sequencing sample prep that turns a CSV of nucleic acid concentrations into a **reviewable worklist** and an **OT-2 protocol**. Every sample stays in the worklist, including the ones the planner excludes. A reviewer can trace each decision from the input sheet to the simulation log.

![Synthetic 96-well plate with 12 included samples and four exceptions in B2, G1, G2 and H1](docs/demo-plate.svg)

[Sample sheet](examples/samples.csv) · [Worklist](examples/worklist_demo.csv) · [Generated protocol](examples/protocol_demo.py) · [Simulator log](examples/simulation_log.txt)

## Three sample decisions

The synthetic run targets **10 ng/µL in 50 µL**. The planner includes 12 of 16 samples, estimates **369.32 µL** of diluent and predicts **14 tips**. The simulator records 14 pickups and 14 drops.

| Sample | What the planner found | What appears in the simulation |
| --- | --- | --- |
| DEMO-001 · A1 | The input concentration is 42.5 ng/µL. The worklist assigns 11.76 µL of sample and 38.24 µL of diluent. | [A1 maps to A1](examples/simulation_log.txt#L41-L45), preserving the plate layout. |
| DEMO-005 · E1 | At 10.1 ng/µL, the calculated diluent falls below the 1 µL minimum. The worklist records an exception note. | [Included undiluted](examples/simulation_log.txt#L93). The planned concentration remains 1% above target. |
| DEMO-010 · B2 | The measurement is blank. The worklist records `NO_CONCENTRATION`. | Excluded. The sample ID is absent from the protocol and log. |

The planner hashes the original CSV with SHA-256. Compare the digest in the [protocol](examples/protocol_demo.py#L32-L38) with the [first log entry](examples/simulation_log.txt#L1) to check which input produced the run.

## Software verification

**35 tests passed** with Python 3.11 and Opentrons 8.8.2. The [GitHub Actions workflow](.github/workflows/tests.yml) runs the [test suite](tests/test_planner.py) on pushes and pull requests, then compares a fresh simulation with the published log.

| Question | Evidence |
| --- | --- |
| Can a sample disappear during planning? | Tests reconcile all 16 IDs and well positions with the worklist, then compare the 12 included records with the embedded transfers. |
| What happens to invalid data? | Tests cover duplicate IDs and wells, missing columns, invalid positions and nonnumeric measurements. A rejected sheet produces no new files. |
| Can an excluded sample reach the simulator? | Tests check that all four flagged IDs are absent from the simulated run. |
| Will a mismatched pipette assignment be caught? | A test deliberately changes an assignment and verifies that the simulator raises a range error. |
| Can the example be reproduced? | Tests regenerate the worklist and protocol and compare both files byte for byte with the committed examples. |

## Reproduce the demo

From the repository root, use Python 3.11. The planner uses only the standard library.

```bash
python3.11 planner.py examples/samples.csv --target 10 --final 50 --name demo --out-dir build
```

The command writes `build/worklist_demo.csv` and `build/protocol_demo.py`. To run the tests and simulator on macOS or Linux, use an isolated environment.

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m pytest -q
opentrons_simulate build/protocol_demo.py > build/simulation_log.txt
diff -u examples/simulation_log.txt build/simulation_log.txt
```

With only pytest installed, 32 checks run and the three simulator tests skip.

## Design and limits

- [The planner](planner.py) reads `sample_id`, `source_well`, `concentration_ng_ul` and optional `source_volume_ul`. It collects sheet errors before planning. Accepted sheets can contain up to 94 samples on a 96-well plate.
- **Sample decisions** use the dilution equation `sample volume = target concentration × final volume / source concentration`. The planner rounds to two decimal places. It flags missing, below-target or overly concentrated inputs. It can check available volume only when the sheet supplies it.
- [The protocol template](normalize_protocol.py) checks the assigned transfer volumes against the pipette ranges before transfers begin. It logs each included sample and its source and destination wells.
- **Exit codes** allow batch processing. A completed export returns `0` by default. With `--strict`, a run with flags still writes both files and returns `1`. Sheet validation or planning errors return `2`.

### Validation limits

This project uses synthetic data and software simulation. It has not been tested on a physical robot. The tests do not establish transfer accuracy, achieved concentrations, carryover performance or suitability for regulated use.
