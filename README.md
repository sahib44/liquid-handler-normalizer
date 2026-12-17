# Liquid-Handler Plate Normalizer

A small automation project for the kind of work done in a sequencing or sample-prep core:
take a plate of nucleic-acid samples with different concentrations and prepare a second plate
where every sample sits at the same target concentration.

A Python **planner** reads a CSV sample sheet, does the dilution math, flags anything that
cannot be normalized safely, and writes an **Opentrons OT-2 protocol** with the plan embedded.
The protocol is verified in the Opentrons simulator. It has **not** been run on a physical robot.
The example data is synthetic.

## How it works

```
samples.csv --> planner.py --> worklist_<name>.csv   (every sample, including flagged ones, and why)
                          \--> protocol_<name>.py    (only the samples that passed all checks)
```

For each sample, `sample_uL = target x final_volume / concentration` and
`diluent_uL = final_volume - sample_uL`. The destination well matches the source well, so the
plate layout is preserved. Volumes up to 20 uL use the P20; larger volumes use the P300.

## Run it

```bash
python -m venv venv && source venv/bin/activate
pip install -r requirements.txt

python planner.py examples/samples.csv --target 10 --final 50 --name demo --out-dir examples
opentrons_simulate examples/protocol_demo.py
pytest
```

Note: `opentrons==8.8.2` is pinned because newer releases (10.x) refuse to simulate OT-2 protocols.

Sample sheet columns: `sample_id`, `source_well`, `concentration_ng_ul`, and optionally
`source_volume_ul`. Options: `--target` (ng/uL), `--final` (uL), `--strict` (non-zero exit if any
sample is flagged).

## Safeguards

| Check | What happens |
|---|---|
| Duplicate sample IDs or wells, invalid wells (not A1-H12), non-numeric values | Whole sheet rejected, with every problem listed at once |
| Concentration below target | Flagged `TOO_DILUTE`, never pipetted |
| Needs less than 1 uL of sample | Flagged `TOO_CONCENTRATED`, pre-dilution suggested |
| No concentration measured | Flagged `NO_CONCENTRATION` |
| Source well too low (includes 2 uL dead volume) | Flagged `LOW_SOURCE_VOLUME` |
| Less than 1 uL of diluent would be needed | Sample transferred undiluted, with a note |
| More diluent than the reservoir holds, or more than 94 samples | Run refused |
| Volume outside the chosen pipette's range | Protocol raises an error before any liquid moves |
| Traceability | New tip per sample, a comment logged for every transfer, and the sample sheet's SHA-256 recorded in the protocol |

## Demo results

`examples/samples.csv` has 16 samples, including four deliberate problems. At a 10 ng/uL
target in 50 uL, 12 samples are planned, 4 are flagged, and the simulator confirms 14 tips
(12 sample tips plus one diluent tip per pipette). The full simulated run is in
`examples/simulation_log.txt`.

## Limitations and next steps

- Not validated on hardware; real runs need liquid-class tuning, calibration, and QC.
- OT-2 only. Opentrons Flex would need a different API setup.
- Dispenses diluent into empty wells before sample; no liquid-height tracking.
- Ideas: runtime-parameter CSV upload in the Opentrons app, per-run report export for a LIMS,
  and a duplicate check against previously processed plates.
