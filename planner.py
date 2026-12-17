"""Plan a plate normalization from a sample sheet and generate an Opentrons protocol.

Usage:
    python planner.py examples/samples.csv --target 10 --final 50 --name demo --out-dir examples

Reads a CSV with columns sample_id, source_well, concentration_ng_ul (and optionally
source_volume_ul), works out how much sample and diluent each well needs to reach the target
concentration, flags samples that cannot be normalized safely, and writes:

    worklist_<name>.csv   human-readable plan, including every flagged sample and why
    protocol_<name>.py    Opentrons protocol with the plan embedded (ready for the simulator)

Standard library only.
"""

from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import math
import pprint
import re
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

# ---- Hardware and workflow limits -------------------------------------------------------
P20_MIN_UL, P20_MAX_UL = 1.0, 20.0
P300_MIN_UL = 20.0
MAX_WELL_UL = 200.0  # nest_96_wellplate_200ul_flat
RESERVOIR_MAX_UL = 14_000.0  # nest_12_reservoir_15ml, with headroom
MAX_SAMPLES = 94  # 96 tips per rack minus one tip for each diluent pass
DEAD_VOLUME_UL = 2.0  # sample left behind in a source well

# ---- Sample statuses --------------------------------------------------------------------
OK = "OK"
NO_CONCENTRATION = "NO_CONCENTRATION"
TOO_DILUTE = "TOO_DILUTE"
TOO_CONCENTRATED = "TOO_CONCENTRATED"
LOW_SOURCE_VOLUME = "LOW_SOURCE_VOLUME"

WELL_RE = re.compile(r"^([A-H])(0?[1-9]|1[0-2])$")
REQUIRED_COLUMNS = ("sample_id", "source_well", "concentration_ng_ul")

RUN_BLOCK_RE = re.compile(
    r"(# >>> RUN DATA[^\n]*\n)(.*?)(# <<< RUN DATA)", re.DOTALL
)


class SampleSheetError(ValueError):
    """Raised when a sample sheet is malformed. Holds every problem found, not just the first."""

    def __init__(self, errors: list[str]):
        super().__init__("; ".join(errors))
        self.errors = errors


@dataclass
class Sample:
    sample_id: str
    source_well: str
    concentration_ng_ul: float | None
    source_volume_ul: float | None = None


@dataclass
class Transfer:
    sample_id: str
    source_well: str
    dest_well: str
    concentration_ng_ul: float | None
    sample_ul: float
    diluent_ul: float
    final_ul: float
    sample_pipette: str | None
    diluent_pipette: str | None
    status: str
    note: str


# ---- Sample sheet loading ---------------------------------------------------------------
def normalize_well(raw: str) -> str | None:
    """'a01' / 'A1' / ' a1 ' -> 'A1'. Returns None if it is not a 96-well position."""
    match = WELL_RE.match(raw.strip().upper())
    if not match:
        return None
    return f"{match.group(1)}{int(match.group(2))}"


def _parse_number(raw: str, label: str, line: int, errors: list[str]) -> float | None:
    raw = raw.strip()
    if not raw:
        return None
    try:
        value = float(raw)
    except ValueError:
        errors.append(f"line {line}: {label} '{raw}' is not a number")
        return None
    if not math.isfinite(value) or value < 0:
        errors.append(f"line {line}: {label} '{raw}' must be a non-negative number")
        return None
    return value


def load_samples(path: str | Path) -> list[Sample]:
    """Read and validate a sample sheet. Collects all problems before raising."""
    errors: list[str] = []
    samples: list[Sample] = []
    seen_ids: dict[str, int] = {}
    seen_wells: dict[str, int] = {}

    with open(path, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise SampleSheetError(["sample sheet is empty"])
        reader.fieldnames = [name.strip().lower() for name in reader.fieldnames]
        missing = [c for c in REQUIRED_COLUMNS if c not in reader.fieldnames]
        if missing:
            raise SampleSheetError([f"missing required column(s): {', '.join(missing)}"])

        for line, row in enumerate(reader, start=2):  # line 1 is the header
            if not any((value or "").strip() for value in row.values()):
                continue  # skip fully blank rows

            sample_id = (row["sample_id"] or "").strip()
            if not sample_id:
                errors.append(f"line {line}: sample_id is blank")
            elif sample_id.casefold() in seen_ids:
                errors.append(
                    f"line {line}: duplicate sample_id '{sample_id}' "
                    f"(first seen on line {seen_ids[sample_id.casefold()]})"
                )
            else:
                seen_ids[sample_id.casefold()] = line

            well = normalize_well(row["source_well"] or "")
            if well is None:
                errors.append(f"line {line}: '{row['source_well']}' is not a valid well (A1-H12)")
            elif well in seen_wells:
                errors.append(
                    f"line {line}: well {well} already used on line {seen_wells[well]}"
                )
            else:
                seen_wells[well] = line

            concentration = _parse_number(
                row["concentration_ng_ul"] or "", "concentration_ng_ul", line, errors
            )
            source_volume = _parse_number(
                row.get("source_volume_ul") or "", "source_volume_ul", line, errors
            )

            samples.append(Sample(sample_id, well or "", concentration, source_volume))

    if not samples and not errors:
        errors.append("sample sheet has no samples")
    if len(samples) > MAX_SAMPLES:
        errors.append(f"{len(samples)} samples exceeds the limit of {MAX_SAMPLES} per run")
    if errors:
        raise SampleSheetError(errors)
    return samples


# ---- Planning ---------------------------------------------------------------------------
def pipette_for(volume: float) -> str | None:
    """Pick the pipette that can dispense this volume accurately."""
    if volume <= 0:
        return None
    return "p20" if volume <= P20_MAX_UL else "p300"


def _flagged(sample: Sample, final_ul: float, status: str, note: str) -> Transfer:
    return Transfer(
        sample.sample_id, sample.source_well, sample.source_well,
        sample.concentration_ng_ul, 0.0, 0.0, final_ul, None, None, status, note,
    )


def plan_sample(sample: Sample, target_ng_ul: float, final_ul: float) -> Transfer:
    """Work out sample and diluent volumes for one well, or flag why it cannot be done."""
    conc = sample.concentration_ng_ul
    if conc is None:
        return _flagged(sample, final_ul, NO_CONCENTRATION, "No concentration measured; re-quantify")
    if conc < target_ng_ul:
        return _flagged(
            sample, final_ul, TOO_DILUTE,
            f"{conc} ng/uL is below the {target_ng_ul} ng/uL target; concentrate or lower the target",
        )

    sample_ul = round(target_ng_ul * final_ul / conc, 2)
    if sample_ul < P20_MIN_UL:
        return _flagged(
            sample, final_ul, TOO_CONCENTRATED,
            f"Needs {sample_ul} uL of sample, below the {P20_MIN_UL} uL pipetting minimum; "
            "pre-dilute and re-quantify",
        )

    diluent_ul = round(final_ul - sample_ul, 2)
    note = ""
    if 0 < diluent_ul < P20_MIN_UL:
        # Too little diluent to pipette accurately. Transfer sample undiluted instead.
        note = (
            f"Within {100 * (conc - target_ng_ul) / target_ng_ul:.1f}% of target; "
            f"transferred undiluted at {conc} ng/uL"
        )
        sample_ul, diluent_ul = final_ul, 0.0

    needed = sample_ul + DEAD_VOLUME_UL
    if sample.source_volume_ul is not None and sample.source_volume_ul < needed:
        return _flagged(
            sample, final_ul, LOW_SOURCE_VOLUME,
            f"Needs {sample_ul} uL + {DEAD_VOLUME_UL} uL dead volume but only "
            f"{sample.source_volume_ul} uL is available",
        )

    return Transfer(
        sample.sample_id, sample.source_well, sample.source_well, conc,
        sample_ul, diluent_ul, final_ul,
        pipette_for(sample_ul), pipette_for(diluent_ul), OK, note,
    )


def plan_normalization(
    samples: list[Sample], target_ng_ul: float, final_ul: float
) -> list[Transfer]:
    """Plan every sample. Destination well matches source well so plate layout is preserved."""
    if target_ng_ul <= 0:
        raise ValueError("target concentration must be greater than 0")
    if not P20_MIN_UL <= final_ul <= MAX_WELL_UL:
        raise ValueError(f"final volume must be between {P20_MIN_UL} and {MAX_WELL_UL} uL")

    transfers = [plan_sample(s, target_ng_ul, final_ul) for s in samples]

    total_diluent = sum(t.diluent_ul for t in transfers)
    if total_diluent > RESERVOIR_MAX_UL:
        raise ValueError(
            f"run needs {total_diluent:.0f} uL of diluent, more than the "
            f"{RESERVOIR_MAX_UL:.0f} uL reservoir limit; split the plate"
        )
    return transfers


def summarize(transfers: list[Transfer]) -> dict:
    ready = [t for t in transfers if t.status == OK]
    tips = len(ready) + len({t.diluent_pipette for t in ready if t.diluent_pipette})
    return {
        "samples": len(transfers),
        "ready": len(ready),
        "flagged": [t for t in transfers if t.status != OK],
        "total_diluent_ul": round(sum(t.diluent_ul for t in ready), 2),
        "tips_needed": tips,
    }


# ---- Output -----------------------------------------------------------------------------
def sha256_of(path: str | Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_worklist(transfers: list[Transfer], path: str | Path) -> None:
    fields = list(asdict(transfers[0]).keys())
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for t in transfers:
            writer.writerow(asdict(t))


def render_protocol(template: str, transfers: list[Transfer], meta: dict) -> str:
    """Embed the OK transfers into the protocol template's RUN block."""
    run = {
        "name": meta["name"],
        "sheet_sha256": meta["sheet_sha256"],
        "target_ng_ul": meta["target_ng_ul"],
        "final_ul": meta["final_ul"],
        "transfers": [asdict(t) for t in transfers if t.status == OK],
    }
    block = "RUN = " + pprint.pformat(run, sort_dicts=False, width=100) + "\n"
    if not RUN_BLOCK_RE.search(template):
        raise ValueError("protocol template is missing its RUN DATA markers")
    return RUN_BLOCK_RE.sub(lambda m: m.group(1) + block + m.group(3), template, count=1)


def extract_run(protocol_text: str) -> dict:
    """Read the RUN dict back out of a generated protocol (used by tests and audits)."""
    match = RUN_BLOCK_RE.search(protocol_text)
    if not match:
        raise ValueError("no RUN DATA block found")
    return ast.literal_eval(match.group(2).split("=", 1)[1].strip())


# ---- Command line -----------------------------------------------------------------------
def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("sample_sheet", help="CSV with sample_id, source_well, concentration_ng_ul")
    parser.add_argument("--target", type=float, default=10.0, help="target ng/uL (default 10)")
    parser.add_argument("--final", type=float, default=50.0, help="final volume in uL (default 50)")
    parser.add_argument("--name", default="run", help="run name used in output file names")
    parser.add_argument("--out-dir", default=".", help="where to write outputs")
    parser.add_argument("--strict", action="store_true", help="exit non-zero if any sample is flagged")
    args = parser.parse_args(argv)

    try:
        samples = load_samples(args.sample_sheet)
        transfers = plan_normalization(samples, args.target, args.final)
    except SampleSheetError as exc:
        print(f"Sample sheet has {len(exc.errors)} problem(s):", file=sys.stderr)
        for message in exc.errors:
            print(f"  - {message}", file=sys.stderr)
        return 2
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    worklist_path = out_dir / f"worklist_{args.name}.csv"
    protocol_path = out_dir / f"protocol_{args.name}.py"

    template = Path(__file__).with_name("normalize_protocol.py").read_text(encoding="utf-8")
    meta = {
        "name": args.name,
        "sheet_sha256": sha256_of(args.sample_sheet),
        "target_ng_ul": args.target,
        "final_ul": args.final,
    }
    write_worklist(transfers, worklist_path)
    protocol_path.write_text(render_protocol(template, transfers, meta), encoding="utf-8")

    summary = summarize(transfers)
    print(f"Target {args.target} ng/uL in {args.final} uL | sheet SHA-256 {meta['sheet_sha256'][:12]}...")
    print(f"{summary['ready']} of {summary['samples']} samples ready; "
          f"{summary['total_diluent_ul']} uL diluent and {summary['tips_needed']} tips needed")
    for t in summary["flagged"]:
        print(f"  FLAGGED {t.sample_id} ({t.source_well}): {t.status} - {t.note}")
    print(f"Wrote {worklist_path} and {protocol_path}")

    return 1 if args.strict and summary["flagged"] else 0


if __name__ == "__main__":
    sys.exit(main())
