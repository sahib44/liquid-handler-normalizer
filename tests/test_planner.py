import csv
from pathlib import Path

import pytest

import planner
from planner import (
    LOW_SOURCE_VOLUME, NO_CONCENTRATION, OK, TOO_CONCENTRATED, TOO_DILUTE,
    Sample, SampleSheetError,
)

ROOT = Path(__file__).resolve().parent.parent
DEMO_SHEET = ROOT / "examples" / "samples.csv"


def plan_one(conc, target=10.0, final=50.0, source_volume=None):
    return planner.plan_sample(Sample("S1", "A1", conc, source_volume), target, final)


# ---- volume math and flags --------------------------------------------------------------
def test_basic_dilution_math():
    t = plan_one(50.0)  # 10 ng/uL * 50 uL / 50 ng/uL = 10 uL sample
    assert (t.status, t.sample_ul, t.diluent_ul) == (OK, 10.0, 40.0)
    assert t.sample_ul + t.diluent_ul == t.final_ul


def test_sample_exactly_at_target_needs_no_diluent():
    t = plan_one(10.0)
    assert (t.status, t.sample_ul, t.diluent_ul, t.diluent_pipette) == (OK, 50.0, 0.0, None)


def test_too_dilute_is_flagged_and_gets_no_volumes():
    t = plan_one(6.2)
    assert t.status == TOO_DILUTE and t.sample_ul == 0 and t.sample_pipette is None


def test_too_concentrated_when_sample_volume_below_pipette_minimum():
    t = plan_one(640.0)  # needs 0.78 uL
    assert t.status == TOO_CONCENTRATED


def test_missing_concentration_is_flagged_not_fatal():
    assert plan_one(None).status == NO_CONCENTRATION


def test_near_target_sample_is_transferred_undiluted_with_a_note():
    t = plan_one(10.1)  # would need only 0.5 uL diluent
    assert (t.status, t.sample_ul, t.diluent_ul) == (OK, 50.0, 0.0)
    assert "undiluted" in t.note


def test_low_source_volume_accounts_for_dead_volume():
    assert plan_one(50.0, source_volume=11.0).status == LOW_SOURCE_VOLUME  # needs 10 + 2
    assert plan_one(50.0, source_volume=12.0).status == OK


@pytest.mark.parametrize(
    "volume, expected",
    [(0, None), (1.0, "p20"), (20.0, "p20"), (20.01, "p300"), (200.0, "p300")],
)
def test_pipette_selection_boundaries(volume, expected):
    assert planner.pipette_for(volume) == expected


def test_destination_well_matches_source_well():
    t = planner.plan_sample(Sample("S1", "C7", 50.0), 10.0, 50.0)
    assert t.dest_well == "C7"


def test_invalid_run_parameters_are_rejected():
    samples = [Sample("S1", "A1", 50.0)]
    with pytest.raises(ValueError):
        planner.plan_normalization(samples, 0, 50)
    with pytest.raises(ValueError):
        planner.plan_normalization(samples, 10, 250)  # more than a well holds


def test_reservoir_limit_is_enforced():
    samples = [
        Sample(f"S{i}", f"{'ABCDEFGH'[i % 8]}{i // 8 + 1}", 1000.0) for i in range(94)
    ]
    with pytest.raises(ValueError, match="reservoir"):
        planner.plan_normalization(samples, 10, 200)  # 94 x 198 uL > 14 mL


# ---- sample sheet validation ------------------------------------------------------------
def write_sheet(tmp_path, body):
    path = tmp_path / "sheet.csv"
    path.write_text(body, encoding="utf-8")
    return path


@pytest.mark.parametrize("raw, expected", [("a1", "A1"), ("A01", "A1"), (" h12 ", "H12"),
                                           ("I1", None), ("A13", None), ("", None)])
def test_normalize_well(raw, expected):
    assert planner.normalize_well(raw) == expected


def test_load_samples_reports_every_problem_at_once(tmp_path):
    path = write_sheet(
        tmp_path,
        "sample_id,source_well,concentration_ng_ul\n"
        "S1,A1,20\n"
        "s1,B1,20\n"       # duplicate ID (case-insensitive)
        "S3,Z9,20\n"       # bad well
        "S4,C1,abc\n"      # non-numeric
        "S5,A1,20\n",      # duplicate well
    )
    with pytest.raises(SampleSheetError) as exc:
        planner.load_samples(path)
    assert len(exc.value.errors) == 4


def test_missing_required_column(tmp_path):
    path = write_sheet(tmp_path, "sample_id,source_well\nS1,A1\n")
    with pytest.raises(SampleSheetError, match="concentration_ng_ul"):
        planner.load_samples(path)


def test_blank_rows_and_header_case_are_tolerated(tmp_path):
    path = write_sheet(
        tmp_path, "Sample_ID, Source_Well ,Concentration_ng_ul\nS1,a1,20\n,,\nS2,B1,\n"
    )
    samples = planner.load_samples(path)
    assert [(s.sample_id, s.source_well, s.concentration_ng_ul) for s in samples] == [
        ("S1", "A1", 20.0), ("S2", "B1", None)
    ]


def test_too_many_samples_rejected(tmp_path):
    rows = [f"S{i},{'ABCDEFGH'[i % 8]}{i // 8 + 1},20" for i in range(96)]
    path = write_sheet(tmp_path, "sample_id,source_well,concentration_ng_ul\n" + "\n".join(rows))
    with pytest.raises(SampleSheetError, match="exceeds"):
        planner.load_samples(path)


# ---- protocol generation ----------------------------------------------------------------
@pytest.fixture
def demo_outputs(tmp_path):
    code = planner.main(
        [str(DEMO_SHEET), "--target", "10", "--final", "50", "--name", "t", "--out-dir", str(tmp_path)]
    )
    assert code == 0
    return tmp_path / "worklist_t.csv", tmp_path / "protocol_t.py"


def test_generated_protocol_embeds_only_ok_samples(demo_outputs):
    _, protocol_path = demo_outputs
    text = protocol_path.read_text()
    compile(text, str(protocol_path), "exec")  # valid Python
    run = planner.extract_run(text)
    assert len(run["transfers"]) == 12
    assert all(t["status"] == OK for t in run["transfers"])
    assert run["sheet_sha256"] == planner.sha256_of(DEMO_SHEET)


def test_worklist_csv_lists_every_sample_including_flagged(demo_outputs):
    worklist_path, _ = demo_outputs
    lines = worklist_path.read_text().strip().splitlines()
    assert len(lines) == 1 + 16
    assert sum("TOO_DILUTE" in l for l in lines) == 1


def test_strict_mode_fails_when_samples_are_flagged(tmp_path):
    code = planner.main([str(DEMO_SHEET), "--out-dir", str(tmp_path), "--strict"])
    assert code == 1
    assert (tmp_path / "worklist_run.csv").exists()
    assert (tmp_path / "protocol_run.py").exists()


def test_bad_sheet_exits_with_code_2(tmp_path):
    path = write_sheet(tmp_path, "sample_id,source_well,concentration_ng_ul\nS1,Z9,20\n")
    assert planner.main([str(path), "--out-dir", str(tmp_path)]) == 2
    assert set(tmp_path.iterdir()) == {path}


def test_demo_artifacts_match_fresh_export(tmp_path):
    assert planner.main([str(DEMO_SHEET), "--name", "demo", "--out-dir", str(tmp_path)]) == 0
    for name in ("worklist_demo.csv", "protocol_demo.py"):
        assert (tmp_path / name).read_bytes() == (DEMO_SHEET.parent / name).read_bytes()


def test_demo_reconciles_every_input_with_worklist_and_protocol(demo_outputs):
    worklist, protocol = demo_outputs
    with DEMO_SHEET.open(newline="") as handle:
        inputs = list(csv.DictReader(handle))
    with worklist.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert [(r["sample_id"], r["source_well"]) for r in rows] == [
        (r["sample_id"], r["source_well"]) for r in inputs
    ]
    assert {r["sample_id"]: r["status"] for r in rows if r["status"] != OK} == {
        "DEMO-007": TOO_DILUTE,
        "DEMO-008": TOO_CONCENTRATED,
        "DEMO-010": NO_CONCENTRATION,
        "DEMO-015": LOW_SOURCE_VOLUME,
    }
    transfers = planner.extract_run(protocol.read_text())["transfers"]
    assert [(t["sample_id"], t["source_well"], t["dest_well"]) for t in transfers] == [
        (r["sample_id"], r["source_well"], r["source_well"]) for r in rows if r["status"] == OK
    ]


def test_demo_summary_matches_reported_totals():
    transfers = planner.plan_normalization(planner.load_samples(DEMO_SHEET), 10, 50)
    summary = planner.summarize(transfers)
    assert summary["samples"] == 16
    assert summary["ready"] == 12
    assert len(summary["flagged"]) == 4
    assert summary["total_diluent_ul"] == 369.32
    assert summary["tips_needed"] == 14


# ---- run it in the Opentrons simulator --------------------------------------------------
def run_in_simulator(protocol_path):
    pytest.importorskip("opentrons")
    from opentrons import simulate

    with open(protocol_path) as handle:
        runlog, _ = simulate.simulate(handle, file_name=str(protocol_path))
    return simulate.format_runlog(runlog)


def test_protocol_simulates_and_uses_expected_number_of_tips(demo_outputs):
    _, protocol_path = demo_outputs
    log = run_in_simulator(protocol_path)
    assert log.count("Picking up tip") == 14  # 12 samples + one diluent tip per pipette
    assert log.count("Dropping tip") == 14
    assert "DEMO-001: 11.76 uL from A1 -> A1" in log


def test_flagged_samples_never_touch_the_robot(demo_outputs):
    _, protocol_path = demo_outputs
    log = run_in_simulator(protocol_path)
    for flagged in ("DEMO-007", "DEMO-008", "DEMO-010", "DEMO-015"):
        assert flagged not in log


def test_protocol_refuses_out_of_range_volume(demo_outputs):
    _, protocol_path = demo_outputs
    bad = protocol_path.read_text().replace("'sample_pipette': 'p300'", "'sample_pipette': 'p20'", 1)
    protocol_path.write_text(bad)
    with pytest.raises(Exception, match="outside"):
        run_in_simulator(protocol_path)
