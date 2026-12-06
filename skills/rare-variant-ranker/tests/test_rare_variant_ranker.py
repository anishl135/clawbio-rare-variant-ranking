"""Tests for rare-variant-ranker (synthetic fixtures; see examples/)."""
from __future__ import annotations

import copy
import csv
import importlib.util
import json
import random
import sys
from pathlib import Path

import pytest
from hypothesis import given, settings, strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner

SKILL_DIR = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("rare_variant_ranker", SKILL_DIR / "rare_variant_ranker.py")
r = importlib.util.module_from_spec(spec)
sys.modules["rare_variant_ranker"] = r
spec.loader.exec_module(r)
EX = SKILL_DIR / "examples"


@pytest.fixture(scope="module")
def ctx():
    with (EX / "synthetic_candidates.csv").open() as fh:
        cands = [dict(x) for x in csv.DictReader(fh)]
    return cands, r.load_evidence(EX / "synthetic_celltype_evidence.csv", "T"), r.load_moi(EX / "synthetic_moi_consistency.csv")


def run(cands, t_rows, moi, enable_p=False, p_rows=None):
    return r.rank(cands, copy.deepcopy(r.WEIGHTS), t_rows, p_rows or {}, moi, enable_p, "T", "t")


def by_id(res):
    return {s["variant_id"]: s for s in res["ranked"]}


def test_expected_demo_ranking(ctx):
    """Hand-computed from the fixture with the documented rules (see SKILL.md Workflow)."""
    s = by_id(run(*ctx))
    assert s["SYN_V001"]["total_baseline"] == 8 and s["SYN_V001"]["baseline_rank"] == 1
    assert s["SYN_V003"]["total_celltype"] == 9 and s["SYN_V003"]["celltype_rank"] == 1
    assert s["SYN_V011"]["delta_rank"] == 4   # neuronal gene with missing AF moves 8 -> 4
    assert s["SYN_V002"]["points_I"] == 0 and s["SYN_V002"]["points_C"] == 2


def test_ledger_sums_equal_totals(ctx):
    """Property: every variant's total equals the sum of its ledger rows (score is rebuildable)."""
    res = run(*ctx)
    for s in res["ranked"]:
        rows = [x for x in res["ledger"] if x["variant_id"] == s["variant_id"]]
        assert sum(x["points"] for x in rows if x["block"] != "T") == pytest.approx(s["total_baseline"])
        assert sum(x["points"] for x in rows) == pytest.approx(s["total_celltype"])


def test_order_independent(ctx):
    """Property: shuffling input rows never changes ranks."""
    cands, t, moi = ctx
    base = {k: (v["baseline_rank"], v["celltype_rank"]) for k, v in by_id(run(cands, t, moi)).items()}
    rng = random.Random(11)
    for _ in range(20):
        sh = cands[:]
        rng.shuffle(sh)
        assert {k: (v["baseline_rank"], v["celltype_rank"]) for k, v in by_id(run(sh, t, moi)).items()} == base


def test_more_positive_evidence_never_lowers_rank(ctx):
    """Property (monotonicity): raising one variant's T points never worsens its cell-type rank."""
    cands, t, moi = ctx
    base = by_id(run(cands, t, moi))
    for vid in base:
        t2 = copy.deepcopy(t)
        t2[vid]["points"] = str(float(t2[vid]["points"]) + 1.0)
        assert by_id(run(cands, t2, moi))[vid]["celltype_rank"] <= base[vid]["celltype_rank"]


def test_missing_af_is_not_rare_and_absent_is(ctx):
    s = by_id(run(*ctx))
    assert s["SYN_V011"]["points_R"] == 0 and "R" in s["SYN_V011"]["missing_blocks"]
    assert s["SYN_V012"]["points_R"] == 2  # AC=0, AN>0 -> absent


def test_common_variant_penalised(ctx):
    assert by_id(run(*ctx))["SYN_V010"]["points_R"] == 0  # AF 1.3e-3 -> 0 (< 1e-2)
    c = dict(ctx[0][0], gnomad_ac="30000", gnomad_an="1614000", gnomad_af="0.0186")
    assert r.block_r(c, r.WEIGHTS)[0] == -3.0


def test_clinvar_never_scored(ctx):
    """Changing ClinVar labels never changes any score."""
    cands, t, moi = ctx
    flipped = [dict(c, clinvar="Pathogenic") for c in cands]
    a, b = by_id(run(cands, t, moi)), by_id(run(flipped, t, moi))
    assert all(a[k]["total_celltype"] == b[k]["total_celltype"] for k in a)


def test_multiallelic_rejected(ctx):
    bad = [dict(ctx[0][0], alt="T,G")]
    with pytest.raises(ValueError, match="multi-allelic"):
        run(bad, {}, {})


def test_alphamissense_thresholds_known_answer():
    """Source: Cheng et al. 2023 (Science): likely pathogenic > 0.564; ambiguous 0.34-0.564."""
    base = {"consequence": "missense_variant", "loftee": "", "spliceai_max": ""}
    assert r.block_c(dict(base, alphamissense="0.57"), r.WEIGHTS)[0] == 2.0
    assert r.block_c(dict(base, alphamissense="0.40"), r.WEIGHTS)[0] == 1.0
    assert r.block_c(dict(base, alphamissense="0.20"), r.WEIGHTS)[0] == 0.0


def test_insufficient_evidence_flag(ctx):
    assert by_id(run(*ctx))["SYN_V012"]["evidence"] == "INSUFFICIENT_EVIDENCE"


def test_demo_end_to_end(tmp_path):
    assert r.main(["--demo", "--output", str(tmp_path)]) == 0
    for f in ["report.md", "report.html", "result.json", "tables/ranked_variants.csv", "tables/evidence_ledger.csv",
              "figures/rank_shift.png", "reproducibility/checksums.sha256"]:
        assert (tmp_path / f).exists(), f
    res = json.loads((tmp_path / "result.json").read_text())
    assert res["n_rank_changes"] > 0
    assert res["reference_provenance"]["input"]["sha256"]
    assert "It is not a medical device" in (tmp_path / "report.md").read_text()
    cmds = (tmp_path / "reproducibility" / "commands.sh").read_text()
    assert "$OUTPUT_DIR" in cmds and "/home/" not in cmds


def test_custom_weights_recorded_in_result_and_ledger(tmp_path):
    """Regression: --weights overrides must appear in result.json['weights'] and match ledger points."""
    weights_yml = tmp_path / "custom_weights.yaml"
    weights_yml.write_text("R:\n  absent: 0.25\n", encoding="utf-8")
    out = tmp_path / "out"
    assert r.main([
        "--input", str(EX / "synthetic_candidates.csv"),
        "--celltype-evidence", str(EX / "synthetic_celltype_evidence.csv"),
        "--weights", str(weights_yml),
        "--output", str(out),
    ]) == 0
    res = json.loads((out / "result.json").read_text())
    assert res["weights"]["R"]["absent"] == pytest.approx(0.25)
    with (out / "tables" / "evidence_ledger.csv").open(encoding="utf-8") as fh:
        rows = [row for row in csv.DictReader(fh) if row["variant_id"] == "SYN_V001" and row["block"] == "R"]
    assert len(rows) == 1 and float(rows[0]["points"]) == pytest.approx(0.25)


@given(af=st.one_of(
    st.floats(0.0, 1.0, allow_nan=False, allow_infinity=False),
    st.just(float("nan")),
    st.just(float("inf")),
    st.just(float("-inf")),
))
@settings(deadline=None)
def test_nan_inf_af_never_scores_confident_hypothesis(af):
    """Property (Hypothesis): NaN/Inf/missing AF always returns 0.0 with MISSING status."""
    row = {"gnomad_ac": "", "gnomad_an": "", "gnomad_af": str(af)}
    pts, _rule, status, _raw = r.block_r(row, r.WEIGHTS)
    import math
    if math.isnan(af) or math.isinf(af):
        assert pts == 0.0 and status == "MISSING"
    else:
        assert -3.0 <= pts <= 2.0


# ── High/medium regressions: LOEUF version, P block, validation, audit ──


def test_loeuf_missing_gnomad_version_is_missing():
    c = {"consequence": "stop_gained", "loeuf": "0.4", "mis_z": "", "gnomad_version": ""}
    pts, _rule, status, _raw = r.block_g(c, r.WEIGHTS)
    assert pts == 0.0 and status == "MISSING"


def test_loeuf_v2_threshold():
    c = {"consequence": "stop_gained", "loeuf": "0.4", "mis_z": "", "gnomad_version": "v2.1.1"}
    assert r.block_g(c, r.WEIGHTS)[0] == 0.0
    c["loeuf"] = "0.3"
    assert r.block_g(c, r.WEIGHTS)[0] == 1.0


def test_block_c_extra_rules():
    lof = {"consequence": "frameshift_variant", "loftee": "LC", "spliceai_max": ""}
    assert r.block_c(lof, r.WEIGHTS)[0] == 1.0
    lof["loftee"] = ""
    assert r.block_c(lof, r.WEIGHTS)[0] == 2.0
    missense = {"consequence": "missense_variant", "loftee": "", "alphamissense": "", "spliceai_max": "0.3"}
    assert r.block_c(missense, r.WEIGHTS)[0] == 1.0


def test_p_block_adds_points_and_ledger_row(ctx):
    cands, t, moi = ctx
    vid = cands[0]["variant_id"]
    p_rows = {vid: {"variant_id": vid, "block": "P", "points": "1.0", "status": "OK", "source": "test"}}
    res = r.rank(cands, copy.deepcopy(r.WEIGHTS), {}, p_rows, {}, True, "T", "t")
    s = by_id(res)[vid]
    assert s["points_P"] == 1.0
    assert s["total_baseline"] == pytest.approx(
        s["points_R"] + s["points_C"] + s["points_G"] + s["points_I"] + 1.0
    )
    assert any(x["variant_id"] == vid and x["block"] == "P" for x in res["ledger"])


def test_empty_candidates_refused():
    with pytest.raises(ValueError, match="no candidates"):
        r.rank([], copy.deepcopy(r.WEIGHTS), {}, {}, {}, False, "T", "t")


def test_duplicate_variant_id_refused(ctx):
    cands, t, moi = ctx
    with pytest.raises(ValueError, match="duplicate"):
        run([cands[0], cands[0]], t, moi)


def test_checksums_cover_the_reproducibility_bundle(tmp_path):
    assert r.main(["--demo", "--output", str(tmp_path)]) == 0
    text = (tmp_path / "reproducibility" / "checksums.sha256").read_text()
    assert "reproducibility/commands.sh" in text
    assert "reproducibility/environment.yml" in text


def test_demo_repro_records_weights_and_p_block(tmp_path):
    p = tmp_path / "p.csv"
    p.write_text("variant_id,block,points,status,source\nSYN_V003,P,1.0,OK,test\n")
    w = tmp_path / "weights.yaml"
    w.write_text("R:\n  absent: 0.25\n")
    assert r.main(["--demo", "--enable-block", "P", "--phenotype-evidence", str(p),
                   "--weights", str(w), "--output", str(tmp_path)]) == 0
    cmds = (tmp_path / "reproducibility" / "commands.sh").read_text().replace("\\\n", " ")
    tokens = cmds.split()
    for flag, value in (("--weights", str(w)), ("--phenotype-evidence", str(p)), ("--enable-block", "P")):
        assert flag in tokens
        got = tokens[tokens.index(flag) + 1].strip("\"'")
        assert got == value or got.endswith(value)


def test_scalar_loeuf_threshold_is_refused(tmp_path, capsys):
    w = tmp_path / "weights.yaml"
    w.write_text("G:\n  loeuf_threshold: 0.35\n")
    rc = r.main(["--demo", "--weights", str(w), "--output", str(tmp_path / "out")])
    assert rc == 2
    assert "loeuf_threshold" in capsys.readouterr().err


def test_wrong_evidence_header_fails_cleanly(tmp_path):
    bad = tmp_path / "bad.csv"
    bad.write_text("wrong,other\n1,2\n")
    with pytest.raises(ValueError, match="variant_id"):
        r.load_evidence(bad, "T")


@given(seed=st.integers(0, 100))
@settings(deadline=None)
def test_order_independent_hypothesis(seed, ctx):
    cands, t, moi = ctx
    shuffled = cands[:]
    random.Random(seed).shuffle(shuffled)
    base = {k: (v["baseline_rank"], v["celltype_rank"]) for k, v in by_id(run(cands, t, moi)).items()}
    other = {k: (v["baseline_rank"], v["celltype_rank"]) for k, v in by_id(run(shuffled, t, moi)).items()}
    assert other == base


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("rare-variant-ranker", tmp_path, float_digits=6) == snapshot({'report.html': """\
<!DOCTYPE html><html><head><meta charset="utf-8"><title>Rare Variant Ranker: SYNTHETIC_CASE_01</title>
<style>body{font-family:system-ui,sans-serif;margin:24px}table{border-collapse:collapse;font-size:13px}
td,th{border:1px solid #ddd;padding:4px 8px;vertical-align:top}tr.up td:nth-child(3){color:#2e7d32;font-weight:bold}
tr.down td:nth-child(3){color:#c62828;font-weight:bold}table.ev{font-size:12px;margin-top:6px}</style></head><body>
<h1>Rare Variant Ranker: SYNTHETIC_CASE_01 (SYNTHETIC DEMO)</h1>
<p>baseline = R + C + G + I; cell-type = baseline + T. Click "evidence" to see every point and its source.</p>
<table><tr><th>cell-type rank</th><th>baseline rank</th><th>&Delta;</th><th>variant</th><th>gene</th><th>R</th><th>C</th><th>G</th><th>I</th><th>T</th><th>total</th><th>evidence</th><th></th></tr>
<tr class='up'><td>1</td><td>2</td><td>+1</td><td>SYN_V003</td><td>SYNGENE_A</td><td>2</td><td>2</td><td>1</td><td>2</td><td>2</td><td><b>9</b></td><td>SUFFICIENT</td><td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th><th>pts</th><th>status</th><th>source</th></tr><tr><td>R</td><td>AC=0, AN=1614000, AF=0.0</td><td>absent_in_gnomad (AC=0, AN&gt;0)</td><td>2</td><td>OK</td><td>gnomAD</td></tr><tr><td>C</td><td>csq=missense_variant, loftee=-, AM=0.72, SpliceAI=-</td><td>block max of [AlphaMissense 0.720 &gt; 0.564] -&gt; AlphaMissense 0.720 &gt; 0.564</td><td>2</td><td>OK</td><td>VEP/LOFTEE/AlphaMissense/SpliceAI</td></tr><tr><td>G</td><td>LOEUF=-, misZ=3.5, gnomAD v4.1</td><td>misZ&gt;3.09</td><td>1</td><td>OK</td><td>gnomAD constraint</td></tr><tr><td>I</td><td>inheritance=de_novo, MOI=CONSISTENT</td><td>de_novo</td><td>2</td><td>OK</td><td>trio genotype + HPO MOI</td></tr><tr><td>T</td><td>99.6</td><td>percentile&gt;=95:+2; &gt;=80:+1; unrelated&amp;share&gt;=0.5:-1; else 0</td><td>2</td><td>OK</td><td>synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)</td></tr></table><p>ClinVar (display only): Uncertain_significance</p></details></td></tr><tr class='down'><td>2</td><td>1</td><td>-1</td><td>SYN_V001</td><td>SYNGENE_E</td><td>2</td><td>3</td><td>1</td><td>2</td><td>0</td><td><b>8</b></td><td>SUFFICIENT</td><td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th><th>pts</th><th>status</th><th>source</th></tr><tr><td>R</td><td>AC=0, AN=1614000, AF=0.0</td><td>absent_in_gnomad (AC=0, AN&gt;0)</td><td>2</td><td>OK</td><td>gnomAD</td></tr><tr><td>C</td><td>csq=stop_gained, loftee=HC, AM=-, SpliceAI=-</td><td>block max of [LoF, LOFTEE HC] -&gt; LoF, LOFTEE HC</td><td>3</td><td>OK</td><td>VEP/LOFTEE/AlphaMissense/SpliceAI</td></tr><tr><td>G</td><td>LOEUF=0.2, misZ=-, gnomAD v4.1</td><td>LOEUF&lt;0.6</td><td>1</td><td>OK</td><td>gnomAD constraint</td></tr><tr><td>I</td><td>inheritance=de_novo, MOI=CONSISTENT</td><td>de_novo</td><td>2</td><td>OK</td><td>trio genotype + HPO MOI</td></tr><tr><td>T</td><td>68.8</td><td>percentile&gt;=95:+2; &gt;=80:+1; unrelated&amp;share&gt;=0.5:-1; else 0</td><td>0</td><td>OK</td><td>synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)</td></tr></table><p>ClinVar (display only): Pathogenic</p></details></td></tr><tr class='up'><td>3</td><td>5</td><td>+2</td><td>SYN_V007</td><td>SYNGENE_B</td><td>2</td><td>2</td><td>0</td><td>2</td><td>2</td><td><b>8</b></td><td>SUFFICIENT</td><td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th><th>pts</th><th>status</th><th>source</th></tr><tr><td>R</td><td>AC=0, AN=1614000, AF=0.0</td><td>absent_in_gnomad (AC=0, AN&gt;0)</td><td>2</td><td>OK</td><td>gnomAD</td></tr><tr><td>C</td><td>csq=intron_variant, loftee=-, AM=-, SpliceAI=0.62</td><td>block max of [SpliceAI 0.62 &gt;= 0.5] -&gt; SpliceAI 0.62 &gt;= 0.5</td><td>2</td><td>OK</td><td>VEP/LOFTEE/AlphaMissense/SpliceAI</td></tr><tr><td>G</td><td>LOEUF=-, misZ=-, gnomAD v4.1</td><td>not applicable to this consequence</td><td>0</td><td>NOT_APPLICABLE</td><td>gnomAD constraint</td></tr><tr><td>I</td><td>inheritance=de_novo, MOI=CONSISTENT</td><td>de_novo</td><td>2</td><td>OK</td><td>trio genotype + HPO MOI</td></tr><tr><td>T</td><td>98.1</td><td>percentile&gt;=95:+2; &gt;=80:+1; unrelated&amp;share&gt;=0.5:-1; else 0</td><td>2</td><td>OK</td><td>synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)</td></tr></table><p>ClinVar (display only): -</p></details></td></tr><tr class='up'><td>4</td><td>8</td><td>+4</td><td>SYN_V011</td><td>SYNGENE_D</td><td>0</td><td>2</td><td>0</td><td>2</td><td>2</td><td><b>6</b></td><td>SUFFICIENT</td><td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th><th>pts</th><th>status</th><th>source</th></tr><tr><td>R</td><td>AC=, AN=, AF=</td><td>AF missing (not treated as rare)</td><td>0</td><td>MISSING</td><td>gnomAD</td></tr><tr><td>C</td><td>csq=missense_variant, loftee=-, AM=0.7, SpliceAI=-</td><td>block max of [AlphaMissense 0.700 &gt; 0.564] -&gt; AlphaMissense 0.700 &gt; 0.564</td><td>2</td><td>OK</td><td>VEP/LOFTEE/AlphaMissense/SpliceAI</td></tr><tr><td>G</td><td>LOEUF=-, misZ=-, gnomAD v4.1</td><td>missense Z missing</td><td>0</td><td>MISSING</td><td>gnomAD constraint</td></tr><tr><td>I</td><td>inheritance=de_novo, MOI=UNKNOWN</td><td>de_novo</td><td>2</td><td>OK</td><td>trio genotype + HPO MOI</td></tr><tr><td>T</td><td>98.8</td><td>percentile&gt;=95:+2; &gt;=80:+1; unrelated&amp;share&gt;=0.5:-1; else 0</td><td>2</td><td>OK</td><td>synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)</td></tr></table><p>ClinVar (display only): -</p></details></td></tr><tr class='down'><td>5</td><td>3</td><td>-2</td><td>SYN_V008</td><td>SYNGENE_J</td><td>1.5</td><td>2</td><td>1</td><td>2</td><td>-1</td><td><b>5.5</b></td><td>SUFFICIENT</td><td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th><th>pts</th><th>status</th><th>source</th></tr><tr><td>R</td><td>AC=2, AN=1614000, AF=1.2e-06</td><td>AF&lt;1e-4</td><td>1.5</td><td>OK</td><td>gnomAD</td></tr><tr><td>C</td><td>csq=missense_variant, loftee=-, AM=0.58, SpliceAI=-</td><td>block max of [AlphaMissense 0.580 &gt; 0.564] -&gt; AlphaMissense 0.580 &gt; 0.564</td><td>2</td><td>OK</td><td>VEP/LOFTEE/AlphaMissense/SpliceAI</td></tr><tr><td>G</td><td>LOEUF=-, misZ=3.2, gnomAD v4.1</td><td>misZ&gt;3.09</td><td>1</td><td>OK</td><td>gnomAD constraint</td></tr><tr><td>I</td><td>inheritance=de_novo, MOI=CONSISTENT</td><td>de_novo</td><td>2</td><td>OK</td><td>trio genotype + HPO MOI</td></tr><tr><td>T</td><td>2.7</td><td>percentile&gt;=95:+2; &gt;=80:+1; unrelated&amp;share&gt;=0.5:-1; else 0</td><td>-1</td><td>CONCENTRATED_UNRELATED</td><td>synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)</td></tr></table><p>ClinVar (display only): -</p></details></td></tr><tr class='down'><td>6</td><td>4</td><td>-2</td><td>SYN_V006</td><td>SYNGENE_G</td><td>2</td><td>3</td><td>1</td><td>0</td><td>-1</td><td><b>5</b></td><td>SUFFICIENT</td><td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th><th>pts</th><th>status</th><th>source</th></tr><tr><td>R</td><td>AC=0, AN=1614000, AF=0.0</td><td>absent_in_gnomad (AC=0, AN&gt;0)</td><td>2</td><td>OK</td><td>gnomAD</td></tr><tr><td>C</td><td>csq=frameshift_variant, loftee=HC, AM=-, SpliceAI=-</td><td>block max of [LoF, LOFTEE HC] -&gt; LoF, LOFTEE HC</td><td>3</td><td>OK</td><td>VEP/LOFTEE/AlphaMissense/SpliceAI</td></tr><tr><td>G</td><td>LOEUF=0.3, misZ=-, gnomAD v4.1</td><td>LOEUF&lt;0.6</td><td>1</td><td>OK</td><td>gnomAD constraint</td></tr><tr><td>I</td><td>inheritance=inherited_het, MOI=CONSISTENT</td><td>inherited_het</td><td>0</td><td>OK</td><td>trio genotype + HPO MOI</td></tr><tr><td>T</td><td>1.1</td><td>percentile&gt;=95:+2; &gt;=80:+1; unrelated&amp;share&gt;=0.5:-1; else 0</td><td>-1</td><td>CONCENTRATED_UNRELATED</td><td>synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)</td></tr></table><p>ClinVar (display only): -</p></details></td></tr><tr class='down'><td>7</td><td>6</td><td>-1</td><td>SYN_V004</td><td>SYNGENE_H</td><td>1.5</td><td>2</td><td>0</td><td>2</td><td>-1</td><td><b>4.5</b></td><td>SUFFICIENT</td><td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th><th>pts</th><th>status</th><th>source</th></tr><tr><td>R</td><td>AC=1, AN=1614000, AF=6.2e-07</td><td>AF&lt;1e-4</td><td>1.5</td><td>OK</td><td>gnomAD</td></tr><tr><td>C</td><td>csq=missense_variant, loftee=-, AM=0.61, SpliceAI=-</td><td>block max of [AlphaMissense 0.610 &gt; 0.564] -&gt; AlphaMissense 0.610 &gt; 0.564</td><td>2</td><td>OK</td><td>VEP/LOFTEE/AlphaMissense/SpliceAI</td></tr><tr><td>G</td><td>LOEUF=-, misZ=1.0, gnomAD v4.1</td><td>misZ&lt;=3.09</td><td>0</td><td>OK</td><td>gnomAD constraint</td></tr><tr><td>I</td><td>inheritance=de_novo, MOI=CONSISTENT</td><td>de_novo</td><td>2</td><td>OK</td><td>trio genotype + HPO MOI</td></tr><tr><td>T</td><td>6.5</td><td>percentile&gt;=95:+2; &gt;=80:+1; unrelated&amp;share&gt;=0.5:-1; else 0</td><td>-1</td><td>CONCENTRATED_UNRELATED</td><td>synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)</td></tr></table><p>ClinVar (display only): -</p></details></td></tr><tr class='down'><td>8</td><td>7</td><td>-1</td><td>SYN_V009</td><td>SYNGENE_I</td><td>1.5</td><td>2</td><td>0</td><td>2</td><td>-1</td><td><b>4.5</b></td><td>SUFFICIENT</td><td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th><th>pts</th><th>status</th><th>source</th></tr><tr><td>R</td><td>AC=40, AN=1614000, AF=2.5e-05</td><td>AF&lt;1e-4</td><td>1.5</td><td>OK</td><td>gnomAD</td></tr><tr><td>C</td><td>csq=missense_variant, loftee=-, AM=0.66, SpliceAI=-</td><td>block max of [AlphaMissense 0.660 &gt; 0.564] -&gt; AlphaMissense 0.660 &gt; 0.564</td><td>2</td><td>OK</td><td>VEP/LOFTEE/AlphaMissense/SpliceAI</td></tr><tr><td>G</td><td>LOEUF=-, misZ=1.2, gnomAD v4.1</td><td>misZ&lt;=3.09</td><td>0</td><td>OK</td><td>gnomAD constraint</td></tr><tr><td>I</td><td>inheritance=compound_het, MOI=CONSISTENT</td><td>compound_het</td><td>2</td><td>OK</td><td>trio genotype + HPO MOI</td></tr><tr><td>T</td><td>2.7</td><td>percentile&gt;=95:+2; &gt;=80:+1; unrelated&amp;share&gt;=0.5:-1; else 0</td><td>-1</td><td>CONCENTRATED_UNRELATED</td><td>synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)</td></tr></table><p>ClinVar (display only): -</p></details></td></tr><tr class='same'><td>9</td><td>9</td><td>+0</td><td>SYN_V002</td><td>SYNGENE_C</td><td>1.5</td><td>2</td><td>0</td><td>0</td><td>-1</td><td><b>2.5</b></td><td>SUFFICIENT</td><td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th><th>pts</th><th>status</th><th>source</th></tr><tr><td>R</td><td>AC=3, AN=1614000, AF=1.9e-06</td><td>AF&lt;1e-4</td><td>1.5</td><td>OK</td><td>gnomAD</td></tr><tr><td>C</td><td>csq=missense_variant, loftee=-, AM=0.81, SpliceAI=-</td><td>block max of [AlphaMissense 0.810 &gt; 0.564] -&gt; AlphaMissense 0.810 &gt; 0.564</td><td>2</td><td>OK</td><td>VEP/LOFTEE/AlphaMissense/SpliceAI</td></tr><tr><td>G</td><td>LOEUF=-, misZ=2.1, gnomAD v4.1</td><td>misZ&lt;=3.09</td><td>0</td><td>OK</td><td>gnomAD constraint</td></tr><tr><td>I</td><td>inheritance=inherited_het, MOI=INCONSISTENT</td><td>inherited_het inconsistent with disease MOI (kept, flagged)</td><td>0</td><td>MOI_INCONSISTENT</td><td>trio genotype + HPO MOI</td></tr><tr><td>T</td><td>0.4</td><td>percentile&gt;=95:+2; &gt;=80:+1; unrelated&amp;share&gt;=0.5:-1; else 0</td><td>-1</td><td>CONCENTRATED_UNRELATED</td><td>synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)</td></tr></table><p>ClinVar (display only): -</p></details></td></tr><tr class='same'><td>10</td><td>10</td><td>+0</td><td>SYN_V005</td><td>SYNGENE_F</td><td>1.5</td><td>1</td><td>0</td><td>0</td><td>0</td><td><b>2.5</b></td><td>SUFFICIENT</td><td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th><th>pts</th><th>status</th><th>source</th></tr><tr><td>R</td><td>AC=12, AN=1614000, AF=7.4e-06</td><td>AF&lt;1e-4</td><td>1.5</td><td>OK</td><td>gnomAD</td></tr><tr><td>C</td><td>csq=missense_variant, loftee=-, AM=0.45, SpliceAI=-</td><td>block max of [AlphaMissense 0.450 ambiguous] -&gt; AlphaMissense 0.450 ambiguous</td><td>1</td><td>OK</td><td>VEP/LOFTEE/AlphaMissense/SpliceAI</td></tr><tr><td>G</td><td>LOEUF=-, misZ=0.5, gnomAD v4.1</td><td>misZ&lt;=3.09</td><td>0</td><td>OK</td><td>gnomAD constraint</td></tr><tr><td>I</td><td>inheritance=inherited_het, MOI=INCONSISTENT</td><td>inherited_het inconsistent with disease MOI (kept, flagged)</td><td>0</td><td>MOI_INCONSISTENT</td><td>trio genotype + HPO MOI</td></tr><tr><td>T</td><td>2.7</td><td>percentile&gt;=95:+2; &gt;=80:+1; unrelated&amp;share&gt;=0.5:-1; else 0</td><td>0</td><td>OK</td><td>synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)</td></tr></table><p>ClinVar (display only): -</p></details></td></tr><tr class='same'><td>11</td><td>11</td><td>+0</td><td>SYN_V012</td><td>SYNGENE_K</td><td>2</td><td>0</td><td>0</td><td>0</td><td>0</td><td><b>2</b></td><td>INSUFFICIENT_EVIDENCE</td><td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th><th>pts</th><th>status</th><th>source</th></tr><tr><td>R</td><td>AC=0, AN=1614000, AF=0.0</td><td>absent_in_gnomad (AC=0, AN&gt;0)</td><td>2</td><td>OK</td><td>gnomAD</td></tr><tr><td>C</td><td>csq=missense_variant, loftee=-, AM=-, SpliceAI=-</td><td>missense without AlphaMissense score</td><td>0</td><td>MISSING</td><td>VEP/LOFTEE/AlphaMissense/SpliceAI</td></tr><tr><td>G</td><td>LOEUF=-, misZ=-, gnomAD v4.1</td><td>missense Z missing</td><td>0</td><td>MISSING</td><td>gnomAD constraint</td></tr><tr><td>I</td><td>inheritance=unknown, MOI=UNKNOWN</td><td>inheritance unknown</td><td>0</td><td>MISSING</td><td>trio genotype + HPO MOI</td></tr><tr><td>T</td><td></td><td>percentile&gt;=95:+2; &gt;=80:+1; unrelated&amp;share&gt;=0.5:-1; else 0</td><td>0</td><td>GENE_NOT_IN_ATLAS</td><td>synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)</td></tr></table><p>ClinVar (display only): -</p></details></td></tr><tr class='same'><td>12</td><td>12</td><td>+0</td><td>SYN_V010</td><td>SYNGENE_C</td><td>0</td><td>0</td><td>0</td><td>0</td><td>-1</td><td><b>-1</b></td><td>SUFFICIENT</td><td><details><summary>evidence</summary><table class='ev'><tr><th>block</th><th>raw</th><th>rule</th><th>pts</th><th>status</th><th>source</th></tr><tr><td>R</td><td>AC=2100, AN=1614000, AF=0.0013</td><td>AF&lt;1e-2</td><td>0</td><td>OK</td><td>gnomAD</td></tr><tr><td>C</td><td>csq=synonymous_variant, loftee=-, AM=-, SpliceAI=0.01</td><td>block max of [SpliceAI 0.01 &lt; 0.2] -&gt; SpliceAI 0.01 &lt; 0.2</td><td>0</td><td>OK</td><td>VEP/LOFTEE/AlphaMissense/SpliceAI</td></tr><tr><td>G</td><td>LOEUF=-, misZ=-, gnomAD v4.1</td><td>not applicable to this consequence</td><td>0</td><td>NOT_APPLICABLE</td><td>gnomAD constraint</td></tr><tr><td>I</td><td>inheritance=unknown, MOI=UNKNOWN</td><td>inheritance unknown</td><td>0</td><td>MISSING</td><td>trio genotype + HPO MOI</td></tr><tr><td>T</td><td>0.4</td><td>percentile&gt;=95:+2; &gt;=80:+1; unrelated&amp;share&gt;=0.5:-1; else 0</td><td>-1</td><td>CONCENTRATED_UNRELATED</td><td>synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)</td></tr></table><p>ClinVar (display only): Benign</p></details></td></tr></table><p><i>ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.</i></p></body></html>\
""", 'report.md': """\
# Rare Variant Ranker Report

**Case**: SYNTHETIC_CASE_01 (SYNTHETIC DEMO) | **Candidates**: 12 | **Blocks**: baseline = R + C + G + I; cell-type = baseline + T  \n\
**Weights**: default WEIGHTS (no --weights file)  \n\

| cell-type rank | baseline rank | delta | variant | gene | R | C | G | I | T | total | evidence |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | 2 | up 1 | SYN_V003 | SYNGENE_A | 2 | 2 | 1 | 2 | 2 | 9 | SUFFICIENT |
| 2 | 1 | down 1 | SYN_V001 | SYNGENE_E | 2 | 3 | 1 | 2 | 0 | 8 | SUFFICIENT |
| 3 | 5 | up 2 | SYN_V007 | SYNGENE_B | 2 | 2 | 0 | 2 | 2 | 8 | SUFFICIENT |
| 4 | 8 | up 4 | SYN_V011 | SYNGENE_D | 0 | 2 | 0 | 2 | 2 | 6 | SUFFICIENT (missing: R;G) |
| 5 | 3 | down 2 | SYN_V008 | SYNGENE_J | 1.5 | 2 | 1 | 2 | -1 | 5.5 | SUFFICIENT |
| 6 | 4 | down 2 | SYN_V006 | SYNGENE_G | 2 | 3 | 1 | 0 | -1 | 5 | SUFFICIENT |
| 7 | 6 | down 1 | SYN_V004 | SYNGENE_H | 1.5 | 2 | 0 | 2 | -1 | 4.5 | SUFFICIENT |
| 8 | 7 | down 1 | SYN_V009 | SYNGENE_I | 1.5 | 2 | 0 | 2 | -1 | 4.5 | SUFFICIENT |
| 9 | 9 | = | SYN_V002 | SYNGENE_C | 1.5 | 2 | 0 | 0 | -1 | 2.5 | SUFFICIENT |
| 10 | 10 | = | SYN_V005 | SYNGENE_F | 1.5 | 1 | 0 | 0 | 0 | 2.5 | SUFFICIENT |
| 11 | 11 | = | SYN_V012 | SYNGENE_K | 2 | 0 | 0 | 0 | 0 | 2 | INSUFFICIENT_EVIDENCE (missing: C;G;I) |
| 12 | 12 | = | SYN_V010 | SYNGENE_C | 0 | 0 | 0 | 0 | -1 | -1 | SUFFICIENT (missing: I) |

## Why ranks changed

- **SYN_V011 (SYNGENE_D)** moved up 4: cell-type points +2 (OK; percentile 98.8; synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)).
- **SYN_V007 (SYNGENE_B)** moved up 2: cell-type points +2 (OK; percentile 98.1; synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)).
- **SYN_V008 (SYNGENE_J)** moved down 2: cell-type points -1 (CONCENTRATED_UNRELATED; percentile 2.7; synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)).
- **SYN_V006 (SYNGENE_G)** moved down 2: cell-type points -1 (CONCENTRATED_UNRELATED; percentile 1.1; synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)).
- **SYN_V003 (SYNGENE_A)** moved up 1: cell-type points +2 (OK; percentile 99.6; synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)).
- **SYN_V001 (SYNGENE_E)** moved down 1: cell-type points +0 (OK; percentile 68.8; synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)).
- **SYN_V004 (SYNGENE_H)** moved down 1: cell-type points -1 (CONCENTRATED_UNRELATED; percentile 6.5; synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)).
- **SYN_V009 (SYNGENE_I)** moved down 1: cell-type points -1 (CONCENTRATED_UNRELATED; percentile 2.7; synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)).

ClinVar labels are carried for display only and are not part of any score. Missing evidence scores 0 and is listed; it is never treated as evidence against a variant.
The total is an experimental prioritisation score, not a probability of causality.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "rare-variant-ranker",
  "version": "0.1.0",
  "generated_utc": "<TIMESTAMP>",
  "demo": true,
  "case_id": "SYNTHETIC_CASE_01",
  "input": "synthetic_candidates.csv",
  "blocks": [
    "R",
    "C",
    "G",
    "I",
    "T"
  ],
  "weights": {
    "R": {
      "absent": 2.0,
      "lt_1e-4": 1.5,
      "lt_1e-3": 1.0,
      "lt_1e-2": 0.0,
      "ge_1e-2": -3.0
    },
    "C": {
      "lof_hc": 3.0,
      "lof_lc": 1.0,
      "lof_no_loftee": 2.0,
      "am_likely_pathogenic": 0.564,
      "am_ambiguous": 0.34,
      "am_lp_points": 2.0,
      "am_amb_points": 1.0,
      "spliceai_high": 0.5,
      "spliceai_high_points": 2.0,
      "spliceai_low": 0.2,
      "spliceai_low_points": 1.0
    },
    "G": {
      "loeuf_threshold": {
        "v2": 0.35,
        "v4": 0.6
      },
      "mis_z": 3.09,
      "points": 1.0
    },
    "I": {
      "de_novo": 2.0,
      "biallelic_hom": 2.0,
      "compound_het": 2.0,
      "hemizygous": 2.0,
      "inherited_het": 0.0,
      "unknown": 0.0
    }
  },
  "reference_provenance": {
    "input": {
      "file": "synthetic_candidates.csv",
      "sha256": "4eb24a8658443aca5a2ca595723cc506f46f46532b98644cc60bd58df720fb16"
    },
    "celltype_evidence": {
      "file": "synthetic_celltype_evidence.csv",
      "sha256": "66f3f4b2ccac1c07c0dab16890e79b37e412b40649712e9e361648a6fcc9d619"
    },
    "phenotype_evidence": null,
    "moi_consistency": {
      "file": "synthetic_moi_consistency.csv",
      "sha256": "f47cde3ad54733c9174238c102c97abd9933b82bc9fb83bebcbf0a334065d4a2"
    },
    "weights_file": null
  },
  "n_candidates": 12,
  "n_rank_changes": 8,
  "ranked": [
    {
      "variant_id": "SYN_V003",
      "gene_symbol": "SYNGENE_A",
      "chrom": "chr3",
      "pos": "3000303",
      "ref": "A",
      "alt": "G",
      "consequence": "missense_variant",
      "inheritance": "de_novo",
      "clinvar_display_only": "Uncertain_significance",
      "points_R": 2.0,
      "points_C": 2.0,
      "points_G": 1.0,
      "points_I": 2.0,
      "points_T": 2.0,
      "status_T": "OK",
      "total_baseline": 7.0,
      "total_celltype": 9.0,
      "evidence": "SUFFICIENT",
      "missing_blocks": "",
      "baseline_rank": 2,
      "celltype_rank": 1,
      "delta_rank": 1
    },
    {
      "variant_id": "SYN_V001",
      "gene_symbol": "SYNGENE_E",
      "chrom": "chr1",
      "pos": "1000101",
      "ref": "C",
      "alt": "T",
      "consequence": "stop_gained",
      "inheritance": "de_novo",
      "clinvar_display_only": "Pathogenic",
      "points_R": 2.0,
      "points_C": 3.0,
      "points_G": 1.0,
      "points_I": 2.0,
      "points_T": 0.0,
      "status_T": "OK",
      "total_baseline": 8.0,
      "total_celltype": 8.0,
      "evidence": "SUFFICIENT",
      "missing_blocks": "",
      "baseline_rank": 1,
      "celltype_rank": 2,
      "delta_rank": -1
    },
    {
      "variant_id": "SYN_V007",
      "gene_symbol": "SYNGENE_B",
      "chrom": "chr7",
      "pos": "7000707",
      "ref": "A",
      "alt": "T",
      "consequence": "intron_variant",
      "inheritance": "de_novo",
      "clinvar_display_only": "",
      "points_R": 2.0,
      "points_C": 2.0,
      "points_G": 0.0,
      "points_I": 2.0,
      "points_T": 2.0,
      "status_T": "OK",
      "total_baseline": 6.0,
      "total_celltype": 8.0,
      "evidence": "SUFFICIENT",
      "missing_blocks": "",
      "baseline_rank": 5,
      "celltype_rank": 3,
      "delta_rank": 2
    },
    {
      "variant_id": "SYN_V011",
      "gene_symbol": "SYNGENE_D",
      "chrom": "chr11",
      "pos": "11001111",
      "ref": "A",
      "alt": "C",
      "consequence": "missense_variant",
      "inheritance": "de_novo",
      "clinvar_display_only": "",
      "points_R": 0.0,
      "points_C": 2.0,
      "points_G": 0.0,
      "points_I": 2.0,
      "points_T": 2.0,
      "status_T": "OK",
      "total_baseline": 4.0,
      "total_celltype": 6.0,
      "evidence": "SUFFICIENT",
      "missing_blocks": "R;G",
      "baseline_rank": 8,
      "celltype_rank": 4,
      "delta_rank": 4
    },
    {
      "variant_id": "SYN_V008",
      "gene_symbol": "SYNGENE_J",
      "chrom": "chr8",
      "pos": "8000808",
      "ref": "C",
      "alt": "A",
      "consequence": "missense_variant",
      "inheritance": "de_novo",
      "clinvar_display_only": "",
      "points_R": 1.5,
      "points_C": 2.0,
      "points_G": 1.0,
      "points_I": 2.0,
      "points_T": -1.0,
      "status_T": "CONCENTRATED_UNRELATED",
      "total_baseline": 6.5,
      "total_celltype": 5.5,
      "evidence": "SUFFICIENT",
      "missing_blocks": "",
      "baseline_rank": 3,
      "celltype_rank": 5,
      "delta_rank": -2
    },
    {
      "variant_id": "SYN_V006",
      "gene_symbol": "SYNGENE_G",
      "chrom": "chr6",
      "pos": "6000606",
      "ref": "G",
      "alt": "T",
      "consequence": "frameshift_variant",
      "inheritance": "inherited_het",
      "clinvar_display_only": "",
      "points_R": 2.0,
      "points_C": 3.0,
      "points_G": 1.0,
      "points_I": 0.0,
      "points_T": -1.0,
      "status_T": "CONCENTRATED_UNRELATED",
      "total_baseline": 6.0,
      "total_celltype": 5.0,
      "evidence": "SUFFICIENT",
      "missing_blocks": "",
      "baseline_rank": 4,
      "celltype_rank": 6,
      "delta_rank": -2
    },
    {
      "variant_id": "SYN_V004",
      "gene_symbol": "SYNGENE_H",
      "chrom": "chr4",
      "pos": "4000404",
      "ref": "T",
      "alt": "C",
      "consequence": "missense_variant",
      "inheritance": "de_novo",
      "clinvar_display_only": "",
      "points_R": 1.5,
      "points_C": 2.0,
      "points_G": 0.0,
      "points_I": 2.0,
      "points_T": -1.0,
      "status_T": "CONCENTRATED_UNRELATED",
      "total_baseline": 5.5,
      "total_celltype": 4.5,
      "evidence": "SUFFICIENT",
      "missing_blocks": "",
      "baseline_rank": 6,
      "celltype_rank": 7,
      "delta_rank": -1
    },
    {
      "variant_id": "SYN_V009",
      "gene_symbol": "SYNGENE_I",
      "chrom": "chr9",
      "pos": "9000909",
      "ref": "G",
      "alt": "C",
      "consequence": "missense_variant",
      "inheritance": "compound_het",
      "clinvar_display_only": "",
      "points_R": 1.5,
      "points_C": 2.0,
      "points_G": 0.0,
      "points_I": 2.0,
      "points_T": -1.0,
      "status_T": "CONCENTRATED_UNRELATED",
      "total_baseline": 5.5,
      "total_celltype": 4.5,
      "evidence": "SUFFICIENT",
      "missing_blocks": "",
      "baseline_rank": 7,
      "celltype_rank": 8,
      "delta_rank": -1
    },
    {
      "variant_id": "SYN_V002",
      "gene_symbol": "SYNGENE_C",
      "chrom": "chr2",
      "pos": "2000202",
      "ref": "G",
      "alt": "A",
      "consequence": "missense_variant",
      "inheritance": "inherited_het",
      "clinvar_display_only": "",
      "points_R": 1.5,
      "points_C": 2.0,
      "points_G": 0.0,
      "points_I": 0.0,
      "points_T": -1.0,
      "status_T": "CONCENTRATED_UNRELATED",
      "total_baseline": 3.5,
      "total_celltype": 2.5,
      "evidence": "SUFFICIENT",
      "missing_blocks": "",
      "baseline_rank": 9,
      "celltype_rank": 9,
      "delta_rank": 0
    },
    {
      "variant_id": "SYN_V005",
      "gene_symbol": "SYNGENE_F",
      "chrom": "chr5",
      "pos": "5000505",
      "ref": "C",
      "alt": "G",
      "consequence": "missense_variant",
      "inheritance": "inherited_het",
      "clinvar_display_only": "",
      "points_R": 1.5,
      "points_C": 1.0,
      "points_G": 0.0,
      "points_I": 0.0,
      "points_T": 0.0,
      "status_T": "OK",
      "total_baseline": 2.5,
      "total_celltype": 2.5,
      "evidence": "SUFFICIENT",
      "missing_blocks": "",
      "baseline_rank": 10,
      "celltype_rank": 10,
      "delta_rank": 0
    },
    {
      "variant_id": "SYN_V012",
      "gene_symbol": "SYNGENE_K",
      "chrom": "chr12",
      "pos": "12001212",
      "ref": "C",
      "alt": "T",
      "consequence": "missense_variant",
      "inheritance": "unknown",
      "clinvar_display_only": "",
      "points_R": 2.0,
      "points_C": 0.0,
      "points_G": 0.0,
      "points_I": 0.0,
      "points_T": 0.0,
      "status_T": "GENE_NOT_IN_ATLAS",
      "total_baseline": 2.0,
      "total_celltype": 2.0,
      "evidence": "INSUFFICIENT_EVIDENCE",
      "missing_blocks": "C;G;I",
      "baseline_rank": 11,
      "celltype_rank": 11,
      "delta_rank": 0
    },
    {
      "variant_id": "SYN_V010",
      "gene_symbol": "SYNGENE_C",
      "chrom": "chr10",
      "pos": "10001010",
      "ref": "T",
      "alt": "G",
      "consequence": "synonymous_variant",
      "inheritance": "unknown",
      "clinvar_display_only": "Benign",
      "points_R": 0.0,
      "points_C": 0.0,
      "points_G": 0.0,
      "points_I": 0.0,
      "points_T": -1.0,
      "status_T": "CONCENTRATED_UNRELATED",
      "total_baseline": 0.0,
      "total_celltype": -1.0,
      "evidence": "SUFFICIENT",
      "missing_blocks": "I",
      "baseline_rank": 12,
      "celltype_rank": 12,
      "delta_rank": 0
    }
  ],
  "score_semantics": "experimental additive prioritisation score; not a probability of causality",
  "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
}\
""", 'tables/evidence_ledger.csv': """\
case_id,variant_id,block,field,raw_value,rule,points,status,source,source_version,query_or_file,retrieved_at
SYNTHETIC_CASE_01,SYN_V001,R,R,"AC=0, AN=1614000, AF=0.0","absent_in_gnomad (AC=0, AN>0)",2.0,OK,gnomAD,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V001,C,C,"csq=stop_gained, loftee=HC, AM=-, SpliceAI=-","block max of [LoF, LOFTEE HC] -> LoF, LOFTEE HC",3.0,OK,VEP/LOFTEE/AlphaMissense/SpliceAI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V001,G,G,"LOEUF=0.2, misZ=-, gnomAD v4.1",LOEUF<0.6,1.0,OK,gnomAD constraint,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V001,I,I,"inheritance=de_novo, MOI=CONSISTENT",de_novo,2.0,OK,trio genotype + HPO MOI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V001,T,celltype_specificity_percentile,68.8,percentile>=95:+2; >=80:+1; unrelated&share>=0.5:-1; else 0,0.0,OK,"synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)",synthetic,celltypes_per_phenotype.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V002,R,R,"AC=3, AN=1614000, AF=1.9e-06",AF<1e-4,1.5,OK,gnomAD,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V002,C,C,"csq=missense_variant, loftee=-, AM=0.81, SpliceAI=-",block max of [AlphaMissense 0.810 > 0.564] -> AlphaMissense 0.810 > 0.564,2.0,OK,VEP/LOFTEE/AlphaMissense/SpliceAI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V002,G,G,"LOEUF=-, misZ=2.1, gnomAD v4.1",misZ<=3.09,0.0,OK,gnomAD constraint,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V002,I,I,"inheritance=inherited_het, MOI=INCONSISTENT","inherited_het inconsistent with disease MOI (kept, flagged)",0.0,MOI_INCONSISTENT,trio genotype + HPO MOI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V002,T,celltype_specificity_percentile,0.4,percentile>=95:+2; >=80:+1; unrelated&share>=0.5:-1; else 0,-1.0,CONCENTRATED_UNRELATED,"synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)",synthetic,celltypes_per_phenotype.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V003,R,R,"AC=0, AN=1614000, AF=0.0","absent_in_gnomad (AC=0, AN>0)",2.0,OK,gnomAD,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V003,C,C,"csq=missense_variant, loftee=-, AM=0.72, SpliceAI=-",block max of [AlphaMissense 0.720 > 0.564] -> AlphaMissense 0.720 > 0.564,2.0,OK,VEP/LOFTEE/AlphaMissense/SpliceAI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V003,G,G,"LOEUF=-, misZ=3.5, gnomAD v4.1",misZ>3.09,1.0,OK,gnomAD constraint,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V003,I,I,"inheritance=de_novo, MOI=CONSISTENT",de_novo,2.0,OK,trio genotype + HPO MOI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V003,T,celltype_specificity_percentile,99.6,percentile>=95:+2; >=80:+1; unrelated&share>=0.5:-1; else 0,2.0,OK,"synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)",synthetic,celltypes_per_phenotype.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V004,R,R,"AC=1, AN=1614000, AF=6.2e-07",AF<1e-4,1.5,OK,gnomAD,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V004,C,C,"csq=missense_variant, loftee=-, AM=0.61, SpliceAI=-",block max of [AlphaMissense 0.610 > 0.564] -> AlphaMissense 0.610 > 0.564,2.0,OK,VEP/LOFTEE/AlphaMissense/SpliceAI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V004,G,G,"LOEUF=-, misZ=1.0, gnomAD v4.1",misZ<=3.09,0.0,OK,gnomAD constraint,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V004,I,I,"inheritance=de_novo, MOI=CONSISTENT",de_novo,2.0,OK,trio genotype + HPO MOI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V004,T,celltype_specificity_percentile,6.5,percentile>=95:+2; >=80:+1; unrelated&share>=0.5:-1; else 0,-1.0,CONCENTRATED_UNRELATED,"synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)",synthetic,celltypes_per_phenotype.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V005,R,R,"AC=12, AN=1614000, AF=7.4e-06",AF<1e-4,1.5,OK,gnomAD,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V005,C,C,"csq=missense_variant, loftee=-, AM=0.45, SpliceAI=-",block max of [AlphaMissense 0.450 ambiguous] -> AlphaMissense 0.450 ambiguous,1.0,OK,VEP/LOFTEE/AlphaMissense/SpliceAI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V005,G,G,"LOEUF=-, misZ=0.5, gnomAD v4.1",misZ<=3.09,0.0,OK,gnomAD constraint,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V005,I,I,"inheritance=inherited_het, MOI=INCONSISTENT","inherited_het inconsistent with disease MOI (kept, flagged)",0.0,MOI_INCONSISTENT,trio genotype + HPO MOI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V005,T,celltype_specificity_percentile,2.7,percentile>=95:+2; >=80:+1; unrelated&share>=0.5:-1; else 0,0.0,OK,"synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)",synthetic,celltypes_per_phenotype.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V006,R,R,"AC=0, AN=1614000, AF=0.0","absent_in_gnomad (AC=0, AN>0)",2.0,OK,gnomAD,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V006,C,C,"csq=frameshift_variant, loftee=HC, AM=-, SpliceAI=-","block max of [LoF, LOFTEE HC] -> LoF, LOFTEE HC",3.0,OK,VEP/LOFTEE/AlphaMissense/SpliceAI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V006,G,G,"LOEUF=0.3, misZ=-, gnomAD v4.1",LOEUF<0.6,1.0,OK,gnomAD constraint,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V006,I,I,"inheritance=inherited_het, MOI=CONSISTENT",inherited_het,0.0,OK,trio genotype + HPO MOI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V006,T,celltype_specificity_percentile,1.1,percentile>=95:+2; >=80:+1; unrelated&share>=0.5:-1; else 0,-1.0,CONCENTRATED_UNRELATED,"synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)",synthetic,celltypes_per_phenotype.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V007,R,R,"AC=0, AN=1614000, AF=0.0","absent_in_gnomad (AC=0, AN>0)",2.0,OK,gnomAD,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V007,C,C,"csq=intron_variant, loftee=-, AM=-, SpliceAI=0.62",block max of [SpliceAI 0.62 >= 0.5] -> SpliceAI 0.62 >= 0.5,2.0,OK,VEP/LOFTEE/AlphaMissense/SpliceAI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V007,G,G,"LOEUF=-, misZ=-, gnomAD v4.1",not applicable to this consequence,0.0,NOT_APPLICABLE,gnomAD constraint,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V007,I,I,"inheritance=de_novo, MOI=CONSISTENT",de_novo,2.0,OK,trio genotype + HPO MOI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V007,T,celltype_specificity_percentile,98.1,percentile>=95:+2; >=80:+1; unrelated&share>=0.5:-1; else 0,2.0,OK,"synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)",synthetic,celltypes_per_phenotype.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V008,R,R,"AC=2, AN=1614000, AF=1.2e-06",AF<1e-4,1.5,OK,gnomAD,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V008,C,C,"csq=missense_variant, loftee=-, AM=0.58, SpliceAI=-",block max of [AlphaMissense 0.580 > 0.564] -> AlphaMissense 0.580 > 0.564,2.0,OK,VEP/LOFTEE/AlphaMissense/SpliceAI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V008,G,G,"LOEUF=-, misZ=3.2, gnomAD v4.1",misZ>3.09,1.0,OK,gnomAD constraint,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V008,I,I,"inheritance=de_novo, MOI=CONSISTENT",de_novo,2.0,OK,trio genotype + HPO MOI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V008,T,celltype_specificity_percentile,2.7,percentile>=95:+2; >=80:+1; unrelated&share>=0.5:-1; else 0,-1.0,CONCENTRATED_UNRELATED,"synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)",synthetic,celltypes_per_phenotype.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V009,R,R,"AC=40, AN=1614000, AF=2.5e-05",AF<1e-4,1.5,OK,gnomAD,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V009,C,C,"csq=missense_variant, loftee=-, AM=0.66, SpliceAI=-",block max of [AlphaMissense 0.660 > 0.564] -> AlphaMissense 0.660 > 0.564,2.0,OK,VEP/LOFTEE/AlphaMissense/SpliceAI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V009,G,G,"LOEUF=-, misZ=1.2, gnomAD v4.1",misZ<=3.09,0.0,OK,gnomAD constraint,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V009,I,I,"inheritance=compound_het, MOI=CONSISTENT",compound_het,2.0,OK,trio genotype + HPO MOI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V009,T,celltype_specificity_percentile,2.7,percentile>=95:+2; >=80:+1; unrelated&share>=0.5:-1; else 0,-1.0,CONCENTRATED_UNRELATED,"synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)",synthetic,celltypes_per_phenotype.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V010,R,R,"AC=2100, AN=1614000, AF=0.0013",AF<1e-2,0.0,OK,gnomAD,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V010,C,C,"csq=synonymous_variant, loftee=-, AM=-, SpliceAI=0.01",block max of [SpliceAI 0.01 < 0.2] -> SpliceAI 0.01 < 0.2,0.0,OK,VEP/LOFTEE/AlphaMissense/SpliceAI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V010,G,G,"LOEUF=-, misZ=-, gnomAD v4.1",not applicable to this consequence,0.0,NOT_APPLICABLE,gnomAD constraint,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V010,I,I,"inheritance=unknown, MOI=UNKNOWN",inheritance unknown,0.0,MISSING,trio genotype + HPO MOI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V010,T,celltype_specificity_percentile,0.4,percentile>=95:+2; >=80:+1; unrelated&share>=0.5:-1; else 0,-1.0,CONCENTRATED_UNRELATED,"synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)",synthetic,celltypes_per_phenotype.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V011,R,R,"AC=, AN=, AF=",AF missing (not treated as rare),0.0,MISSING,gnomAD,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V011,C,C,"csq=missense_variant, loftee=-, AM=0.7, SpliceAI=-",block max of [AlphaMissense 0.700 > 0.564] -> AlphaMissense 0.700 > 0.564,2.0,OK,VEP/LOFTEE/AlphaMissense/SpliceAI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V011,G,G,"LOEUF=-, misZ=-, gnomAD v4.1",missense Z missing,0.0,MISSING,gnomAD constraint,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V011,I,I,"inheritance=de_novo, MOI=UNKNOWN",de_novo,2.0,OK,trio genotype + HPO MOI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V011,T,celltype_specificity_percentile,98.8,percentile>=95:+2; >=80:+1; unrelated&share>=0.5:-1; else 0,2.0,OK,"synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)",synthetic,celltypes_per_phenotype.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V012,R,R,"AC=0, AN=1614000, AF=0.0","absent_in_gnomad (AC=0, AN>0)",2.0,OK,gnomAD,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V012,C,C,"csq=missense_variant, loftee=-, AM=-, SpliceAI=-",missense without AlphaMissense score,0.0,MISSING,VEP/LOFTEE/AlphaMissense/SpliceAI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V012,G,G,"LOEUF=-, misZ=-, gnomAD v4.1",missense Z missing,0.0,MISSING,gnomAD constraint,v4.1,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V012,I,I,"inheritance=unknown, MOI=UNKNOWN",inheritance unknown,0.0,MISSING,trio genotype + HPO MOI,,synthetic_candidates.csv,<TIMESTAMP>
SYNTHETIC_CASE_01,SYN_V012,T,celltype_specificity_percentile,,percentile>=95:+2; >=80:+1; unrelated&share>=0.5:-1; else 0,0.0,GENE_NOT_IN_ATLAS,"synthetic_single_cell_type.tsv x celltypes_per_phenotype (inhibitory neuron, excitatory neuron)",synthetic,celltypes_per_phenotype.csv,<TIMESTAMP>
""", 'tables/ranked_variants.csv': """\
celltype_rank,baseline_rank,delta_rank,variant_id,gene_symbol,chrom,pos,ref,alt,consequence,inheritance,points_R,points_C,points_G,points_I,points_T,total_baseline,total_celltype,status_T,evidence,missing_blocks,clinvar_display_only
1,2,1,SYN_V003,SYNGENE_A,chr3,3000303,A,G,missense_variant,de_novo,2.0,2.0,1.0,2.0,2.0,7.0,9.0,OK,SUFFICIENT,,Uncertain_significance
2,1,-1,SYN_V001,SYNGENE_E,chr1,1000101,C,T,stop_gained,de_novo,2.0,3.0,1.0,2.0,0.0,8.0,8.0,OK,SUFFICIENT,,Pathogenic
3,5,2,SYN_V007,SYNGENE_B,chr7,7000707,A,T,intron_variant,de_novo,2.0,2.0,0.0,2.0,2.0,6.0,8.0,OK,SUFFICIENT,,
4,8,4,SYN_V011,SYNGENE_D,chr11,11001111,A,C,missense_variant,de_novo,0.0,2.0,0.0,2.0,2.0,4.0,6.0,OK,SUFFICIENT,R;G,
5,3,-2,SYN_V008,SYNGENE_J,chr8,8000808,C,A,missense_variant,de_novo,1.5,2.0,1.0,2.0,-1.0,6.5,5.5,CONCENTRATED_UNRELATED,SUFFICIENT,,
6,4,-2,SYN_V006,SYNGENE_G,chr6,6000606,G,T,frameshift_variant,inherited_het,2.0,3.0,1.0,0.0,-1.0,6.0,5.0,CONCENTRATED_UNRELATED,SUFFICIENT,,
7,6,-1,SYN_V004,SYNGENE_H,chr4,4000404,T,C,missense_variant,de_novo,1.5,2.0,0.0,2.0,-1.0,5.5,4.5,CONCENTRATED_UNRELATED,SUFFICIENT,,
8,7,-1,SYN_V009,SYNGENE_I,chr9,9000909,G,C,missense_variant,compound_het,1.5,2.0,0.0,2.0,-1.0,5.5,4.5,CONCENTRATED_UNRELATED,SUFFICIENT,,
9,9,0,SYN_V002,SYNGENE_C,chr2,2000202,G,A,missense_variant,inherited_het,1.5,2.0,0.0,0.0,-1.0,3.5,2.5,CONCENTRATED_UNRELATED,SUFFICIENT,,
10,10,0,SYN_V005,SYNGENE_F,chr5,5000505,C,G,missense_variant,inherited_het,1.5,1.0,0.0,0.0,0.0,2.5,2.5,OK,SUFFICIENT,,
11,11,0,SYN_V012,SYNGENE_K,chr12,12001212,C,T,missense_variant,unknown,2.0,0.0,0.0,0.0,0.0,2.0,2.0,GENE_NOT_IN_ATLAS,INSUFFICIENT_EVIDENCE,C;G;I,
12,12,0,SYN_V010,SYNGENE_C,chr10,10001010,T,G,synonymous_variant,unknown,0.0,0.0,0.0,0.0,-1.0,0.0,-1.0,CONCENTRATED_UNRELATED,SUFFICIENT,I,Benign
"""})
