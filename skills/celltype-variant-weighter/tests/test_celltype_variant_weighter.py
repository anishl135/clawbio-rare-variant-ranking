"""Tests for celltype-variant-weighter (synthetic fixtures; see examples/)."""
from __future__ import annotations

import csv
import importlib.util
import json
import random
import shutil
import sys
from pathlib import Path

import numpy as np
import pytest
from hypothesis import given, settings, strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner

SKILL_DIR = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("celltype_variant_weighter", SKILL_DIR / "celltype_variant_weighter.py")
w = importlib.util.module_from_spec(spec)
sys.modules["celltype_variant_weighter"] = w
spec.loader.exec_module(w)
EX = SKILL_DIR / "examples"


def write_csv(path: Path, header: list[str], rows: list[list[str]]) -> Path:
    with path.open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh)
        writer.writerow(header)
        writer.writerows(rows)
    return path


def write_atlas(path: Path, rows: list[tuple[str, str, str, float]]) -> Path:
    with path.open("w", encoding="utf-8") as fh:
        fh.write("Gene\tGene name\tCell type\tnTPM\n")
        for row in rows:
            fh.write("\t".join(str(value) for value in row) + "\n")
    return path


def write_celltypes(path: Path, rows: list[tuple[str, str, str, str]]) -> Path:
    return write_csv(path, ["hpo_id", "cell_type", "status", "atlas"], [list(r) for r in rows])


@pytest.fixture(scope="module")
def ctx():
    atlas = w.WeighterAtlas(EX / "synthetic_single_cell_type.tsv")
    with (EX / "synthetic_candidates.csv").open() as fh:
        cands = [dict(r) for r in csv.DictReader(fh)]
    return atlas, cands, w.load_celltypes(EX / "synthetic_celltypes_per_phenotype.csv")


def run(ctx, celltypes=None, cands=None):
    atlas, c, ct = ctx
    return w.weigh(cands or c, ct if celltypes is None else celltypes, {}, atlas, dict(w.DEFAULTS), "T", "v", "t")


def test_neuronal_gene_up_liver_gene_down(ctx):
    g = run(ctx)["genes"]
    assert g["SYNGENE_A"]["points_T"] == 2.0                       # inhibitory-neuron specific
    assert g["SYNGENE_C"]["status"] == "CONCENTRATED_UNRELATED"     # hepatocyte specific
    assert g["SYNGENE_C"]["points_T"] == -1.0


def test_broad_gene_not_penalised(ctx):
    g = run(ctx)["genes"]["SYNGENE_E"]
    assert g["points_T"] == 0.0 and g["status"] == "OK"


def test_gene_not_in_atlas(ctx):
    assert run(ctx)["genes"]["SYNGENE_K"]["status"] == "GENE_NOT_IN_ATLAS"


def test_no_cell_type_context_gives_all_zero(ctx):
    """Property: with no significant cell type, every gene scores 0 with NO_CELL_TYPE_CONTEXT."""
    res = run(ctx, celltypes={"HP:9000103": []})
    assert all(g["points_T"] == 0.0 and g["status"] == "NO_CELL_TYPE_CONTEXT" for g in res["genes"].values())


def test_points_bounded_and_order_independent(ctx):
    """Property: points in [-1, +2] and independent of candidate row order."""
    base = run(ctx)
    rng = random.Random(3)
    for _ in range(10):
        shuffled = ctx[1][:]
        rng.shuffle(shuffled)
        res = run(ctx, cands=shuffled)
        assert res["genes"] == base["genes"]
        assert [e["variant_id"] for e in res["evidence"]] == [e["variant_id"] for e in base["evidence"]]
    assert all(-1.0 <= g["points_T"] <= 2.0 for g in base["genes"].values())


def test_percentile_known_answer():
    """Mid-rank percentile: value 2 in [1,2,2,3] -> (1 + 0.5*2)/4 = 50%."""
    import numpy as np
    assert w.percentile(2.0, np.array([1.0, 2.0, 2.0, 3.0])) == pytest.approx(50.0)


def test_demo_end_to_end(tmp_path):
    assert w.main(["--demo", "--output", str(tmp_path)]) == 0
    for f in ["report.md", "result.json", "tables/celltype_weights.csv", "tables/evidence_rows.csv",
              "figures/candidate_specificity_heatmap.png", "reproducibility/checksums.sha256"]:
        assert (tmp_path / f).exists(), f
    assert "It is not a medical device" in (tmp_path / "report.md").read_text()
    res = json.loads((tmp_path / "result.json").read_text())
    assert res["reference_provenance"]["specificity_source"]["sha256"]
    cmds = (tmp_path / "reproducibility" / "commands.sh").read_text()
    assert "$OUTPUT_DIR" in cmds and "/home/" not in cmds


@given(
    val=st.floats(0.0, 1.0, allow_nan=False, allow_infinity=False),
    pop=st.lists(st.floats(0.0, 1.0, allow_nan=False, allow_infinity=False), min_size=2, max_size=25),
)
@settings(deadline=None)
def test_percentile_bounds_hypothesis(val, pop):
    """Property (Hypothesis): empirical percentile is always in [0, 100]."""
    pct = w.percentile(val, np.array(pop))
    assert 0.0 <= pct <= 100.0


# ── High-severity regressions: atlas contract, gene IDs, IC weights, off-target ──


def test_main_refuses_a_mapper_atlas_that_differs_from_the_specificity_source(tmp_path):
    """Workflow step 1: the mapper output's atlas must be the specificity source."""
    cands = write_csv(tmp_path / "cands.csv", ["variant_id", "gene_symbol"], [["V1", "SYNGENE_A"]])
    celltypes = write_celltypes(
        tmp_path / "celltypes.csv",
        [("HP:9000101", "inhibitory neuron", "SIGNIFICANT", "different_atlas.tsv")],
    )
    with pytest.raises(SystemExit, match="atlas mismatch"):
        w.main([
            "--input", str(cands), "--celltypes", str(celltypes),
            "--specificity-source", str(EX / "synthetic_single_cell_type.tsv"),
            "--output", str(tmp_path / "out"),
        ])
    assert not (tmp_path / "out" / "result.json").exists()


def test_main_refuses_celltypes_without_an_atlas_column(tmp_path):
    cands = write_csv(tmp_path / "cands.csv", ["variant_id", "gene_symbol"], [["V1", "SYNGENE_A"]])
    celltypes = write_csv(
        tmp_path / "celltypes.csv",
        ["hpo_id", "cell_type", "status"],
        [["HP:9000101", "inhibitory neuron", "SIGNIFICANT"]],
    )
    with pytest.raises(SystemExit, match="no 'atlas' column"):
        w.main([
            "--input", str(cands), "--celltypes", str(celltypes),
            "--specificity-source", str(EX / "synthetic_single_cell_type.tsv"),
            "--output", str(tmp_path / "out"),
        ])


def test_gene_id_only_candidate_joins_the_atlas(tmp_path):
    """SKILL.md input contract: at least one of gene_symbol, gene_id is required."""
    cands = write_csv(tmp_path / "cands.csv", ["variant_id", "gene_id"], [["V1", "SYNG53011043"]])
    out = tmp_path / "out"
    assert w.main([
        "--input", str(cands),
        "--celltypes", str(EX / "synthetic_celltypes_per_phenotype.csv"),
        "--specificity-source", str(EX / "synthetic_single_cell_type.tsv"),
        "--output", str(out),
    ]) == 0
    res = json.loads((out / "result.json").read_text())
    assert set(res["genes"]) == {"SYNGENE_A"}
    assert res["genes"]["SYNGENE_A"]["status"] == "OK"
    assert res["genes"]["SYNGENE_A"]["points_T"] == 2.0
    evidence = list(csv.DictReader((out / "tables" / "evidence_rows.csv").open()))
    assert evidence[0]["variant_id"] == "V1"


def test_gene_id_beats_a_stale_symbol(tmp_path):
    """A current Ensembl ID must not lose to a renamed/alias gene symbol."""
    cands = write_csv(
        tmp_path / "cands.csv",
        ["variant_id", "gene_symbol", "gene_id"],
        [["V1", "OLD_SYMBOL", "SYNG53011043"]],
    )
    out = tmp_path / "out"
    assert w.main([
        "--input", str(cands),
        "--celltypes", str(EX / "synthetic_celltypes_per_phenotype.csv"),
        "--specificity-source", str(EX / "synthetic_single_cell_type.tsv"),
        "--output", str(out),
    ]) == 0
    res = json.loads((out / "result.json").read_text())
    assert set(res["genes"]) == {"SYNGENE_A"}
    assert res["genes"]["SYNGENE_A"]["points_T"] == 2.0


def test_unknown_gene_is_reported_not_dropped(tmp_path):
    cands = write_csv(
        tmp_path / "cands.csv",
        ["variant_id", "gene_symbol", "gene_id"],
        [["V1", "NOPE", "NOPE"]],
    )
    out = tmp_path / "out"
    assert w.main([
        "--input", str(cands),
        "--celltypes", str(EX / "synthetic_celltypes_per_phenotype.csv"),
        "--specificity-source", str(EX / "synthetic_single_cell_type.tsv"),
        "--output", str(out),
    ]) == 0
    res = json.loads((out / "result.json").read_text())
    assert res["genes"]["NOPE"]["status"] == "GENE_NOT_IN_ATLAS"
    evidence = list(csv.DictReader((out / "tables" / "evidence_rows.csv").open()))
    assert evidence[0]["variant_id"] == "V1"
    assert evidence[0]["status"] == "GENE_NOT_IN_ATLAS"


def test_candidate_without_gene_fields_does_not_crash(tmp_path):
    cands = write_csv(tmp_path / "cands.csv", ["variant_id"], [["V1"]])
    out = tmp_path / "out"
    assert w.main([
        "--input", str(cands),
        "--celltypes", str(EX / "synthetic_celltypes_per_phenotype.csv"),
        "--specificity-source", str(EX / "synthetic_single_cell_type.tsv"),
        "--output", str(out),
    ]) == 0
    res = json.loads((out / "result.json").read_text())
    assert res["genes"]["V1"]["status"] == "GENE_NOT_IN_ATLAS"


def test_ensembl_version_suffix_is_normalised(tmp_path):
    atlas = w.WeighterAtlas(write_atlas(tmp_path / "atlas.tsv", [
        ("ENSG00000123456.12", "GENE_A", "inhibitory neuron", 10.0),
        ("ENSG00000123456.12", "GENE_A", "hepatocyte", 10.0),
    ]))
    key, gi, match = w.resolve_candidate_gene({"variant_id": "V1", "gene_id": "ENSG00000123456"}, atlas)
    assert (key, match) == ("GENE_A", "gene_id")
    assert gi is not None


def test_ensembl_version_suffix_known_answer():
    assert w.normalise_gene_id("ENSG00000123456.12") == "ENSG00000123456"
    assert w.normalise_gene_id("SYNG53011043") == "SYNG53011043"


def test_ic_weights_are_normalised(ctx):
    atlas, cands, _ = ctx
    celltypes = {"HP:1": ["inhibitory neuron"], "HP:2": ["excitatory neuron"]}
    res = w.weigh(cands, celltypes, {"HP:1": 9.0, "HP:2": 1.0}, atlas, dict(w.DEFAULTS), "T", "v", "t")
    assert res["omega"]["HP:1"] == pytest.approx(0.9)
    assert res["omega"]["HP:2"] == pytest.approx(0.1)
    assert res["ic_dropped"] == {}
    assert res["ic_fallback"] is False


def test_zero_and_missing_ic_terms_are_dropped(ctx):
    atlas, cands, _ = ctx
    celltypes = {
        "HP:1": ["inhibitory neuron"],
        "HP:2": ["excitatory neuron"],
        "HP:3": ["astrocyte"],
    }
    res = w.weigh(cands, celltypes, {"HP:1": 1.0, "HP:2": 0.0}, atlas, dict(w.DEFAULTS), "T", "v", "t")
    assert res["omega"] == pytest.approx({"HP:1": 1.0})
    assert res["ic_dropped"] == {"HP:2": "zero_ic", "HP:3": "missing_ic"}
    assert res["relevant"] == ["inhibitory neuron"]


def test_all_zero_ic_falls_back_to_equal_weights(ctx):
    atlas, cands, _ = ctx
    celltypes = {"HP:1": ["inhibitory neuron"], "HP:2": ["excitatory neuron"]}
    res = w.weigh(cands, celltypes, {"HP:1": 0.0, "HP:2": 0.0}, atlas, dict(w.DEFAULTS), "T", "v", "t")
    assert res["omega"]["HP:1"] == pytest.approx(0.5)
    assert res["omega"]["HP:2"] == pytest.approx(0.5)
    assert res["ic_fallback"] is True
    assert res["ic_dropped"] == {}


def test_gene_output_order_is_alphabetical_and_input_order_independent(ctx):
    base = run(ctx)
    shuffled = ctx[1][:]
    random.Random(7).shuffle(shuffled)
    other = run(ctx, cands=shuffled)
    assert list(base["genes"]) == sorted(base["genes"])
    assert list(other["genes"]) == list(base["genes"])


def test_no_ic_file_uses_equal_weights(ctx):
    res = run(ctx, celltypes={"HP:1": ["inhibitory neuron"], "HP:2": ["excitatory neuron"]})
    assert res["omega"]["HP:1"] == pytest.approx(0.5)
    assert res["omega"]["HP:2"] == pytest.approx(0.5)
    assert res["ic_fallback"] is False
    assert res["ic_dropped"] == {}


def test_high_percentile_off_target_gene_is_penalised(tmp_path):
    """Workflow step 6: unrelated concentration wins over a high percentile."""
    rows = [("G0", "TARGET", "unrelated", 60.0), ("G0", "TARGET", "relevant", 40.0)]
    rows += [(f"G{i}", f"BG{i}", "unrelated", 100.0) for i in range(1, 11)]
    atlas = w.WeighterAtlas(write_atlas(tmp_path / "atlas.tsv", rows))
    cands = [{"variant_id": "V1", "gene_symbol": "TARGET"}]
    res = w.weigh(cands, {"HP:1": ["relevant"]}, {}, atlas, dict(w.DEFAULTS), "T", "v", "t")
    gene = res["genes"]["TARGET"]
    assert gene["percentile"] >= 95.0
    assert gene["top_overall_cell_type"] == "unrelated"
    assert gene["status"] == "CONCENTRATED_UNRELATED"
    assert gene["points_T"] == -1.0


@given(
    weights=st.dictionaries(
        st.sampled_from(["HP:1", "HP:2", "HP:3", "HP:4"]),
        st.floats(0.01, 100.0),
        min_size=1,
    )
)
@settings(deadline=None)
def test_ic_weights_are_normalised_hypothesis(weights):
    """Property: positive IC values produce a normalised, strictly positive weight vector."""
    terms = sorted(weights)
    omega, dropped, fallback = w.compute_term_weights(terms, weights)
    assert dropped == {} and fallback is False
    assert sum(omega.values()) == pytest.approx(1.0)
    assert all(value > 0 for value in omega.values())


@given(st.text(alphabet="ACGT0123456789.ENSG", max_size=20))
@settings(deadline=None)
def test_gene_id_normalisation_is_idempotent(value):
    """Property: normalising an Ensembl-style ID twice changes nothing."""
    once = w.normalise_gene_id(value)
    assert w.normalise_gene_id(once) == once


def test_evidence_row_carries_term_cell_type_q_value_and_atlas_version(tmp_path):
    out = tmp_path / "out"
    assert w.main([
        "--input", str(EX / "synthetic_candidates.csv"),
        "--celltypes", str(EX / "synthetic_celltypes_per_phenotype.csv"),
        "--specificity-source", str(EX / "synthetic_single_cell_type.tsv"),
        "--atlas-version", "HPA-test-v1",
        "--output", str(out),
    ]) == 0
    row = next(csv.DictReader((out / "tables" / "evidence_rows.csv").open()))
    assert row["source_version"] == "HPA-test-v1"
    assert row["hpo_ids"] == "HP:9000101;HP:9000101"
    assert row["cell_types"] == "inhibitory neuron;excitatory neuron"
    assert row["q_values"] == "0.002;0.006"
    result = json.loads((out / "result.json").read_text())
    assert result["atlas_version"] == "HPA-test-v1"


def test_evidence_query_or_file_uses_the_actual_celltypes_name(tmp_path):
    celltypes = tmp_path / "mapper_out.csv"
    shutil.copy(EX / "synthetic_celltypes_per_phenotype.csv", celltypes)
    out = tmp_path / "out"
    assert w.main([
        "--input", str(EX / "synthetic_candidates.csv"),
        "--celltypes", str(celltypes),
        "--specificity-source", str(EX / "synthetic_single_cell_type.tsv"),
        "--output", str(out),
    ]) == 0
    row = next(csv.DictReader((out / "tables" / "evidence_rows.csv").open()))
    assert row["query_or_file"] == "mapper_out.csv"


def test_top_relevant_share_is_reported(ctx):
    genes = run(ctx)["genes"]
    assert genes["SYNGENE_A"]["top_relevant_share"] == pytest.approx(0.70)
    assert genes["SYNGENE_C"]["top_relevant_share"] == pytest.approx(0.015)
    assert genes["SYNGENE_C"]["top_overall_share"] == pytest.approx(0.75)
    assert genes["SYNGENE_K"]["top_relevant_share"] is None


def test_checksums_cover_the_reproducibility_bundle(tmp_path):
    assert w.main(["--demo", "--output", str(tmp_path)]) == 0
    text = (tmp_path / "reproducibility" / "checksums.sha256").read_text()
    assert "reproducibility/commands.sh" in text
    assert "reproducibility/environment.yml" in text


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("celltype-variant-weighter", tmp_path, float_digits=6) == snapshot({'report.md': """\
# Cell-Type Variant Weighter Report

**Input**: synthetic_candidates.csv (SYNTHETIC DEMO)  \n\
**Atlas**: synthetic_single_cell_type.tsv (synthetic; 130 expressed genes = null population)  \n\
**Relevant cell types**: excitatory neuron, inhibitory neuron  \n\
**Term weights (IC-normalised)**: HP:9000101=1.00  \n\

| gene | CT percentile | top relevant cell type (share) | top overall cell type (share) | points_T | status |
|---|---|---|---|---|---|
| SYNGENE_A | 99.6 | inhibitory neuron (0.70) | inhibitory neuron (0.70) | +2 | OK |
| SYNGENE_B | 98.1 | excitatory neuron (0.45) | excitatory neuron (0.45) | +2 | OK |
| SYNGENE_C | 0.4 | excitatory neuron (0.01) | hepatocyte (0.75) | -1 | CONCENTRATED_UNRELATED |
| SYNGENE_D | 98.8 | inhibitory neuron (0.55) | inhibitory neuron (0.55) | +2 | OK |
| SYNGENE_E | 68.8 | excitatory neuron (0.09) | astrocyte (0.11) | +0 | OK |
| SYNGENE_F | 2.7 | excitatory neuron (0.03) | chondrocyte (0.40) | +0 | OK |
| SYNGENE_G | 1.1 | excitatory neuron (0.02) | cardiomyocyte (0.80) | -1 | CONCENTRATED_UNRELATED |
| SYNGENE_H | 6.5 | excitatory neuron (0.04) | chondrocyte (0.60) | -1 | CONCENTRATED_UNRELATED |
| SYNGENE_I | 2.7 | excitatory neuron (0.03) | oligodendrocyte (0.50) | -1 | CONCENTRATED_UNRELATED |
| SYNGENE_J | 2.7 | excitatory neuron (0.03) | cardiomyocyte (0.50) | -1 | CONCENTRATED_UNRELATED |
| SYNGENE_K | - | - | - | +0 | GENE_NOT_IN_ATLAS |

Points: expression concentrated (share >= 0.5) in an unrelated cell type -> -1; otherwise percentile against all expressed atlas genes (95th -> +2, 80th -> +1). Broad expression is never penalised.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "celltype-variant-weighter",
  "version": "0.1.0",
  "generated_utc": "<TIMESTAMP>",
  "demo": true,
  "input": "synthetic_candidates.csv",
  "atlas": "synthetic_single_cell_type.tsv",
  "atlas_version": "synthetic",
  "atlas_sha256": "537351fb49407d93d4628d48a1fd621dc097e9efecbfb05ba5c146fcfba34c50",
  "reference_provenance": {
    "input": {
      "file": "synthetic_candidates.csv",
      "sha256": "4eb24a8658443aca5a2ca595723cc506f46f46532b98644cc60bd58df720fb16"
    },
    "celltypes": {
      "file": "synthetic_celltypes_per_phenotype.csv",
      "sha256": "cfbde1612a70387471c7a4822f46e7c5719501a2ceef44fc70cd879ce31d2f44"
    },
    "hpo_terms": null,
    "specificity_source": {
      "file": "synthetic_single_cell_type.tsv",
      "sha256": "537351fb49407d93d4628d48a1fd621dc097e9efecbfb05ba5c146fcfba34c50"
    }
  },
  "params": {
    "percentile_strong": 95.0,
    "points_strong": 2.0,
    "percentile_moderate": 80.0,
    "points_moderate": 1.0,
    "concentration": 0.5,
    "points_unrelated": -1.0
  },
  "relevant_cell_types": [
    "excitatory neuron",
    "inhibitory neuron"
  ],
  "term_weights": {
    "HP:9000101": 1.0
  },
  "term_weights_dropped": {},
  "term_weights_fallback": false,
  "background_genes": 130,
  "genes": {
    "SYNGENE_A": {
      "gene_symbol": "SYNGENE_A",
      "ct_score": 0.45,
      "percentile": 99.62,
      "top_relevant_cell_type": "inhibitory neuron",
      "top_relevant_share": 0.7,
      "top_overall_cell_type": "inhibitory neuron",
      "top_overall_share": 0.7,
      "points_T": 2.0,
      "status": "OK"
    },
    "SYNGENE_B": {
      "gene_symbol": "SYNGENE_B",
      "ct_score": 0.35,
      "percentile": 98.08,
      "top_relevant_cell_type": "excitatory neuron",
      "top_relevant_share": 0.45,
      "top_overall_cell_type": "excitatory neuron",
      "top_overall_share": 0.45,
      "points_T": 2.0,
      "status": "OK"
    },
    "SYNGENE_C": {
      "gene_symbol": "SYNGENE_C",
      "ct_score": 0.015,
      "percentile": 0.38,
      "top_relevant_cell_type": "excitatory neuron",
      "top_relevant_share": 0.015,
      "top_overall_cell_type": "hepatocyte",
      "top_overall_share": 0.75,
      "points_T": -1.0,
      "status": "CONCENTRATED_UNRELATED"
    },
    "SYNGENE_D": {
      "gene_symbol": "SYNGENE_D",
      "ct_score": 0.425,
      "percentile": 98.85,
      "top_relevant_cell_type": "inhibitory neuron",
      "top_relevant_share": 0.55,
      "top_overall_cell_type": "inhibitory neuron",
      "top_overall_share": 0.55,
      "points_T": 2.0,
      "status": "OK"
    },
    "SYNGENE_E": {
      "gene_symbol": "SYNGENE_E",
      "ct_score": 0.08745,
      "percentile": 68.85,
      "top_relevant_cell_type": "excitatory neuron",
      "top_relevant_share": 0.093,
      "top_overall_cell_type": "astrocyte",
      "top_overall_share": 0.109,
      "points_T": 0.0,
      "status": "OK"
    },
    "SYNGENE_F": {
      "gene_symbol": "SYNGENE_F",
      "ct_score": 0.03,
      "percentile": 2.69,
      "top_relevant_cell_type": "excitatory neuron",
      "top_relevant_share": 0.03,
      "top_overall_cell_type": "chondrocyte",
      "top_overall_share": 0.4,
      "points_T": 0.0,
      "status": "OK"
    },
    "SYNGENE_G": {
      "gene_symbol": "SYNGENE_G",
      "ct_score": 0.01818,
      "percentile": 1.15,
      "top_relevant_cell_type": "excitatory neuron",
      "top_relevant_share": 0.018,
      "top_overall_cell_type": "cardiomyocyte",
      "top_overall_share": 0.8,
      "points_T": -1.0,
      "status": "CONCENTRATED_UNRELATED"
    },
    "SYNGENE_H": {
      "gene_symbol": "SYNGENE_H",
      "ct_score": 0.03636,
      "percentile": 6.54,
      "top_relevant_cell_type": "excitatory neuron",
      "top_relevant_share": 0.036,
      "top_overall_cell_type": "chondrocyte",
      "top_overall_share": 0.6,
      "points_T": -1.0,
      "status": "CONCENTRATED_UNRELATED"
    },
    "SYNGENE_I": {
      "gene_symbol": "SYNGENE_I",
      "ct_score": 0.03,
      "percentile": 2.69,
      "top_relevant_cell_type": "excitatory neuron",
      "top_relevant_share": 0.03,
      "top_overall_cell_type": "oligodendrocyte",
      "top_overall_share": 0.5,
      "points_T": -1.0,
      "status": "CONCENTRATED_UNRELATED"
    },
    "SYNGENE_J": {
      "gene_symbol": "SYNGENE_J",
      "ct_score": 0.03,
      "percentile": 2.69,
      "top_relevant_cell_type": "excitatory neuron",
      "top_relevant_share": 0.03,
      "top_overall_cell_type": "cardiomyocyte",
      "top_overall_share": 0.5,
      "points_T": -1.0,
      "status": "CONCENTRATED_UNRELATED"
    },
    "SYNGENE_K": {
      "gene_symbol": "SYNGENE_K",
      "ct_score": null,
      "percentile": null,
      "top_relevant_cell_type": "",
      "top_relevant_share": null,
      "top_overall_cell_type": "",
      "top_overall_share": null,
      "points_T": 0.0,
      "status": "GENE_NOT_IN_ATLAS"
    }
  },
  "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
}\
""", 'tables/celltype_weights.csv': """\
gene_symbol,ct_score,percentile,top_relevant_cell_type,top_relevant_share,top_overall_cell_type,top_overall_share,points_T,status
SYNGENE_A,0.45,99.62,inhibitory neuron,0.7,inhibitory neuron,0.7,2.0,OK
SYNGENE_B,0.35,98.08,excitatory neuron,0.45,excitatory neuron,0.45,2.0,OK
SYNGENE_C,0.015,0.38,excitatory neuron,0.015,hepatocyte,0.75,-1.0,CONCENTRATED_UNRELATED
SYNGENE_D,0.425,98.85,inhibitory neuron,0.55,inhibitory neuron,0.55,2.0,OK
SYNGENE_E,0.08745,68.85,excitatory neuron,0.093,astrocyte,0.109,0.0,OK
SYNGENE_F,0.03,2.69,excitatory neuron,0.03,chondrocyte,0.4,0.0,OK
SYNGENE_G,0.01818,1.15,excitatory neuron,0.018,cardiomyocyte,0.8,-1.0,CONCENTRATED_UNRELATED
SYNGENE_H,0.03636,6.54,excitatory neuron,0.036,chondrocyte,0.6,-1.0,CONCENTRATED_UNRELATED
SYNGENE_I,0.03,2.69,excitatory neuron,0.03,oligodendrocyte,0.5,-1.0,CONCENTRATED_UNRELATED
SYNGENE_J,0.03,2.69,excitatory neuron,0.03,cardiomyocyte,0.5,-1.0,CONCENTRATED_UNRELATED
SYNGENE_K,,,,,,,0.0,GENE_NOT_IN_ATLAS
""", 'tables/evidence_rows.csv': """\
case_id,variant_id,block,field,raw_value,rule,points,status,source,source_version,query_or_file,retrieved_at,hpo_ids,cell_types,q_values
SYNTHETIC_CASE_01,SYN_V001,T,celltype_specificity_percentile,68.85,top cell type unrelated & share>=0.5:-1; percentile>=95:+2; >=80:+1; else 0,0.0,OK,"synthetic_single_cell_type.tsv x synthetic_celltypes_per_phenotype.csv (excitatory neuron, inhibitory neuron)",synthetic,synthetic_celltypes_per_phenotype.csv,<TIMESTAMP>,HP:9000101;HP:9000101,inhibitory neuron;excitatory neuron,0.002;0.006
SYNTHETIC_CASE_01,SYN_V002,T,celltype_specificity_percentile,0.38,top cell type unrelated & share>=0.5:-1; percentile>=95:+2; >=80:+1; else 0,-1.0,CONCENTRATED_UNRELATED,"synthetic_single_cell_type.tsv x synthetic_celltypes_per_phenotype.csv (excitatory neuron, inhibitory neuron)",synthetic,synthetic_celltypes_per_phenotype.csv,<TIMESTAMP>,HP:9000101;HP:9000101,inhibitory neuron;excitatory neuron,0.002;0.006
SYNTHETIC_CASE_01,SYN_V003,T,celltype_specificity_percentile,99.62,top cell type unrelated & share>=0.5:-1; percentile>=95:+2; >=80:+1; else 0,2.0,OK,"synthetic_single_cell_type.tsv x synthetic_celltypes_per_phenotype.csv (excitatory neuron, inhibitory neuron)",synthetic,synthetic_celltypes_per_phenotype.csv,<TIMESTAMP>,HP:9000101;HP:9000101,inhibitory neuron;excitatory neuron,0.002;0.006
SYNTHETIC_CASE_01,SYN_V004,T,celltype_specificity_percentile,6.54,top cell type unrelated & share>=0.5:-1; percentile>=95:+2; >=80:+1; else 0,-1.0,CONCENTRATED_UNRELATED,"synthetic_single_cell_type.tsv x synthetic_celltypes_per_phenotype.csv (excitatory neuron, inhibitory neuron)",synthetic,synthetic_celltypes_per_phenotype.csv,<TIMESTAMP>,HP:9000101;HP:9000101,inhibitory neuron;excitatory neuron,0.002;0.006
SYNTHETIC_CASE_01,SYN_V005,T,celltype_specificity_percentile,2.69,top cell type unrelated & share>=0.5:-1; percentile>=95:+2; >=80:+1; else 0,0.0,OK,"synthetic_single_cell_type.tsv x synthetic_celltypes_per_phenotype.csv (excitatory neuron, inhibitory neuron)",synthetic,synthetic_celltypes_per_phenotype.csv,<TIMESTAMP>,HP:9000101;HP:9000101,inhibitory neuron;excitatory neuron,0.002;0.006
SYNTHETIC_CASE_01,SYN_V006,T,celltype_specificity_percentile,1.15,top cell type unrelated & share>=0.5:-1; percentile>=95:+2; >=80:+1; else 0,-1.0,CONCENTRATED_UNRELATED,"synthetic_single_cell_type.tsv x synthetic_celltypes_per_phenotype.csv (excitatory neuron, inhibitory neuron)",synthetic,synthetic_celltypes_per_phenotype.csv,<TIMESTAMP>,HP:9000101;HP:9000101,inhibitory neuron;excitatory neuron,0.002;0.006
SYNTHETIC_CASE_01,SYN_V007,T,celltype_specificity_percentile,98.08,top cell type unrelated & share>=0.5:-1; percentile>=95:+2; >=80:+1; else 0,2.0,OK,"synthetic_single_cell_type.tsv x synthetic_celltypes_per_phenotype.csv (excitatory neuron, inhibitory neuron)",synthetic,synthetic_celltypes_per_phenotype.csv,<TIMESTAMP>,HP:9000101;HP:9000101,inhibitory neuron;excitatory neuron,0.002;0.006
SYNTHETIC_CASE_01,SYN_V008,T,celltype_specificity_percentile,2.69,top cell type unrelated & share>=0.5:-1; percentile>=95:+2; >=80:+1; else 0,-1.0,CONCENTRATED_UNRELATED,"synthetic_single_cell_type.tsv x synthetic_celltypes_per_phenotype.csv (excitatory neuron, inhibitory neuron)",synthetic,synthetic_celltypes_per_phenotype.csv,<TIMESTAMP>,HP:9000101;HP:9000101,inhibitory neuron;excitatory neuron,0.002;0.006
SYNTHETIC_CASE_01,SYN_V009,T,celltype_specificity_percentile,2.69,top cell type unrelated & share>=0.5:-1; percentile>=95:+2; >=80:+1; else 0,-1.0,CONCENTRATED_UNRELATED,"synthetic_single_cell_type.tsv x synthetic_celltypes_per_phenotype.csv (excitatory neuron, inhibitory neuron)",synthetic,synthetic_celltypes_per_phenotype.csv,<TIMESTAMP>,HP:9000101;HP:9000101,inhibitory neuron;excitatory neuron,0.002;0.006
SYNTHETIC_CASE_01,SYN_V010,T,celltype_specificity_percentile,0.38,top cell type unrelated & share>=0.5:-1; percentile>=95:+2; >=80:+1; else 0,-1.0,CONCENTRATED_UNRELATED,"synthetic_single_cell_type.tsv x synthetic_celltypes_per_phenotype.csv (excitatory neuron, inhibitory neuron)",synthetic,synthetic_celltypes_per_phenotype.csv,<TIMESTAMP>,HP:9000101;HP:9000101,inhibitory neuron;excitatory neuron,0.002;0.006
SYNTHETIC_CASE_01,SYN_V011,T,celltype_specificity_percentile,98.85,top cell type unrelated & share>=0.5:-1; percentile>=95:+2; >=80:+1; else 0,2.0,OK,"synthetic_single_cell_type.tsv x synthetic_celltypes_per_phenotype.csv (excitatory neuron, inhibitory neuron)",synthetic,synthetic_celltypes_per_phenotype.csv,<TIMESTAMP>,HP:9000101;HP:9000101,inhibitory neuron;excitatory neuron,0.002;0.006
SYNTHETIC_CASE_01,SYN_V012,T,celltype_specificity_percentile,,top cell type unrelated & share>=0.5:-1; percentile>=95:+2; >=80:+1; else 0,0.0,GENE_NOT_IN_ATLAS,"synthetic_single_cell_type.tsv x synthetic_celltypes_per_phenotype.csv (excitatory neuron, inhibitory neuron)",synthetic,synthetic_celltypes_per_phenotype.csv,<TIMESTAMP>,HP:9000101;HP:9000101,inhibitory neuron;excitatory neuron,0.002;0.006
"""})
