"""Tests for ranker-benchmark (synthetic fixtures; requires the sibling pipeline skills)."""
from __future__ import annotations

import csv
import importlib.util
import json
import shutil
import sys
import zipfile
from pathlib import Path
from types import SimpleNamespace

import pytest
from hypothesis import given, settings, strategies as st
from inline_snapshot import snapshot

from clawbio.common import demo_runner

SKILL_DIR = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("ranker_benchmark", SKILL_DIR / "ranker_benchmark.py")
b = importlib.util.module_from_spec(spec)
sys.modules["ranker_benchmark"] = b
spec.loader.exec_module(b)

needs_siblings = pytest.mark.skipif(
    not all((SKILL_DIR.parent / s).exists() for s in
            ("hpo-celltype-mapper", "hpo-gene-phenotype-matcher", "celltype-variant-weighter", "rare-variant-ranker")),
    reason="needs the sibling pipeline skills")


def test_summarise_known_answer():
    rows = [{"rank_A": 10, "rank_B": 2}, {"rank_A": 3, "rank_B": 3}, {"rank_A": 1, "rank_B": 4}]
    s = b.summarise(rows, ["A", "B"], [("B", "A")], seed=1)
    assert s["arms"]["A"]["top1"] == 1 and s["arms"]["B"]["top5"] == 3
    c = s["comparisons"]["B_vs_A"]
    assert (c["improved"], c["worse"], c["unchanged"]) == (1, 1, 1)
    assert s["arms"]["A"]["mrr"] == pytest.approx(round((1 / 10 + 1 / 3 + 1) / 3, 4))


def test_synthetic_candidates_identically_distributed():
    """Property: variant-level evidence does not depend on whether a gene is causal."""
    import random
    r1, r2 = random.Random(5), random.Random(5)
    a = b.synthetic_candidate("C000", "CAUSAL", r1)
    d = b.synthetic_candidate("C000", "DECOY", r2)
    a.pop("gene_symbol"), d.pop("gene_symbol")
    assert a == d


def test_build_manifest_selects_single_gene_cases(tmp_path):
    zp = tmp_path / "pp.zip"
    def pp(pid, genes, n_terms):
        return {"id": pid, "phenotypicFeatures": [{"type": {"id": f"HP:900010{i}"}} for i in range(n_terms)],
                "interpretations": [{"diagnosis": {"genomicInterpretations": [
                    {"variantInterpretation": {"variationDescriptor": {"geneContext": {"symbol": g}}}} for g in genes]}}]}
    with zipfile.ZipFile(zp, "w") as zf:
        zf.writestr("a/1.json", json.dumps(pp("P1", ["G1"], 4)))
        zf.writestr("a/2.json", json.dumps(pp("P2", ["G1", "G2"], 4)))   # two genes -> excluded
        zf.writestr("b/3.json", json.dumps(pp("P3", ["G3"], 1)))         # too few terms -> excluded
    rows = b.build_manifest(zp, 10, 42, 3, tmp_path / "m.csv")
    assert [r["case_id"] for r in rows] == ["P1"]


@needs_siblings
def test_demo_end_to_end(tmp_path):
    assert b.main(["--demo", "--output", str(tmp_path)]) == 0
    for f in ["report.md", "result.json", "tables/per_case_ranks.csv", "tables/summary_metrics.csv",
              "tables/block_correlation.csv", "figures/rank_change.png", "figures/topk_recall.png",
              "figures/block_correlation_heatmap.png", "reproducibility/checksums.sha256"]:
        assert (tmp_path / f).exists(), f
    report = (tmp_path / "report.md").read_text()
    assert "did not help" in report and "It is not a medical device" in report
    res = json.loads((tmp_path / "result.json").read_text())
    assert res["manifest_sha256"] and len(res["cases"]) >= 5
    assert res["reference_provenance"]["manifest"]["sha256"] == res["manifest_sha256"]
    assert "mid_rank" in res["tie_policy"]
    cmds = (tmp_path / "reproducibility" / "commands.sh").read_text()
    assert "$OUTPUT_DIR" in cmds and "/home/" not in cmds


def test_rank_independent_of_causal_variant_id_and_tie_order():
    """Regression: mid_rank must not favour C000 over tied decoys regardless of list order."""
    tied_rows_causal_first = [
        {"variant_id": "C000", "gene_symbol": "CAUSAL", "total_baseline": 5.0, "points_C": 2.0, "points_R": 2.0},
        {"variant_id": "C001", "gene_symbol": "DECOY1", "total_baseline": 5.0, "points_C": 2.0, "points_R": 2.0},
        {"variant_id": "C002", "gene_symbol": "DECOY2", "total_baseline": 5.0, "points_C": 2.0, "points_R": 2.0},
        {"variant_id": "C003", "gene_symbol": "HIGH", "total_baseline": 7.0, "points_C": 2.0, "points_R": 2.0},
    ]
    tied_rows_causal_last = [
        {"variant_id": "C000", "gene_symbol": "DECOY1", "total_baseline": 5.0, "points_C": 2.0, "points_R": 2.0},
        {"variant_id": "C001", "gene_symbol": "HIGH", "total_baseline": 7.0, "points_C": 2.0, "points_R": 2.0},
        {"variant_id": "C002", "gene_symbol": "DECOY2", "total_baseline": 5.0, "points_C": 2.0, "points_R": 2.0},
        {"variant_id": "C049", "gene_symbol": "CAUSAL", "total_baseline": 5.0, "points_C": 2.0, "points_R": 2.0},
    ]
    r1, t1 = b.mid_rank(tied_rows_causal_first, "total_baseline", "CAUSAL")
    r2, t2 = b.mid_rank(tied_rows_causal_last, "total_baseline", "CAUSAL")
    # 1 strictly better + 3 tied -> mid-rank = 1 + (3 + 1)/2 = 3.0
    assert r1 == r2 == pytest.approx(3.0) and t1 == t2 == 3


@given(pairs=st.lists(
    st.tuples(st.integers(1, 50), st.integers(1, 50)),
    min_size=2,
    max_size=20,
))
@settings(deadline=None)
def test_summarise_invariants_hypothesis(pairs):
    """Property (Hypothesis): improved + worse + unchanged == n, and top1 <= top5 <= top10 <= n."""
    rows = [{"rank_A": a, "rank_B": r_b} for a, r_b in pairs]
    s = b.summarise(rows, ["A", "B"], [("B", "A")], seed=42)
    n = len(rows)
    for arm in ("A", "B"):
        m = s["arms"][arm]
        assert m["top1"] <= m["top5"] <= m["top10"] <= n
    c = s["comparisons"]["B_vs_A"]
    assert c["improved"] + c["worse"] + c["unchanged"] == n


def test_p_population_excludes_masked_genes():
    class Sim:
        def gene_score(self, terms, gene, masked):
            return (1.0 if gene == "G1" else 0.0, "D")

    class Mann:
        gene_diseases = {"G1": {"D"}, "G2": {"D"}}

    stub = SimpleNamespace(sim=Sim(), mann=Mann())
    assert b.Bench.p_population(stub, ["T"]) == [1.0, 0.0]
    assert b.Bench.p_population(stub, ["T"], {"G1"}) == [0.0]


def _hpo_dir(tmp_path: Path) -> Path:
    hpo = tmp_path / "hpo"
    hpo.mkdir()
    for src, dst in (("synthetic_hp.obo", "hp.obo"), ("synthetic_phenotype.hpoa", "phenotype.hpoa"),
                     ("synthetic_genes_to_phenotype.txt", "genes_to_phenotype.txt"),
                     ("synthetic_genes_to_disease.txt", "genes_to_disease.txt")):
        shutil.copy(b.EXAMPLES / src, hpo / dst)
    return hpo


@needs_siblings
def test_checksums_cover_the_reproducibility_bundle(tmp_path):
    assert b.main(["--demo", "--output", str(tmp_path)]) == 0
    text = (tmp_path / "reproducibility" / "checksums.sha256").read_text()
    assert "reproducibility/commands.sh" in text
    assert "reproducibility/environment.yml" in text


@needs_siblings
def test_demo_repro_records_non_default_parameters(tmp_path):
    assert b.main(["--demo", "--seed", "1", "--output", str(tmp_path)]) == 0
    cmds = (tmp_path / "reproducibility" / "commands.sh").read_text().replace("\\\n", " ")
    tokens = cmds.split()
    for flag, value in (("--seed", "1"), ("--decoys", "9"), ("--n-boot", "1000")):
        assert flag in tokens and tokens[tokens.index(flag) + 1] == value


@needs_siblings
def test_empty_evaluation_is_refused(tmp_path, capsys):
    hpo = _hpo_dir(tmp_path)
    manifest = tmp_path / "m.csv"
    manifest.write_text(
        "case_id,causal_gene,hpo_observed,hpo_excluded,source_file\n"
        "C1,NOT_IN_ATLAS,HP:9000101,,x\n"
    )
    rc = b.main([
        "--input", str(manifest), "--hpo-dir", str(hpo),
        "--specificity-source", str(b.EXAMPLES / "synthetic_single_cell_type.tsv"),
        "--decoys", "1", "--n-boot", "100", "--output", str(tmp_path / "out"),
    ])
    assert rc == 2
    assert "no evaluable cases" in capsys.readouterr().err


@needs_siblings
def test_skipped_cases_are_named_in_report(tmp_path):
    hpo = _hpo_dir(tmp_path)
    manifest = tmp_path / "m.csv"
    manifest.write_text(
        "case_id,causal_gene,hpo_observed,hpo_excluded,source_file\n"
        "C1,SYNGENE_A,HP:9000101,,x\n"
        "C2,NOT_IN_ATLAS,HP:9000101,,x\n"
    )
    out = tmp_path / "out"
    assert b.main([
        "--input", str(manifest), "--hpo-dir", str(hpo),
        "--specificity-source", str(b.EXAMPLES / "synthetic_single_cell_type.tsv"),
        "--decoys", "1", "--n-boot", "100", "--output", str(out),
    ]) == 0
    report = (out / "report.md").read_text()
    assert "Skipped" in report and "NOT_IN_ATLAS" in report


@needs_siblings
def test_demo_meta_records_pipeline_versions_and_bootstrap(tmp_path):
    assert b.main(["--demo", "--output", str(tmp_path)]) == 0
    res = json.loads((tmp_path / "result.json").read_text())
    assert res["case_bootstrap"] == 2000
    assert res["pipeline_skill_versions"]["rare-variant-ranker"] == "0.1.0"
    assert len(res["weights_sha256"]) == 64


@needs_siblings
def test_per_case_reasons_for_all_comparisons(tmp_path):
    assert b.main(["--demo", "--output", str(tmp_path)]) == 0
    with (tmp_path / "tables" / "per_case_ranks.csv").open() as fh:
        fields = set(next(csv.reader(fh)))
    assert {"reason_B_vs_A", "reason_D_vs_C", "reason_D_novel_vs_C_novel"} <= fields


@needs_siblings
@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("ranker-benchmark", tmp_path, float_digits=6) == snapshot({'report.md': """\
# Ranker Benchmark Report

**Cases**: 6 (SYNTHETIC DEMO) | **Decoys/case**: 9 | **Seed**: 42 | **Manifest sha256**: `093a6d0952e067f5...`  \n\
**Design**: variant-level evidence (R, C, G, I) is synthetic and identically distributed for causal and decoy candidates, so differences between arms measure gene-level context only. Cell types are mapped leave-causal-gene-out. Tie policy: mid_rank_over_exact_score_ties (shuffled candidate IDs).  \n\

| arm | top-1 | top-5 | top-10 | MRR | median rank |
|---|---|---|---|---|---|
| A | 1/6 | 3/6 | 6/6 | 0.3705 | 6.5 |
| B | 2/6 | 4/6 | 6/6 | 0.5719 | 1.75 |
| C | 3/6 | 5/6 | 6/6 | 0.5875 | 3 |
| D | 3/6 | 6/6 | 6/6 | 0.7 | 1.5 |
| C_novel | 1/6 | 3/6 | 6/6 | 0.3705 | 6.5 |
| D_novel | 2/6 | 4/6 | 6/6 | 0.5719 | 1.75 |

| comparison | improved | worse | unchanged | median rank change | Wilcoxon p | top-10 diff 95% CI |
|---|---|---|---|---|---|---|
| B_vs_A | 3 | 0 | 3 | 1.5 | 0.25 | [0.0, 0.0] |
| D_vs_C | 2 | 0 | 4 | 0 | 0.5 | [0.0, 0.0] |
| D_novel_vs_C_novel | 3 | 0 | 3 | 1.5 | 0.25 | [0.0, 0.0] |

## Cases where cell-type context did not help (B vs A)

- SYN_CASE_01 (SYNGENE_A): rank 1.5 -> 1.5; NO_CELL_TYPE_FOUND
- SYN_CASE_05 (SYNGENE_H): rank 1.0 -> 1.0; UNCHANGED
- SYN_CASE_06 (SYNGENE_I): rank 9.0 -> 9.0; NO_CELL_TYPE_FOUND

Per-case reasons for D vs C and D_novel vs C_novel are in `tables/per_case_ranks.csv`.

## Block correlation (Spearman, all candidates)

R~C: 0.096, R~G: 0.016, R~I: -0.09, R~P: -0.07, R~T: -0.033, C~G: 0.135, C~I: -0.162, C~P: 0.14, C~T: 0.081, G~I: -0.261, G~P: -0.19, G~T: 0.085, I~P: -0.078, I~T: -0.088, P~T: 0.35

## Limitations

- Small pilot; synthetic variant-level evidence; random decoy genes are easier than real exome backgrounds.
- HPO annotations favour well-studied genes; the novel-gene arms partly correct for this for block P only.
- Thresholds are experimental defaults, frozen before this run (not tuned on these cases).

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "ranker-benchmark",
  "version": "0.1.0",
  "generated_utc": "<TIMESTAMP>",
  "demo": true,
  "manifest": "synthetic_manifest.csv",
  "manifest_sha256": "093a6d0952e067f5bab635a454d5d148c3aa0250c5c664f3038418c8e240aed7",
  "n_decoys": 9,
  "seed": 42,
  "n_boot": 1000,
  "case_bootstrap": 2000,
  "hpo_version": "synthetic-demo-2026-12-05",
  "atlas": "synthetic_single_cell_type.tsv",
  "pipeline_skill_versions": {
    "hpo-celltype-mapper": "0.1.0",
    "hpo-gene-phenotype-matcher": "0.1.0",
    "celltype-variant-weighter": "0.1.0",
    "rare-variant-ranker": "0.1.0"
  },
  "weights_sha256": "872f5419dc28757e9d6173727a307ba4864627c05d5329eaa54d0a72dc427d40",
  "tie_policy": "mid_rank_over_exact_score_ties (shuffled candidate IDs)",
  "reference_provenance": {
    "manifest": {
      "file": "synthetic_manifest.csv",
      "sha256": "093a6d0952e067f5bab635a454d5d148c3aa0250c5c664f3038418c8e240aed7"
    },
    "hpo_obo": {
      "file": "hp.obo",
      "sha256": "6f4a26513a06dfa5ab30dabb72a7f469794daa4cca4a1541b764d18e6b45be33"
    },
    "phenotype_hpoa": {
      "file": "phenotype.hpoa",
      "sha256": "3c9aa2bc91300ebb5fefc90ae971815f5ce6836ebe21503b4fe4fa9748ac9372"
    },
    "genes_to_phenotype": {
      "file": "genes_to_phenotype.txt",
      "sha256": "ff62d55842c6e69b395fba832ba4070aa986b39e9903f993d4cd0174fe7750e9"
    },
    "genes_to_disease": {
      "file": "genes_to_disease.txt",
      "sha256": "503c01cfcbf29e0ab4bcca97efdce93319ebf4a6f00ba432dda3075c885c2e0c"
    },
    "specificity_source": {
      "file": "synthetic_single_cell_type.tsv",
      "sha256": "537351fb49407d93d4628d48a1fd621dc097e9efecbfb05ba5c146fcfba34c50"
    }
  },
  "skipped_causal_gene_not_in_atlas": [],
  "summary": {
    "arms": {
      "A": {
        "top1": 1,
        "top5": 3,
        "top10": 6,
        "mrr": 0.3705,
        "median_rank": 6.5,
        "n": 6
      },
      "B": {
        "top1": 2,
        "top5": 4,
        "top10": 6,
        "mrr": 0.5719,
        "median_rank": 1.75,
        "n": 6
      },
      "C": {
        "top1": 3,
        "top5": 5,
        "top10": 6,
        "mrr": 0.5875,
        "median_rank": 3.0,
        "n": 6
      },
      "D": {
        "top1": 3,
        "top5": 6,
        "top10": 6,
        "mrr": 0.7,
        "median_rank": 1.5,
        "n": 6
      },
      "C_novel": {
        "top1": 1,
        "top5": 3,
        "top10": 6,
        "mrr": 0.3705,
        "median_rank": 6.5,
        "n": 6
      },
      "D_novel": {
        "top1": 2,
        "top5": 4,
        "top10": 6,
        "mrr": 0.5719,
        "median_rank": 1.75,
        "n": 6
      }
    },
    "comparisons": {
      "B_vs_A": {
        "improved": 3,
        "worse": 0,
        "unchanged": 3,
        "median_rank_change": 1.5,
        "wilcoxon_p": 0.25,
        "top10_diff_95ci": [
          0.0,
          0.0
        ]
      },
      "D_vs_C": {
        "improved": 2,
        "worse": 0,
        "unchanged": 4,
        "median_rank_change": 0.0,
        "wilcoxon_p": 0.5,
        "top10_diff_95ci": [
          0.0,
          0.0
        ]
      },
      "D_novel_vs_C_novel": {
        "improved": 3,
        "worse": 0,
        "unchanged": 3,
        "median_rank_change": 1.5,
        "wilcoxon_p": 0.25,
        "top10_diff_95ci": [
          0.0,
          0.0
        ]
      }
    }
  },
  "block_correlation": {
    "R~C": 0.096,
    "R~G": 0.016,
    "R~I": -0.09,
    "R~P": -0.07,
    "R~T": -0.033,
    "C~G": 0.135,
    "C~I": -0.162,
    "C~P": 0.14,
    "C~T": 0.081,
    "G~I": -0.261,
    "G~P": -0.19,
    "G~T": 0.085,
    "I~P": -0.078,
    "I~T": -0.088,
    "P~T": 0.35
  },
  "cases": [
    {
      "case_id": "SYN_CASE_01",
      "causal_gene": "SYNGENE_A",
      "n_terms": 3,
      "n_candidates": 10,
      "n_terms_with_celltypes": 0,
      "causal_T_status": "NO_CELL_TYPE_CONTEXT",
      "causal_T_points": 0.0,
      "causal_T_percentile": null,
      "rank_A": 1.5,
      "tie_group_A": 2,
      "rank_B": 1.5,
      "tie_group_B": 2,
      "rank_C": 1.0,
      "tie_group_C": 1,
      "rank_D": 1.0,
      "tie_group_D": 1,
      "rank_C_novel": 1.5,
      "tie_group_C_novel": 2,
      "rank_D_novel": 1.5,
      "tie_group_D_novel": 2,
      "reason_B_vs_A": "NO_CELL_TYPE_FOUND",
      "reason_D_vs_C": "NO_CELL_TYPE_FOUND",
      "reason_D_novel_vs_C_novel": "NO_CELL_TYPE_FOUND"
    },
    {
      "case_id": "SYN_CASE_02",
      "causal_gene": "SYNGENE_B",
      "n_terms": 2,
      "n_candidates": 10,
      "n_terms_with_celltypes": 1,
      "causal_T_status": "OK",
      "causal_T_points": 2.0,
      "causal_T_percentile": 98.08,
      "rank_A": 8.5,
      "tie_group_A": 2,
      "rank_B": 2.0,
      "tie_group_B": 1,
      "rank_C": 5.0,
      "tie_group_C": 1,
      "rank_D": 2.0,
      "tie_group_D": 1,
      "rank_C_novel": 8.5,
      "tie_group_C_novel": 2,
      "rank_D_novel": 2.0,
      "tie_group_D_novel": 1,
      "reason_B_vs_A": "improved",
      "reason_D_vs_C": "improved",
      "reason_D_novel_vs_C_novel": "improved"
    },
    {
      "case_id": "SYN_CASE_03",
      "causal_gene": "SYNGENE_C",
      "n_terms": 2,
      "n_candidates": 10,
      "n_terms_with_celltypes": 1,
      "causal_T_status": "OK",
      "causal_T_points": 2.0,
      "causal_T_percentile": 99.62,
      "rank_A": 4.5,
      "tie_group_A": 4,
      "rank_B": 1.0,
      "tie_group_B": 1,
      "rank_C": 1.0,
      "tie_group_C": 1,
      "rank_D": 1.0,
      "tie_group_D": 1,
      "rank_C_novel": 4.5,
      "tie_group_C_novel": 4,
      "rank_D_novel": 1.0,
      "tie_group_D_novel": 1,
      "reason_B_vs_A": "improved",
      "reason_D_vs_C": "UNCHANGED",
      "reason_D_novel_vs_C_novel": "improved"
    },
    {
      "case_id": "SYN_CASE_04",
      "causal_gene": "SYNGENE_G",
      "n_terms": 2,
      "n_candidates": 10,
      "n_terms_with_celltypes": 1,
      "causal_T_status": "OK",
      "causal_T_points": 2.0,
      "causal_T_percentile": 99.62,
      "rank_A": 9.5,
      "tie_group_A": 2,
      "rank_B": 6.5,
      "tie_group_B": 2,
      "rank_C": 8.0,
      "tie_group_C": 1,
      "rank_D": 2.0,
      "tie_group_D": 1,
      "rank_C_novel": 9.5,
      "tie_group_C_novel": 2,
      "rank_D_novel": 6.5,
      "tie_group_D_novel": 2,
      "reason_B_vs_A": "improved",
      "reason_D_vs_C": "improved",
      "reason_D_novel_vs_C_novel": "improved"
    },
    {
      "case_id": "SYN_CASE_05",
      "causal_gene": "SYNGENE_H",
      "n_terms": 1,
      "n_candidates": 10,
      "n_terms_with_celltypes": 1,
      "causal_T_status": "OK",
      "causal_T_points": 2.0,
      "causal_T_percentile": 99.62,
      "rank_A": 1.0,
      "tie_group_A": 1,
      "rank_B": 1.0,
      "tie_group_B": 1,
      "rank_C": 1.0,
      "tie_group_C": 1,
      "rank_D": 1.0,
      "tie_group_D": 1,
      "rank_C_novel": 1.0,
      "tie_group_C_novel": 1,
      "rank_D_novel": 1.0,
      "tie_group_D_novel": 1,
      "reason_B_vs_A": "UNCHANGED",
      "reason_D_vs_C": "UNCHANGED",
      "reason_D_novel_vs_C_novel": "UNCHANGED"
    },
    {
      "case_id": "SYN_CASE_06",
      "causal_gene": "SYNGENE_I",
      "n_terms": 2,
      "n_candidates": 10,
      "n_terms_with_celltypes": 0,
      "causal_T_status": "NO_CELL_TYPE_CONTEXT",
      "causal_T_points": 0.0,
      "causal_T_percentile": null,
      "rank_A": 9.0,
      "tie_group_A": 1,
      "rank_B": 9.0,
      "tie_group_B": 1,
      "rank_C": 5.0,
      "tie_group_C": 1,
      "rank_D": 5.0,
      "tie_group_D": 1,
      "rank_C_novel": 9.0,
      "tie_group_C_novel": 1,
      "rank_D_novel": 9.0,
      "tie_group_D_novel": 1,
      "reason_B_vs_A": "NO_CELL_TYPE_FOUND",
      "reason_D_vs_C": "NO_CELL_TYPE_FOUND",
      "reason_D_novel_vs_C_novel": "NO_CELL_TYPE_FOUND"
    }
  ],
  "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
}\
""", 'tables/block_correlation.csv': """\
pair,spearman_rho
R~C,0.096
R~G,0.016
R~I,-0.09
R~P,-0.07
R~T,-0.033
C~G,0.135
C~I,-0.162
C~P,0.14
C~T,0.081
G~I,-0.261
G~P,-0.19
G~T,0.085
I~P,-0.078
I~T,-0.088
P~T,0.35
""", 'tables/per_case_ranks.csv': """\
case_id,causal_gene,n_terms,n_terms_with_celltypes,causal_T_status,causal_T_points,causal_T_percentile,rank_A,rank_B,rank_C,rank_D,rank_C_novel,rank_D_novel,tie_group_A,tie_group_B,tie_group_C,tie_group_D,tie_group_C_novel,tie_group_D_novel,reason_B_vs_A,reason_D_vs_C,reason_D_novel_vs_C_novel
SYN_CASE_01,SYNGENE_A,3,0,NO_CELL_TYPE_CONTEXT,0.0,,1.5,1.5,1.0,1.0,1.5,1.5,2,2,1,1,2,2,NO_CELL_TYPE_FOUND,NO_CELL_TYPE_FOUND,NO_CELL_TYPE_FOUND
SYN_CASE_02,SYNGENE_B,2,1,OK,2.0,98.08,8.5,2.0,5.0,2.0,8.5,2.0,2,1,1,1,2,1,improved,improved,improved
SYN_CASE_03,SYNGENE_C,2,1,OK,2.0,99.62,4.5,1.0,1.0,1.0,4.5,1.0,4,1,1,1,4,1,improved,UNCHANGED,improved
SYN_CASE_04,SYNGENE_G,2,1,OK,2.0,99.62,9.5,6.5,8.0,2.0,9.5,6.5,2,2,1,1,2,2,improved,improved,improved
SYN_CASE_05,SYNGENE_H,1,1,OK,2.0,99.62,1.0,1.0,1.0,1.0,1.0,1.0,1,1,1,1,1,1,UNCHANGED,UNCHANGED,UNCHANGED
SYN_CASE_06,SYNGENE_I,2,0,NO_CELL_TYPE_CONTEXT,0.0,,9.0,9.0,5.0,5.0,9.0,9.0,1,1,1,1,1,1,NO_CELL_TYPE_FOUND,NO_CELL_TYPE_FOUND,NO_CELL_TYPE_FOUND
""", 'tables/summary_metrics.csv': """\
arm,n,top1,top5,top10,mrr,median_rank
A,6,1,3,6,0.3705,6.5
B,6,2,4,6,0.5719,1.75
C,6,3,5,6,0.5875,3.0
D,6,3,6,6,0.7,1.5
C_novel,6,1,3,6,0.3705,6.5
D_novel,6,2,4,6,0.5719,1.75

comparison,improved,worse,unchanged,median_rank_change,wilcoxon_p,top10_diff_95ci
B_vs_A,3,0,3,1.5,0.25,"[0.0, 0.0]"
D_vs_C,2,0,4,0.0,0.5,"[0.0, 0.0]"
D_novel_vs_C_novel,3,0,3,1.5,0.25,"[0.0, 0.0]"
"""})
