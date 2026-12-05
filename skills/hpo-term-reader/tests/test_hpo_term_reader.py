"""Tests for hpo-term-reader (synthetic fixtures; see examples/)."""
from __future__ import annotations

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
spec = importlib.util.spec_from_file_location("hpo_term_reader", SKILL_DIR / "hpo_term_reader.py")
htr = importlib.util.module_from_spec(spec)
sys.modules["hpo_term_reader"] = htr
spec.loader.exec_module(htr)

EX = SKILL_DIR / "examples"


@pytest.fixture(scope="module")
def onto():
    return htr.parse_obo(EX / "synthetic_hp.obo")


@pytest.fixture(scope="module")
def ic_counts(onto):
    return htr.gene_ic(onto, htr.load_gene_annotations(EX / "synthetic_genes_to_phenotype.txt"))


def test_obsolete_resolved_via_replaced_by(onto, ic_counts):
    """Known answer from the fixture's OBO record: HP:9000199 is_obsolete, replaced_by HP:9000101."""
    rows, rej = htr.read_terms([("HP:9000199", "observed")], onto, *ic_counts)
    assert not rej
    assert rows[0]["hpo_id"] == "HP:9000101" and rows[0]["input_id"] == "HP:9000199"


def test_real_structural_category_ids(onto):
    """Source: HPO hp.obo, HP:0003593 'Infantile onset' is under Onset (HP:0003674)."""
    assert htr.category(onto, "HP:0003593") == "onset"
    assert htr.category(onto, "HP:0000006") == "inheritance"
    assert htr.category(onto, "HP:9000102") == "phenotypic_abnormality"


def test_malformed_and_unknown_rejected(onto, ic_counts):
    rows, rej = htr.read_terms([("HP:12", "observed"), ("HP:9999999", "observed")], onto, *ic_counts)
    assert rows == [] and len(rej) == 2


def test_redundant_ancestor_flagged(onto, ic_counts):
    rows, _ = htr.read_terms([("HP:9000101", "observed"), ("HP:9000102", "observed")], onto, *ic_counts)
    by = {r["hpo_id"]: r for r in rows}
    assert by["HP:9000101"]["redundant_with"] == "HP:9000102"
    assert by["HP:9000102"]["redundant_with"] == ""


def test_ic_monotone_down_the_hierarchy(onto, ic_counts):
    """Property: a child term never has lower IC than its parent (true-path propagation)."""
    ic, _ = ic_counts
    for t in onto.terms.values():
        for p in t.parents:
            if ic.get(t.id) is not None and ic.get(p) is not None:
                assert ic[t.id] >= ic[p] - 1e-12


def test_zero_annotation_ic_is_none_not_inf(onto, ic_counts):
    ic, counts = ic_counts
    zero = [t for t in onto.terms if counts.get(t, 0) == 0]
    assert zero and all(ic[t] is None for t in zero)


def test_output_independent_of_input_order(onto, ic_counts):
    """Property: shuffling the input never changes the normalised table."""
    raw = htr.parse_input(EX / "synthetic_proband_hpo.txt")
    base, _ = htr.read_terms(raw, onto, *ic_counts)
    rng = random.Random(7)
    for _ in range(20):
        shuffled = raw[:]
        rng.shuffle(shuffled)
        assert htr.read_terms(shuffled, onto, *ic_counts)[0] == base


def test_demo_end_to_end(tmp_path):
    assert htr.main(["--demo", "--output", str(tmp_path)]) == 0
    for f in ["report.md", "result.json", "tables/hpo_terms.csv",
              "reproducibility/commands.sh", "reproducibility/environment.yml",
              "reproducibility/checksums.sha256"]:
        assert (tmp_path / f).exists(), f
    res = json.loads((tmp_path / "result.json").read_text())
    assert res["summary"]["observed_phenotypic_abnormalities"] == 3  # 9000101 (via obsolete 9000199), 9000102, 9000103
    assert res["summary"]["excluded"] == 1
    assert "It is not a medical device" in (tmp_path / "report.md").read_text()
    assert str(tmp_path) not in (tmp_path / "report.md").read_text()
    assert res["reference_provenance"]["hpo_obo"]["sha256"]
    cmds = (tmp_path / "reproducibility" / "commands.sh").read_text()
    assert "$OUTPUT_DIR" in cmds and "/home/" not in cmds


@given(text=st.text(min_size=0, max_size=25))
@settings(deadline=None)
def test_arbitrary_strings_never_accepted_unless_valid_hpo(text, onto, ic_counts):
    """Property (Hypothesis): malformed/arbitrary strings never enter accepted terms."""
    rows, rej = htr.read_terms([(text, "observed")], onto, *ic_counts)
    if not htr.HPO_ID.match(text):
        assert rows == [] and len(rej) == 1


@pytest.mark.demo_snapshot
def test_demo_output_matches_snapshot(tmp_path):
    assert demo_runner.demo_outputs("hpo-term-reader", tmp_path, float_digits=6) == snapshot({'report.md': """\
# HPO Term Reader Report

**Input**: synthetic_proband_hpo.txt (SYNTHETIC DEMO)  \n\
**HPO release**: synthetic-demo-2026-12-05  \n\
**Generated**: <TIMESTAMP>

| hpo_id | label | status | category | IC | note |
|---|---|---|---|---|---|
| HP:9000201 | SYNTHETIC cardiomyopathy | excluded | phenotypic_abnormality | 1.589 |  |
| HP:0003593 | Infantile onset | observed | onset | n/a | metadata, not used for cell-type mapping |
| HP:9000101 | SYNTHETIC seizure | observed | phenotypic_abnormality | 1.407 | replaces HP:9000199; ancestor of HP:9000102 |
| HP:9000102 | SYNTHETIC focal seizure | observed | phenotypic_abnormality | 3.199 |  |
| HP:9000103 | SYNTHETIC developmental delay | observed | phenotypic_abnormality | 1.589 |  |

## Summary

3 observed phenotypic abnormalities accepted; 1 excluded; 1 obsolete/alt IDs replaced; 0 rejected.

*ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions.*
""", 'result.json': """\
{
  "skill": "hpo-term-reader",
  "version": "0.1.0",
  "generated_utc": "<TIMESTAMP>",
  "demo": true,
  "input": "synthetic_proband_hpo.txt",
  "hpo_version": "synthetic-demo-2026-12-05",
  "reference_provenance": {
    "input": {
      "file": "synthetic_proband_hpo.txt",
      "sha256": "c4fc00e776b86925c6c22fca6a738233731dfa3c6a648b038ba2e562c16666ad"
    },
    "hpo_obo": {
      "file": "synthetic_hp.obo",
      "sha256": "6f4a26513a06dfa5ab30dabb72a7f469794daa4cca4a1541b764d18e6b45be33"
    },
    "gene_annotations": {
      "file": "synthetic_genes_to_phenotype.txt",
      "sha256": "ff62d55842c6e69b395fba832ba4070aa986b39e9903f993d4cd0174fe7750e9"
    }
  },
  "summary": {
    "accepted": 5,
    "observed_phenotypic_abnormalities": 3,
    "excluded": 1,
    "replaced_obsolete_or_alt": 1,
    "rejected": 0
  },
  "terms": [
    {
      "hpo_id": "HP:9000201",
      "label": "SYNTHETIC cardiomyopathy",
      "status": "excluded",
      "category": "phenotypic_abnormality",
      "is_obsolete": false,
      "replaced_by": "",
      "input_id": "HP:9000201",
      "redundant_with": "",
      "n_annotated_genes": 10,
      "ic": 1.58923,
      "source_version": "synthetic-demo-2026-12-05"
    },
    {
      "hpo_id": "HP:0003593",
      "label": "Infantile onset",
      "status": "observed",
      "category": "onset",
      "is_obsolete": false,
      "replaced_by": "",
      "input_id": "HP:0003593",
      "redundant_with": "",
      "n_annotated_genes": 0,
      "ic": null,
      "source_version": "synthetic-demo-2026-12-05"
    },
    {
      "hpo_id": "HP:9000101",
      "label": "SYNTHETIC seizure",
      "status": "observed",
      "category": "phenotypic_abnormality",
      "is_obsolete": true,
      "replaced_by": "HP:9000101",
      "input_id": "HP:9000199",
      "redundant_with": "HP:9000102",
      "n_annotated_genes": 12,
      "ic": 1.40691,
      "source_version": "synthetic-demo-2026-12-05"
    },
    {
      "hpo_id": "HP:9000102",
      "label": "SYNTHETIC focal seizure",
      "status": "observed",
      "category": "phenotypic_abnormality",
      "is_obsolete": false,
      "replaced_by": "",
      "input_id": "HP:9000102",
      "redundant_with": "",
      "n_annotated_genes": 2,
      "ic": 3.19867,
      "source_version": "synthetic-demo-2026-12-05"
    },
    {
      "hpo_id": "HP:9000103",
      "label": "SYNTHETIC developmental delay",
      "status": "observed",
      "category": "phenotypic_abnormality",
      "is_obsolete": false,
      "replaced_by": "",
      "input_id": "HP:9000103",
      "redundant_with": "",
      "n_annotated_genes": 10,
      "ic": 1.58923,
      "source_version": "synthetic-demo-2026-12-05"
    }
  ],
  "rejected": [],
  "disclaimer": "ClawBio is a research and educational tool. It is not a medical device and does not provide clinical diagnoses. Consult a healthcare professional before making any medical decisions."
}\
""", 'tables/hpo_terms.csv': """\
hpo_id,label,status,category,is_obsolete,replaced_by,input_id,redundant_with,n_annotated_genes,ic,source_version
HP:9000201,SYNTHETIC cardiomyopathy,excluded,phenotypic_abnormality,False,,HP:9000201,,10,1.58923,synthetic-demo-2026-12-05
HP:0003593,Infantile onset,observed,onset,False,,HP:0003593,,0,,synthetic-demo-2026-12-05
HP:9000101,SYNTHETIC seizure,observed,phenotypic_abnormality,True,HP:9000101,HP:9000199,HP:9000102,12,1.40691,synthetic-demo-2026-12-05
HP:9000102,SYNTHETIC focal seizure,observed,phenotypic_abnormality,False,,HP:9000102,,2,3.19867,synthetic-demo-2026-12-05
HP:9000103,SYNTHETIC developmental delay,observed,phenotypic_abnormality,False,,HP:9000103,,10,1.58923,synthetic-demo-2026-12-05
"""})
