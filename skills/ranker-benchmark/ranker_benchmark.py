#!/usr/bin/env python3
"""Ranker Benchmark: does cell-type context move known causal genes up?

Pilot design (pre-registered): solved GA4GH Phenopacket Store cases supply real HPO
terms and the causal gene. Each case gets the causal candidate plus N decoy genes.
Variant-level evidence (R, C, G, I) is SYNTHETIC and drawn from the SAME
distribution for causal and decoy candidates, so the benchmark isolates the
contribution of gene-level context (block T: cell type; block P: phenotype match).

Arms:  A = R+C+G+I            B = A + T (leave-causal-gene-out cell-type mapping)
       C = A + P              D = A + P + T
       C_novel / D_novel      = as C / D with the causal gene's HPO annotations masked

ClawBio is a research and educational tool. It is not a medical device and does
not provide clinical diagnoses.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import random
import sys
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parent.parent
SKILLS = SKILL_DIR.parent
EXAMPLES = SKILL_DIR / "examples"
CASE_BOOTSTRAP = 2000

try:
    from clawbio.common.report import DISCLAIMER, skill_version
    from clawbio.common.reproducibility import (
        ReproCommand,
        ReproPath,
        write_checksums,
        write_environment_yml,
        write_portable_commands_sh,
    )
except ImportError:  # pragma: no cover
    DISCLAIMER = ("ClawBio is a research and educational tool. It is not a medical device and does "
                  "not provide clinical diagnoses. Consult a healthcare professional before making "
                  "any medical decisions.")
    ReproCommand = ReproPath = write_checksums = write_environment_yml = write_portable_commands_sh = skill_version = None


def _file_prov(path: Path | None) -> dict | None:
    if path is None or not path.exists():
        return None
    return {"file": path.name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


def mid_rank(ranked_rows: list[dict], score_col: str, causal_gene: str) -> tuple[float, int]:
    """Compute unbiased causal mid-rank over exact score ties (score, points_C, points_R)."""
    keys = [(s[score_col], s["points_C"], s["points_R"]) for s in ranked_rows]
    causal_row = next(s for s in ranked_rows if s["gene_symbol"] == causal_gene)
    ck = (causal_row[score_col], causal_row["points_C"], causal_row["points_R"])
    better = sum(1 for k in keys if k > ck)
    tied = sum(1 for k in keys if k == ck)
    return better + (tied + 1) / 2.0, tied


def _version() -> str:
    """Skill version from SKILL.md metadata.version (single source of truth)."""
    if skill_version is not None:
        return skill_version(__file__)
    import re as _re
    m = _re.search(r'version:\s*"([^"]+)"', (Path(__file__).resolve().parent / "SKILL.md").read_text(encoding="utf-8"))
    return m.group(1) if m else "unknown"


def _load(skill: str, module: str):
    path = SKILLS / skill / f"{module}.py"
    spec = importlib.util.spec_from_file_location(f"bench_{module}", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[f"bench_{module}"] = mod
    spec.loader.exec_module(mod)
    return mod


# --------------------------------------------------------------------- manifest from Phenopacket Store
def build_manifest(zip_path: Path, n_cases: int, seed: int, min_terms: int, out_csv: Path) -> list[dict]:
    """Deterministically select one solved single-gene case per gene."""
    by_gene: dict[str, list[dict]] = {}
    with zipfile.ZipFile(zip_path) as zf:
        for name in sorted(zf.namelist()):
            if not name.endswith(".json"):
                continue
            try:
                pp = json.loads(zf.read(name))
            except (json.JSONDecodeError, UnicodeDecodeError):
                continue
            obs = sorted({f["type"]["id"] for f in pp.get("phenotypicFeatures", []) if not f.get("excluded")})
            exc = sorted({f["type"]["id"] for f in pp.get("phenotypicFeatures", []) if f.get("excluded")})
            genes = set()
            for interp in pp.get("interpretations", []):
                for gi in (interp.get("diagnosis") or {}).get("genomicInterpretations", []):
                    vd = ((gi.get("variantInterpretation") or {}).get("variationDescriptor") or {})
                    sym = (vd.get("geneContext") or {}).get("symbol") or (gi.get("gene") or {}).get("symbol")
                    if sym:
                        genes.add(sym)
            if len(genes) == 1 and len(obs) >= min_terms:
                g = genes.pop()
                by_gene.setdefault(g, []).append({"case_id": pp.get("id", name), "causal_gene": g,
                                                  "hpo_observed": ";".join(obs), "hpo_excluded": ";".join(exc),
                                                  "source_file": name})
    rng = random.Random(seed)
    genes = sorted(by_gene)
    rng.shuffle(genes)
    rows = []
    for g in genes[:n_cases]:
        cases = sorted(by_gene[g], key=lambda r: r["case_id"])
        rows.append(cases[rng.randrange(len(cases))])
    rows.sort(key=lambda r: r["case_id"])
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["case_id", "causal_gene", "hpo_observed", "hpo_excluded", "source_file"])
        w.writeheader()
        w.writerows(rows)
    return rows


# --------------------------------------------------------------------- synthetic variant-level evidence
def synthetic_candidate(vid: str, gene: str, rng: random.Random) -> dict:
    """Identical distribution for causal and decoy candidates (variant-level evidence is uninformative)."""
    lof = rng.random() < 0.15
    absent = rng.random() < 0.5
    return {"variant_id": vid, "chrom": "chrSYN", "pos": "0", "ref": "N", "alt": "N", "gene_symbol": gene,
            "consequence": "stop_gained" if lof else "missense_variant",
            "inheritance": rng.choice(["de_novo", "de_novo", "de_novo", "inherited_het", "compound_het"]),
            "gnomad_ac": "0" if absent else str(rng.randint(1, 40)), "gnomad_an": "1614000",
            "gnomad_af": "" if absent else "", "gnomad_version": "v4.1",
            "loftee": "HC" if lof else "", "alphamissense": "" if lof else f"{rng.uniform(0.3, 1.0):.3f}",
            "spliceai_max": "", "loeuf": f"{rng.uniform(0.1, 1.2):.2f}" if lof else "",
            "mis_z": "" if lof else f"{rng.uniform(-1, 5):.2f}", "clinvar": ""}


# --------------------------------------------------------------------- benchmark core
class Bench:
    def __init__(self, hpo_dir: Path, atlas_path: Path, n_boot: int, seed: int):
        self.mapper = _load("hpo-celltype-mapper", "hpo_celltype_mapper")
        self.matcher = _load("hpo-gene-phenotype-matcher", "hpo_gene_phenotype_matcher")
        self.weighter = _load("celltype-variant-weighter", "celltype_variant_weighter")
        self.ranker = _load("rare-variant-ranker", "rare_variant_ranker")
        self.pipeline_versions = {
            "hpo-celltype-mapper": self.mapper._version(),
            "hpo-gene-phenotype-matcher": self.matcher._version(),
            "celltype-variant-weighter": self.weighter._version(),
            "rare-variant-ranker": self.ranker._version(),
        }
        obo = hpo_dir / "hp.obo"
        self.names, parents, self.replaced, self.hpo_version = self.mapper.parse_obo_mapper(obo)
        self.anc = self.mapper.Anc(parents)
        self.atlas = self.mapper.Atlas(atlas_path)
        self.watlas = self.weighter.WeighterAtlas(atlas_path)
        self.annotations: list[tuple[str, str]] = []
        with (hpo_dir / "genes_to_phenotype.txt").open(encoding="utf-8") as fh:
            for row in csv.DictReader((r for r in fh if not r.startswith("#")), delimiter="\t"):
                self.annotations.append((self.replaced.get(row["hpo_id"], row["hpo_id"]), row["gene_symbol"]))
        self.monto = self.matcher.parse_obo_matcher(obo)
        self.mann = self.matcher.load_annotations(hpo_dir / "phenotype.hpoa", hpo_dir / "genes_to_disease.txt", self.monto)
        self.sim = self.matcher.Similarity(self.monto, self.mann)
        self.n_boot, self.seed = n_boot, seed
        self.atlas_label = atlas_path.name

    def proband_terms(self, ids: list[str]) -> list[str]:
        out = set()
        for t in ids:
            t = self.replaced.get(t, t)
            if t in self.names and self.mapper.ROOT_PHENOTYPE in self.anc(t):
                out.add(t)
        return sorted(out)

    def gene_sets(self, terms: list[str]) -> dict[str, set[str]]:
        want = set(terms)
        sets: dict[str, set[str]] = {t: set() for t in terms}
        for hid, gene in self.annotations:
            for t in self.anc(hid) & want:
                sets[t].add(gene)
        return sets

    def p_population(self, terms: list[str], masked: set[str] = frozenset()) -> list[float]:
        """Genome-wide P null, excluding masked genes (leave-causal-gene-out)."""
        return [self.sim.gene_score(terms, g, set())[0]
                for g in sorted(self.mann.gene_diseases) if g not in masked]

    def run_case(self, case: dict, n_decoys: int) -> dict:
        terms = self.proband_terms(case["hpo_observed"].split(";"))
        causal = case["causal_gene"]
        rng = random.Random(f"{self.seed}:{case['case_id']}")
        pool = [g for g in self.watlas.genes if g != causal]
        decoys = rng.sample(pool, n_decoys)
        genes = [causal] + decoys
        rng.shuffle(genes)  # variant IDs must be independent of causal status
        cands = [synthetic_candidate(f"C{i:03d}", g, rng) for i, g in enumerate(genes)]
        # block T with leave-causal-gene-out mapping
        tests, status_rows, _ = self.mapper.run_mode_b(terms, self.names, self.gene_sets(terms), self.atlas, {causal},
                                                       0.05, 5, self.n_boot, 200, self.seed, {})
        celltypes: dict[str, list[str]] = {t: [] for t in terms}
        for r in tests:
            if r["status"] == "SIGNIFICANT":
                celltypes[r["hpo_id"]].append(r["cell_type"])
        wres = self.weighter.weigh(cands, celltypes, {}, self.watlas, dict(self.weighter.DEFAULTS), case["case_id"], "", "")
        t_rows = {e["variant_id"]: e for e in wres["evidence"]}
        # block P (normal and novel-gene mode; the novel null excludes the causal gene)
        population = self.p_population(terms)
        population_novel = self.p_population(terms, {causal})
        p_rows, p_rows_novel = {}, {}
        for c in cands:
            for masked, store, pop in ((set(), p_rows, population), ({causal}, p_rows_novel, population_novel)):
                score, best = self.sim.gene_score(terms, c["gene_symbol"], masked)
                pts = self.matcher.points_for(self.matcher.percentile(score, pop)) if best else 0.0
                store[c["variant_id"]] = {"variant_id": c["variant_id"], "block": "P", "points": str(pts), "status": "OK"}
        W = json.loads(json.dumps(self.ranker.WEIGHTS))
        arms = {
            "A": self.ranker.rank(cands, W, {}, {}, {}, False, "", ""),
            "B": self.ranker.rank(cands, W, t_rows, {}, {}, False, "", ""),
            "C": self.ranker.rank(cands, W, {}, p_rows, {}, True, "", ""),
            "D": self.ranker.rank(cands, W, t_rows, p_rows, {}, True, "", ""),
            "C_novel": self.ranker.rank(cands, W, {}, p_rows_novel, {}, True, "", ""),
            "D_novel": self.ranker.rank(cands, W, t_rows, p_rows_novel, {}, True, "", ""),
        }
        out = {"case_id": case["case_id"], "causal_gene": causal, "n_terms": len(terms), "n_candidates": len(cands),
               "n_terms_with_celltypes": sum(1 for v in celltypes.values() if v),
               "causal_T_status": wres["genes"][causal]["status"], "causal_T_points": wres["genes"][causal]["points_T"],
               "causal_T_percentile": wres["genes"][causal]["percentile"]}
        for arm, res in arms.items():
            key = "total_baseline" if arm in ("A", "C", "C_novel") else "total_celltype"
            mr, tied = mid_rank(res["ranked"], key, causal)
            out[f"rank_{arm}"] = mr
            out[f"tie_group_{arm}"] = tied
        out["block_scores"] = [{"R": s["points_R"], "C": s["points_C"], "G": s["points_G"], "I": s["points_I"],
                                "P": s.get("points_P", 0.0), "T": s["points_T"]} for s in arms["D"]["ranked"]]
        return out


def summarise(rows: list[dict], arms: list[str], comparisons: list[tuple[str, str]], seed: int,
              case_boot: int = CASE_BOOTSTRAP) -> dict:
    from scipy.stats import wilcoxon
    summary = {}
    for arm in arms:
        ranks = np.array([r[f"rank_{arm}"] for r in rows])
        summary[arm] = {"top1": int((ranks <= 1).sum()), "top5": int((ranks <= 5).sum()), "top10": int((ranks <= 10).sum()),
                        "mrr": round(float(np.mean(1.0 / ranks)), 4), "median_rank": float(np.median(ranks)), "n": len(rows)}
    comp = {}
    rng = np.random.default_rng(seed)
    for new, old in comparisons:
        a = np.array([r[f"rank_{old}"] for r in rows])
        b = np.array([r[f"rank_{new}"] for r in rows])
        diff = a - b
        try:
            p = float(wilcoxon(a, b).pvalue) if np.any(diff != 0) else 1.0
        except ValueError:
            p = 1.0
        boots = []
        for _ in range(case_boot):
            idx = rng.integers(0, len(rows), len(rows))
            boots.append(float(((b[idx] <= 10).mean() - (a[idx] <= 10).mean())))
        comp[f"{new}_vs_{old}"] = {"improved": int((diff > 0).sum()), "worse": int((diff < 0).sum()),
                                   "unchanged": int((diff == 0).sum()), "median_rank_change": float(np.median(diff)),
                                   "wilcoxon_p": round(p, 4),
                                   "top10_diff_95ci": [round(float(np.percentile(boots, 2.5)), 3), round(float(np.percentile(boots, 97.5)), 3)]}
    return {"arms": summary, "comparisons": comp}


def block_correlation(rows: list[dict]) -> dict:
    from scipy.stats import spearmanr
    blocks = ["R", "C", "G", "I", "P", "T"]
    data = np.array([[b[k] for k in blocks] for r in rows for b in r["block_scores"]], dtype=float)
    out = {}
    for i, x in enumerate(blocks):
        for j, y in enumerate(blocks):
            if j <= i:
                continue
            if np.std(data[:, i]) == 0 or np.std(data[:, j]) == 0:
                rho = float("nan")
            else:
                rho = float(spearmanr(data[:, i], data[:, j]).statistic)
            out[f"{x}~{y}"] = None if np.isnan(rho) else round(rho, 3)
    return out


def reason(r: dict, new: str, old: str) -> str:
    d = r[f"rank_{old}"] - r[f"rank_{new}"]
    if d > 0:
        return "improved"
    if r["n_terms_with_celltypes"] == 0:
        return "NO_CELL_TYPE_FOUND"
    if r["causal_T_status"] == "GENE_NOT_IN_ATLAS":
        return "GENE_NOT_IN_ATLAS"
    if r["causal_T_status"] == "CONCENTRATED_UNRELATED":
        return "CONCENTRATED_UNRELATED"
    if r["causal_T_points"] == 0:
        return "LOW_SPECIFICITY_TO_PHENOTYPE_CELL_TYPES"
    return "DECOYS_ALSO_UP" if d < 0 else "UNCHANGED"


# --------------------------------------------------------------------- outputs
def write_outputs(out: Path, rows: list[dict], summ: dict, corr: dict, meta: dict, repro_args: list, demo: bool) -> None:
    tables, figs = out / "tables", out / "figures"
    tables.mkdir(parents=True, exist_ok=True)
    figs.mkdir(parents=True, exist_ok=True)
    arms = list(summ["arms"])
    cols = (["case_id", "causal_gene", "n_terms", "n_terms_with_celltypes", "causal_T_status", "causal_T_points",
             "causal_T_percentile"]
            + [f"rank_{a}" for a in arms]
            + [f"tie_group_{a}" for a in arms]
            + ["reason_B_vs_A", "reason_D_vs_C", "reason_D_novel_vs_C_novel"])
    for r in rows:
        for new, old in (("B", "A"), ("D", "C"), ("D_novel", "C_novel")):
            r[f"reason_{new}_vs_{old}"] = reason(r, new, old)
    files = [tables / "per_case_ranks.csv", tables / "summary_metrics.csv", tables / "block_correlation.csv"]
    with files[0].open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    with files[1].open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["arm", "n", "top1", "top5", "top10", "mrr", "median_rank"])
        for a, s in summ["arms"].items():
            w.writerow([a, s["n"], s["top1"], s["top5"], s["top10"], s["mrr"], s["median_rank"]])
        w.writerow([])
        w.writerow(["comparison", "improved", "worse", "unchanged", "median_rank_change", "wilcoxon_p", "top10_diff_95ci"])
        for k, c in summ["comparisons"].items():
            w.writerow([k, c["improved"], c["worse"], c["unchanged"], c["median_rank_change"], c["wilcoxon_p"], c["top10_diff_95ci"]])
    with files[2].open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["pair", "spearman_rho"])
        for k, v in corr.items():
            w.writerow([k, "" if v is None else v])
    files += _figures(figs, rows, summ, corr)
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    result = {"skill": "ranker-benchmark", "version": _version(), "generated_utc": ts, "demo": demo, **meta,
              "summary": summ, "block_correlation": corr, "cases": rows, "disclaimer": DISCLAIMER}
    for r in result["cases"]:
        r.pop("block_scores", None)
    (out / "result.json").write_text(json.dumps(result, indent=2, default=str), encoding="utf-8")
    skipped = meta.get("skipped_causal_gene_not_in_atlas") or []
    lines = ["# Ranker Benchmark Report", "",
             f"**Cases**: {len(rows)}{' (SYNTHETIC DEMO)' if demo else ''} | **Decoys/case**: {meta['n_decoys']} | "
             f"**Seed**: {meta['seed']} | **Manifest sha256**: `{meta['manifest_sha256'][:16]}...`  ",
             f"**Design**: variant-level evidence (R, C, G, I) is synthetic and identically distributed for causal and decoy "
             f"candidates, so differences between arms measure gene-level context only. Cell types are mapped "
             f"leave-causal-gene-out. Tie policy: {meta['tie_policy']}.  "]
    if skipped:
        lines.append(f"**Skipped (causal gene not in atlas)**: {', '.join(skipped)}  ")
    lines += ["",
             "| arm | top-1 | top-5 | top-10 | MRR | median rank |", "|---|---|---|---|---|---|"]
    for a, s in summ["arms"].items():
        lines.append(f"| {a} | {s['top1']}/{s['n']} | {s['top5']}/{s['n']} | {s['top10']}/{s['n']} | {s['mrr']} | {s['median_rank']:g} |")
    lines += ["", "| comparison | improved | worse | unchanged | median rank change | Wilcoxon p | top-10 diff 95% CI |",
              "|---|---|---|---|---|---|---|"]
    for k, c in summ["comparisons"].items():
        lines.append(f"| {k} | {c['improved']} | {c['worse']} | {c['unchanged']} | {c['median_rank_change']:g} | "
                     f"{c['wilcoxon_p']} | {c['top10_diff_95ci']} |")
    lines += ["", "## Cases where cell-type context did not help (B vs A)", ""]
    bad = [r for r in rows if r["reason_B_vs_A"] != "improved"]
    lines += [f"- {r['case_id']} ({r['causal_gene']}): rank {r['rank_A']} -> {r['rank_B']}; {r['reason_B_vs_A']}" for r in bad] or ["- none"]
    lines += ["", "Per-case reasons for D vs C and D_novel vs C_novel are in `tables/per_case_ranks.csv`."]
    lines += ["", "## Block correlation (Spearman, all candidates)", "",
              ", ".join(f"{k}: {v}" for k, v in corr.items() if v is not None), "",
              "## Limitations", "",
              "- Small pilot; synthetic variant-level evidence; random decoy genes are easier than real exome backgrounds.",
              "- HPO annotations favour well-studied genes; the novel-gene arms partly correct for this for block P only.",
              "- Thresholds are experimental defaults, frozen before this run (not tuned on these cases).", "",
              f"*{DISCLAIMER}*", ""]
    (out / "report.md").write_text("\n".join(lines), encoding="utf-8")
    files += [out / "result.json", out / "report.md"]
    (out / "reproducibility").mkdir(exist_ok=True)
    if write_portable_commands_sh is not None:
        commands = write_portable_commands_sh(
            out,
            ReproCommand(
                script_path=Path("skills/ranker-benchmark/ranker_benchmark.py"),
                args=repro_args,
                comment="Replay this ClawBio ranker-benchmark run",
            ),
            repo_root=REPO_ROOT,
        )
        environment = write_environment_yml(out, "clawbio-ranker-benchmark", ["numpy>=1.26", "scipy>=1.11", "matplotlib>=3.8"])
        write_checksums([*files, commands, environment], out, anchor=out)


def _figures(figs: Path, rows: list[dict], summ: dict, corr: dict) -> list[Path]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    paths = []
    fig, ax = plt.subplots(figsize=(4.5, 4.5))
    a = [r["rank_A"] for r in rows]
    b = [r["rank_B"] for r in rows]
    ax.scatter(a, b, s=18)
    lim = max(a + b) + 1
    ax.plot([0, lim], [0, lim], "k--", lw=0.8)
    ax.set_xlabel("causal rank, baseline (A)")
    ax.set_ylabel("causal rank, + cell type (B)")
    ax.set_title("Below the line = moved up")
    fig.tight_layout()
    p = figs / "rank_change.png"
    fig.savefig(p, dpi=150)
    plt.close(fig)
    paths.append(p)
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ks = list(range(1, 21))
    for arm in summ["arms"]:
        ranks = np.array([r[f"rank_{arm}"] for r in rows])
        ax.plot(ks, [(ranks <= k).mean() for k in ks], label=arm)
    ax.set_xlabel("k")
    ax.set_ylabel("top-k recall")
    ax.legend(fontsize=7)
    fig.tight_layout()
    p = figs / "topk_recall.png"
    fig.savefig(p, dpi=150)
    plt.close(fig)
    paths.append(p)
    blocks = ["R", "C", "G", "I", "P", "T"]
    m = np.eye(len(blocks))
    for k, v in corr.items():
        x, y = k.split("~")
        i, j = blocks.index(x), blocks.index(y)
        m[i, j] = m[j, i] = np.nan if v is None else v
    fig, ax = plt.subplots(figsize=(4, 3.5))
    im = ax.imshow(m, vmin=-1, vmax=1, cmap="coolwarm")
    ax.set_xticks(range(6), blocks)
    ax.set_yticks(range(6), blocks)
    fig.colorbar(im, ax=ax, label="Spearman rho")
    ax.set_title("Block correlation")
    fig.tight_layout()
    p = figs / "block_correlation_heatmap.png"
    fig.savefig(p, dpi=150)
    plt.close(fig)
    paths.append(p)
    return paths


# --------------------------------------------------------------------- CLI
def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    p = argparse.ArgumentParser(description="Benchmark cell-type-aware ranking (ClawBio).")
    p.add_argument("--input", type=Path, help="Manifest CSV: case_id, causal_gene, hpo_observed, hpo_excluded")
    p.add_argument("--build-manifest", type=Path, help="Phenopacket Store zip -> write manifest to --input path and stop")
    p.add_argument("--n-cases", type=int, default=30)
    p.add_argument("--min-terms", type=int, default=3)
    p.add_argument("--hpo-dir", type=Path, help="Directory with hp.obo, phenotype.hpoa, genes_to_phenotype.txt, genes_to_disease.txt")
    p.add_argument("--specificity-source", type=Path)
    p.add_argument("--decoys", type=int, default=49)
    p.add_argument("--n-boot", type=int, default=2000)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--demo", action="store_true")
    a = p.parse_args(argv)
    if a.build_manifest:
        rows = build_manifest(a.build_manifest, a.n_cases, a.seed, a.min_terms, a.input)
        digest = hashlib.sha256(a.input.read_bytes()).hexdigest()
        print(f"manifest: {len(rows)} cases -> {a.input} (sha256 {digest})")
        return 0
    if a.demo:
        a.input, a.hpo_dir = EXAMPLES / "synthetic_manifest.csv", EXAMPLES
        a.specificity_source, a.decoys, a.n_boot = EXAMPLES / "synthetic_single_cell_type.tsv", 9, 1000
    if not (a.input and a.hpo_dir and a.specificity_source):
        p.error("need --input, --hpo-dir and --specificity-source (or --demo)")
    hpo_dir = a.hpo_dir
    if a.demo:  # synthetic fixture file names
        tmp = a.output / "_synthetic_hpo"
        tmp.mkdir(parents=True, exist_ok=True)
        for src, dst in (("synthetic_hp.obo", "hp.obo"), ("synthetic_phenotype.hpoa", "phenotype.hpoa"),
                         ("synthetic_genes_to_phenotype.txt", "genes_to_phenotype.txt"),
                         ("synthetic_genes_to_disease.txt", "genes_to_disease.txt")):
            (tmp / dst).write_bytes((EXAMPLES / src).read_bytes())
        hpo_dir = tmp
    manifest_sha = hashlib.sha256(a.input.read_bytes()).hexdigest()
    with a.input.open(encoding="utf-8") as fh:
        cases = list(csv.DictReader(fh))
    bench = Bench(hpo_dir, a.specificity_source, a.n_boot, a.seed)
    rows = []
    for case in cases:
        if case["causal_gene"] not in bench.watlas.index:
            rows.append(None)
            continue
        rows.append(bench.run_case(case, a.decoys))
    skipped = [f"{c['case_id']} ({c['causal_gene']})" for c, row in zip(cases, rows) if row is None]
    rows = [r for r in rows if r is not None]
    if not rows:
        print(f"ranker-benchmark: no evaluable cases ({len(skipped)} skipped: {', '.join(skipped)})", file=sys.stderr)
        return 2
    arms = ["A", "B", "C", "D", "C_novel", "D_novel"]
    summ = summarise(rows, arms, [("B", "A"), ("D", "C"), ("D_novel", "C_novel")], a.seed)
    corr = block_correlation(rows)
    meta = {"manifest": a.input.name, "manifest_sha256": manifest_sha, "n_decoys": a.decoys, "seed": a.seed,
            "n_boot": a.n_boot, "case_bootstrap": CASE_BOOTSTRAP, "hpo_version": bench.hpo_version,
            "atlas": bench.atlas_label, "pipeline_skill_versions": bench.pipeline_versions,
            "weights_sha256": hashlib.sha256(json.dumps(bench.ranker.WEIGHTS, sort_keys=True).encode()).hexdigest(),
            "tie_policy": "mid_rank_over_exact_score_ties (shuffled candidate IDs)",
            "reference_provenance": {
                "manifest": _file_prov(a.input),
                "hpo_obo": _file_prov(hpo_dir / "hp.obo"),
                "phenotype_hpoa": _file_prov(hpo_dir / "phenotype.hpoa"),
                "genes_to_phenotype": _file_prov(hpo_dir / "genes_to_phenotype.txt"),
                "genes_to_disease": _file_prov(hpo_dir / "genes_to_disease.txt"),
                "specificity_source": _file_prov(a.specificity_source),
            },
            "skipped_causal_gene_not_in_atlas": skipped}
    if ReproPath is not None:
        if a.demo:
            repro_args = ["--demo", "--output", ReproPath(a.output, anchor="output_dir"),
                          "--decoys", str(a.decoys), "--n-boot", str(a.n_boot), "--seed", str(a.seed)]
        else:
            repro_args = ["--input", ReproPath(a.input, anchor="auto"),
                          "--hpo-dir", ReproPath(a.hpo_dir, anchor="auto"),
                          "--specificity-source", ReproPath(a.specificity_source, anchor="auto"),
                          "--decoys", str(a.decoys), "--n-boot", str(a.n_boot), "--seed", str(a.seed),
                          "--output", ReproPath(a.output, anchor="output_dir")]
    else:  # pragma: no cover
        repro_args = argv
    write_outputs(a.output, rows, summ, corr, meta, repro_args, a.demo)
    if a.demo:
        import shutil
        shutil.rmtree(a.output / "_synthetic_hpo", ignore_errors=True)
    print(f"ranker-benchmark: {len(rows)} cases evaluated ({len(skipped)} skipped) -> {a.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
