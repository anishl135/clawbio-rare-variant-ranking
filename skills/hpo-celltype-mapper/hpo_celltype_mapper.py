#!/usr/bin/env python3
"""HPO Cell-Type Mapper: which cell types are associated with each proband HPO term.

Mode A (published): look up the proband's terms in a pre-computed phenotype x
cell-type association table and apply the FDR threshold.
Mode B (bootstrap): EWCE-style enrichment. For each term, the mean expression
specificity of its (propagated) gene set in each cell type is compared with
expression-level-matched random gene sets (bootstrap for small sets, a
finite-population-corrected normal approximation for large sets), followed by
Benjamini-Hochberg FDR across all term x cell-type tests of the proband.

"No cell type found" is reported explicitly and is a valid answer.

ClawBio is a research and educational tool. It is not a medical device and does
not provide clinical diagnoses.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

SKILL_DIR = Path(__file__).resolve().parent
REPO_ROOT = SKILL_DIR.parent.parent
EXAMPLES = SKILL_DIR / "examples"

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


def _version() -> str:
    """Skill version from SKILL.md metadata.version (single source of truth)."""
    if skill_version is not None:
        return skill_version(__file__)
    import re as _re
    m = _re.search(r'version:\s*"([^"]+)"', (Path(__file__).resolve().parent / "SKILL.md").read_text(encoding="utf-8"))
    return m.group(1) if m else "unknown"

ROOT_PHENOTYPE = "HP:0000118"
HPO_ID = re.compile(r"^HP:\d{7}$")
OUT_COLS = ["hpo_id", "hpo_label", "cell_type", "cl_id", "atlas", "n_genes_in_set", "fold_enrichment",
            "p_value", "q_value", "method", "excluded_genes", "status"]


# --------------------------------------------------------------------- ontology (minimal)
def parse_obo_mapper(path: Path) -> tuple[dict[str, str], dict[str, list[str]], dict[str, str], str]:
    names: dict[str, str] = {}
    parents: dict[str, list[str]] = {}
    replaced: dict[str, str] = {}
    version, cur, in_term = "unknown", None, False
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if line.startswith("data-version:") and version == "unknown":
            version = line.split(":", 1)[1].strip()
        if line.startswith("["):
            in_term, cur = line == "[Term]", None
            continue
        if not in_term or ":" not in line:
            continue
        key, val = line.split(":", 1)
        val = val.split(" ! ")[0].strip()
        if key == "id":
            cur = val
            names[cur], parents[cur] = "", []
        elif cur is None:
            continue
        elif key == "name":
            names[cur] = val
        elif key == "is_a":
            parents[cur].append(val.split()[0])
        elif key == "replaced_by":
            replaced[cur] = val.split()[0]
        elif key == "alt_id":
            replaced[val.split()[0]] = cur
    return names, parents, replaced, version


class Anc:
    def __init__(self, parents: dict[str, list[str]]):
        self.parents, self.cache = parents, {}

    def __call__(self, t: str) -> frozenset[str]:
        if t not in self.cache:
            seen, stack = set(), [t]
            while stack:
                x = stack.pop()
                if x not in seen:
                    seen.add(x)
                    stack.extend(self.parents.get(x, []))
            self.cache[t] = frozenset(seen)
        return self.cache[t]


def load_proband_terms(path: Path, names: dict, replaced: dict, anc: Anc) -> list[str]:
    raw: list[tuple[str, str, str]] = []  # (id, status, category)
    if path.suffix.lower() == ".csv":
        with path.open(encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                raw.append((row["hpo_id"].strip(), (row.get("status") or "observed").strip(),
                            (row.get("category") or "").strip()))
    else:
        for line in path.read_text(encoding="utf-8").splitlines():
            line = line.split("#", 1)[0].strip()
            if line:
                raw.append((line.lstrip("!").strip(), "excluded" if line.startswith("!") else "observed", ""))
    out = set()
    for tid, status, cat in raw:
        if status != "observed" or not HPO_ID.match(tid):
            continue
        tid = replaced.get(tid, tid)
        if tid not in names:
            continue
        if cat:
            if cat != "phenotypic_abnormality":
                continue
        elif ROOT_PHENOTYPE not in anc(tid):
            continue
        out.add(tid)
    return sorted(out)


def term_table_versions(path: Path) -> set[str]:
    """Return the HPO release versions recorded by hpo-term-reader, if present."""
    if path.suffix.lower() != ".csv":
        return set()
    versions: set[str] = set()
    with path.open(encoding="utf-8") as fh:
        reader = csv.DictReader(fh)
        if not reader.fieldnames or "source_version" not in reader.fieldnames:
            return set()
        for row in reader:
            value = (row.get("source_version") or "").strip()
            if value:
                versions.add(value)
    return versions


# --------------------------------------------------------------------- atlas
class Atlas:
    """Genes x cell types expression matrix -> EWCE specificity."""

    def __init__(self, path: Path, min_expr: float = 1.0):
        values: dict[str, dict[str, float]] = {}
        with path.open(encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            col = next((c for c in ("nTPM", "nCPM", "TPM", "value") if c in reader.fieldnames), None)
            if col is None:
                raise ValueError(f"no expression column (nTPM/nCPM) in {path.name}")
            for row in reader:
                sym = (row.get("Gene name") or row.get("gene_symbol") or "").strip()
                ct = (row.get("Cell type") or row.get("cell_type") or "").strip()
                if not sym or not ct:
                    continue
                try:
                    v = float(row[col])
                except ValueError:
                    continue
                d = values.setdefault(sym, {})
                d[ct] = d.get(ct, 0.0) + v  # duplicate symbols (multiple Ensembl IDs) are summed
        self.cell_types = sorted({ct for d in values.values() for ct in d})
        genes = sorted(values)
        idx = {c: i for i, c in enumerate(self.cell_types)}
        mat = np.zeros((len(genes), len(self.cell_types)))
        for gi, g in enumerate(genes):
            for ct, v in values[g].items():
                mat[gi, idx[ct]] = v
        tot = mat.sum(axis=1)
        keep = tot >= min_expr
        self.genes = [g for g, k in zip(genes, keep) if k]
        self.expr = mat[keep]
        self.spec = self.expr / self.expr.sum(axis=1, keepdims=True)
        mean_log = np.log1p(self.expr.mean(axis=1))
        edges = np.quantile(mean_log, np.linspace(0, 1, 11)[1:-1]) if len(self.genes) >= 10 else []
        self.decile = np.searchsorted(edges, mean_log, side="right") if len(edges) else np.zeros(len(self.genes), int)
        self.index = {g: i for i, g in enumerate(self.genes)}
        self.sha256 = hashlib.sha256(path.read_bytes()).hexdigest()
        self.label = path.name


# --------------------------------------------------------------------- statistics
def bh(pvals: list[float]) -> list[float]:
    """Benjamini-Hochberg adjusted p-values (monotone, capped at 1)."""
    n = len(pvals)
    if n == 0:
        return []
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [0.0] * n
    prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        prev = min(prev, pvals[i] * n / rank)
        q[i] = prev
    return q


def enrichment(atlas: Atlas, gene_idx: np.ndarray, rng: np.random.Generator, n_boot: int,
               boot_max: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, str]:
    """Return (observed, null_mean, p, method) vectors over cell types."""
    from scipy.stats import norm

    obs = atlas.spec[gene_idx].mean(axis=0)
    n = len(gene_idx)
    deciles, counts = np.unique(atlas.decile[gene_idx], return_counts=True)
    pools = {int(d): np.flatnonzero(atlas.decile == d) for d in deciles}
    null_mean = np.zeros_like(obs)
    for d, c in zip(deciles, counts):
        null_mean += (c / n) * atlas.spec[pools[int(d)]].mean(axis=0)
    if n <= boot_max:
        ge = np.zeros_like(obs)
        done, chunk = 0, max(1, min(n_boot, 2_000_000 // max(1, n * atlas.spec.shape[1])))
        while done < n_boot:
            b = min(chunk, n_boot - done)
            acc = np.zeros((b, atlas.spec.shape[1]))
            for d, c in zip(deciles, counts):
                pool = pools[int(d)]
                pick = pool[rng.integers(0, len(pool), size=(b, c))]
                acc += atlas.spec[pick].sum(axis=1)
            ge += (acc / n >= obs).sum(axis=0)
            done += b
        p = (1.0 + ge) / (n_boot + 1.0)
        return obs, null_mean, p, f"B_bootstrap(n_boot={n_boot})"
    var = np.zeros_like(obs)
    for d, c in zip(deciles, counts):
        pool = pools[int(d)]
        N = len(pool)
        fpc = (N - c) / (N - 1) if N > 1 else 0.0
        var += (c / n) ** 2 * atlas.spec[pool].var(axis=0) / c * fpc
    z = (obs - null_mean) / np.sqrt(np.maximum(var, 1e-300))
    return obs, null_mean, norm.sf(z), "B_normal_approx(stratified,FPC)"


# --------------------------------------------------------------------- Mode B
def term_gene_sets(g2p: Path, terms: list[str], anc: Anc, replaced: dict) -> dict[str, set[str]]:
    want = set(terms)
    sets: dict[str, set[str]] = {t: set() for t in terms}
    n_rows = 0
    with g2p.open(encoding="utf-8") as fh:
        reader = csv.DictReader((r for r in fh if not r.startswith("#")), delimiter="\t")
        fields = set(reader.fieldnames or [])
        missing = {"hpo_id", "gene_symbol"} - fields
        if missing:
            raise ValueError(
                f"{g2p.name} is not a genes_to_phenotype table (missing {', '.join(sorted(missing))})"
            )
        for row in reader:
            hid = (row.get("hpo_id") or "").strip()
            sym = (row.get("gene_symbol") or "").strip()
            if not hid or not sym:
                continue
            n_rows += 1
            hid = replaced.get(hid, hid)
            for t in anc(hid) & want:
                sets[t].add(sym)
    if n_rows == 0:
        raise ValueError(f"{g2p.name} has no gene-to-HPO annotations")
    return sets


def run_mode_b(terms: list[str], names: dict, gene_sets: dict[str, set[str]], atlas: Atlas, exclude: set[str],
               fdr: float, min_genes: int, n_boot: int, boot_max: int, seed: int, cl_map: dict[str, str]) -> tuple[list[dict], list[dict], dict]:
    terms = sorted(terms)
    rng = np.random.default_rng(seed)
    tests: list[dict] = []
    status_rows: list[dict] = []
    sizes: dict[str, dict] = {}
    excl = ";".join(sorted(exclude))
    for t in terms:
        genes = sorted((gene_sets.get(t, set()) - exclude) & set(atlas.index))
        sizes[t] = {"annotated": len(gene_sets.get(t, set())), "in_atlas_after_exclusion": len(genes)}
        if len(genes) < min_genes:
            status_rows.append(_status_row(t, names, "TERM_TOO_SMALL", len(genes), atlas.label, excl))
            continue
        idx = np.array([atlas.index[g] for g in genes])
        obs, null_mean, p, method = enrichment(atlas, idx, rng, n_boot, boot_max)
        for ci, ct in enumerate(atlas.cell_types):
            fold = obs[ci] / null_mean[ci] if null_mean[ci] > 0 else float("nan")
            tests.append({"hpo_id": t, "hpo_label": names.get(t, ""), "cell_type": ct,
                          "cl_id": cl_map.get(ct, "UNMAPPED"), "atlas": atlas.label, "n_genes_in_set": len(genes),
                          "fold_enrichment": round(float(fold), 4), "p_value": float(p[ci]), "method": method,
                          "excluded_genes": excl})
    for row, q in zip(tests, bh([r["p_value"] for r in tests])):
        row["q_value"] = q
        row["status"] = "SIGNIFICANT" if (q <= fdr and row["fold_enrichment"] > 1) else "NOT_SIGNIFICANT"
    for t in terms:
        if any(r["hpo_id"] == t for r in status_rows):
            continue
        if not any(r["hpo_id"] == t and r["status"] == "SIGNIFICANT" for r in tests):
            status_rows.append(_status_row(t, names, "NO_CELL_TYPE_FOUND", sizes[t]["in_atlas_after_exclusion"], atlas.label, excl))
    return tests, status_rows, sizes


def _status_row(t: str, names: dict, status: str, n: int, atlas: str, excl: str) -> dict:
    return {"hpo_id": t, "hpo_label": names.get(t, ""), "cell_type": "", "cl_id": "", "atlas": atlas,
            "n_genes_in_set": n, "fold_enrichment": "", "p_value": "", "q_value": "", "method": "",
            "excluded_genes": excl, "status": status}


# --------------------------------------------------------------------- Mode A
def _probability(value, field: str, term: str) -> float:
    try:
        x = float(value)
    except (TypeError, ValueError):
        raise ValueError(f"association table row for {term} has no numeric {field}") from None
    if not math.isfinite(x) or not 0.0 <= x <= 1.0:
        raise ValueError(f"association table row for {term} has invalid {field}={value!r}")
    return x


def run_mode_a(terms: list[str], names: dict, table: Path, fdr: float, cl_map: dict) -> tuple[list[dict], list[dict]]:
    terms = sorted(terms)
    delim = "\t" if table.suffix.lower() in {".tsv", ".txt"} else ","
    tests, status_rows = [], []
    with table.open(encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter=delim))
    present = set()
    for r in rows:
        t = (r.get("hpo_id") or "").strip()
        if t not in terms:
            continue
        present.add(t)
        q = _probability(r.get("q_value") or r.get("q"), "q_value", t)
        p = _probability(r.get("p_value") or r.get("p"), "p_value", t)
        ct = (r.get("cell_type") or r.get("CellType") or "").strip()
        tests.append({"hpo_id": t, "hpo_label": names.get(t, r.get("hpo_name", "")), "cell_type": ct,
                      "cl_id": r.get("cl_id") or cl_map.get(ct, "UNMAPPED"), "atlas": r.get("atlas") or r.get("ctd") or table.name,
                      "n_genes_in_set": r.get("n_genes", ""), "fold_enrichment": r.get("fold_enrichment") or r.get("fold_change") or "",
                      "p_value": p, "q_value": q, "method": "A_published", "excluded_genes": "",
                      "status": "SIGNIFICANT" if q <= fdr else "NOT_SIGNIFICANT"})
    for t in terms:
        if t not in present:
            status_rows.append(_status_row(t, names, "TERM_NOT_IN_TABLE", 0, table.name, ""))
        elif not any(r["hpo_id"] == t and r["status"] == "SIGNIFICANT" for r in tests):
            status_rows.append(_status_row(t, names, "NO_CELL_TYPE_FOUND", 0, table.name, ""))
    return tests, status_rows


# --------------------------------------------------------------------- outputs
def _fmt(v):
    if isinstance(v, float):
        return "" if math.isnan(v) else f"{v:.4g}"
    return v


def write_outputs(out: Path, tests: list[dict], status_rows: list[dict], terms: list[str], names: dict,
                  meta: dict, repro_args: list, demo: bool) -> None:
    tables, figs = out / "tables", out / "figures"
    tables.mkdir(parents=True, exist_ok=True)
    figs.mkdir(parents=True, exist_ok=True)
    sig = sorted([r for r in tests if r["status"] == "SIGNIFICANT"], key=lambda r: (r["hpo_id"], r["q_value"], r["cell_type"]))
    main_rows = sig + sorted(status_rows, key=lambda r: r["hpo_id"])
    files = []
    for name, rows in (("celltypes_per_phenotype.csv", main_rows), ("celltype_tests_all.csv", tests)):
        path = tables / name
        with path.open("w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=OUT_COLS, extrasaction="ignore")
            w.writeheader()
            for r in rows:
                w.writerow({k: _fmt(r.get(k, "")) for k in OUT_COLS})
        files.append(path)
    fig = figs / "hpo_celltype_heatmap.png"
    _heatmap(fig, tests, terms, names)
    files.append(fig)
    ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    summary = {t: {"significant_cell_types": [r["cell_type"] for r in sig if r["hpo_id"] == t],
                   "status": next((r["status"] for r in status_rows if r["hpo_id"] == t), "SIGNIFICANT")} for t in terms}
    result = {"skill": "hpo-celltype-mapper", "version": _version(), "generated_utc": ts, "demo": demo,
              **meta, "terms": summary, "n_tests": len(tests), "disclaimer": DISCLAIMER}
    (out / "result.json").write_text(json.dumps(result, indent=2, default=str), encoding="utf-8")
    lines = ["# HPO Cell-Type Mapper Report", "",
             f"**Mode**: {meta['mode']}{' (SYNTHETIC DEMO)' if demo else ''}  ",
             f"**Atlas / table**: {meta.get('atlas', '')}  ", f"**FDR threshold**: {meta['fdr']}  ",
             f"**Tests**: {len(tests)} term x cell-type tests (BH across all)  ", ""]
    for t in terms:
        rows = [r for r in sig if r["hpo_id"] == t]
        lines.append(f"## {t} {names.get(t, '')}")
        if rows:
            lines += ["", "| cell type | cl_id | fold | p | q |", "|---|---|---|---|---|"]
            lines += [f"| {r['cell_type']} | {r['cl_id']} | {r['fold_enrichment']} | {_fmt(r['p_value'])} | {_fmt(r['q_value'])} |"
                      for r in rows[:15]]
            if len(rows) > 15:
                lines.append(f"| ... {len(rows) - 15} more in tables/celltypes_per_phenotype.csv | | | | |")
        else:
            st = summary[t]["status"]
            lines.append(f"\n**{st}**: no cell type reached FDR <= {meta['fdr']}. This is reported as a valid negative result."
                         if st == "NO_CELL_TYPE_FOUND" else f"\n**{st}**")
        lines.append("")
    if meta.get("excluded_genes"):
        lines.append(f"Genes excluded from every term gene set (leave-gene-out): {', '.join(meta['excluded_genes'])}\n")
    lines += [f"*{DISCLAIMER}*", ""]
    (out / "report.md").write_text("\n".join(lines), encoding="utf-8")
    files += [out / "result.json", out / "report.md"]
    (out / "reproducibility").mkdir(exist_ok=True)
    if write_portable_commands_sh is not None:
        commands = write_portable_commands_sh(
            out,
            ReproCommand(
                script_path=Path("skills/hpo-celltype-mapper/hpo_celltype_mapper.py"),
                args=repro_args,
                comment="Replay this ClawBio hpo-celltype-mapper run",
            ),
            repo_root=REPO_ROOT,
        )
        environment = write_environment_yml(out, "clawbio-hpo-celltype-mapper", ["numpy>=1.26", "scipy>=1.11", "matplotlib>=3.8"])
        write_checksums([*files, commands, environment], out, anchor=out)


def _heatmap(path: Path, tests: list[dict], terms: list[str], names: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    cts = sorted({r["cell_type"] for r in tests if r.get("status") == "SIGNIFICANT"})
    if not cts:
        best = sorted(tests, key=lambda r: r["q_value"])[:10]
        cts = sorted({r["cell_type"] for r in best})
    fig, ax = plt.subplots(figsize=(max(4, 0.5 * len(cts) + 2), max(2.5, 0.5 * len(terms) + 1.5)))
    if cts and terms:
        m = np.zeros((len(terms), len(cts)))
        for r in tests:
            if r["hpo_id"] in terms and r["cell_type"] in cts:
                m[terms.index(r["hpo_id"]), cts.index(r["cell_type"])] = -math.log10(max(r["q_value"], 1e-300))
        im = ax.imshow(m, aspect="auto", cmap="viridis")
        ax.set_xticks(range(len(cts)), cts, rotation=60, ha="right", fontsize=7)
        ax.set_yticks(range(len(terms)), [f"{t} {names.get(t, '')[:30]}" for t in terms], fontsize=7)
        fig.colorbar(im, ax=ax, label="-log10(q)")
    else:
        ax.text(0.5, 0.5, "No tests run", ha="center")
    ax.set_title("HPO terms x cell types")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# --------------------------------------------------------------------- CLI
def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    p = argparse.ArgumentParser(description="Map HPO terms to cell types (ClawBio).")
    p.add_argument("--input", type=Path, help="hpo_terms.csv (hpo-term-reader) or .txt HPO list")
    p.add_argument("--hpo-obo", type=Path)
    p.add_argument("--association-table", type=Path, help="Mode A: published HPO x cell-type table")
    p.add_argument("--specificity-source", type=Path, help="Mode B: atlas long table (Gene name, Cell type, nTPM/nCPM)")
    p.add_argument("--gene-annotations", type=Path, help="Mode B: genes_to_phenotype.txt")
    p.add_argument("--cl-map", type=Path, help="Optional TSV: cell_type<TAB>cl_id")
    p.add_argument("--exclude-genes", default="", help="Comma-separated gene symbols removed from all gene sets")
    p.add_argument("--fdr", type=float, default=0.05)
    p.add_argument("--min-genes", type=int, default=5)
    p.add_argument("--min-expr", type=float, default=1.0)
    p.add_argument("--n-boot", type=int, default=10000)
    p.add_argument("--boot-max-genes", type=int, default=200, help="Bootstrap when set size <= this; else normal approx")
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--atlas-version", help="Human Protein Atlas release, e.g. v24 (recorded in result.json)")
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--demo", action="store_true")
    a = p.parse_args(argv)
    if a.demo:
        a.input, a.hpo_obo = EXAMPLES / "synthetic_proband_hpo.txt", EXAMPLES / "synthetic_hp.obo"
        a.specificity_source = EXAMPLES / "synthetic_single_cell_type.tsv"
        a.gene_annotations = EXAMPLES / "synthetic_genes_to_phenotype.txt"
        a.min_genes = 3
        a.atlas_version = a.atlas_version or "synthetic"
    if not a.input or not a.hpo_obo:
        p.error("--input and --hpo-obo are required (or --demo)")
    if a.association_table and (a.specificity_source or a.gene_annotations):
        p.error("use either --association-table (Mode A) or --specificity-source/--gene-annotations (Mode B), not both")
    atlas_version = a.atlas_version or ("synthetic" if a.demo else "unversioned")
    names, parents, replaced, version = parse_obo_mapper(a.hpo_obo)
    anc = Anc(parents)
    table_versions = term_table_versions(a.input)
    if table_versions and table_versions != {version}:
        p.error(
            f"hpo_terms.csv was produced with HPO release {sorted(table_versions)}, "
            f"but --hpo-obo is {version!r}; use the same release"
        )
    terms = load_proband_terms(a.input, names, replaced, anc)
    cl_map = {}
    if a.cl_map:
        with a.cl_map.open(encoding="utf-8") as fh:
            cl_map = {r[0]: r[1] for r in csv.reader(fh, delimiter="\t") if len(r) >= 2}
    exclude = {g.strip() for g in a.exclude_genes.split(",") if g.strip()}
    meta = {"input": a.input.name, "hpo_version": version, "fdr": a.fdr, "proband_terms": terms,
            "excluded_genes": sorted(exclude), "atlas_version": atlas_version,
            "reference_provenance": {
                "input": _file_prov(a.input),
                "hpo_obo": _file_prov(a.hpo_obo),
                "association_table": _file_prov(a.association_table),
                "specificity_source": _file_prov(a.specificity_source),
                "gene_annotations": _file_prov(a.gene_annotations),
                "cl_map": _file_prov(a.cl_map),
            }}
    g2p_prov = meta["reference_provenance"].get("gene_annotations") or {}
    g2p_sha = g2p_prov.get("sha256", "")
    meta.update({"gene_annotations_sha256": g2p_sha,
                 "gene_annotations_version": f"sha256:{g2p_sha[:12]}" if g2p_sha else "unknown"})
    try:
        if a.association_table:
            tests, status_rows = run_mode_a(terms, names, a.association_table, a.fdr, cl_map)
            meta.update({"mode": "A_published", "atlas": a.association_table.name,
                         "warning": "leave-gene-out not possible in Mode A" if exclude else ""})
        else:
            if not (a.specificity_source and a.gene_annotations):
                p.error("Mode B needs --specificity-source and --gene-annotations")
            atlas = Atlas(a.specificity_source, a.min_expr)
            sets = term_gene_sets(a.gene_annotations, terms, anc, replaced)
            tests, status_rows, sizes = run_mode_b(terms, names, sets, atlas, exclude, a.fdr, a.min_genes,
                                                   a.n_boot, a.boot_max_genes, a.seed, cl_map)
            meta.update({"mode": "B_bootstrap", "atlas": atlas.label, "atlas_sha256": atlas.sha256,
                         "atlas_genes_expressed": len(atlas.genes), "atlas_cell_types": len(atlas.cell_types),
                         "gene_set_sizes": sizes, "seed": a.seed, "n_boot": a.n_boot, "min_genes": a.min_genes,
                         "min_expr": a.min_expr, "boot_max_genes": a.boot_max_genes})
    except (OSError, ValueError) as exc:
        print(f"hpo-celltype-mapper: {exc}", file=sys.stderr)
        return 2
    if ReproPath is not None:
        if a.demo:
            repro_args = ["--demo", "--output", ReproPath(a.output, anchor="output_dir"),
                          "--fdr", str(a.fdr), "--min-genes", str(a.min_genes),
                          "--min-expr", str(a.min_expr), "--n-boot", str(a.n_boot),
                          "--boot-max-genes", str(a.boot_max_genes), "--seed", str(a.seed),
                          "--atlas-version", atlas_version]
            if a.exclude_genes:
                repro_args += ["--exclude-genes", a.exclude_genes]
            if a.cl_map:
                repro_args += ["--cl-map", ReproPath(a.cl_map, anchor="auto")]
        else:
            repro_args = ["--input", ReproPath(a.input, anchor="auto"), "--hpo-obo", ReproPath(a.hpo_obo, anchor="auto"),
                          "--atlas-version", atlas_version,
                          "--fdr", str(a.fdr), "--min-genes", str(a.min_genes), "--min-expr", str(a.min_expr),
                          "--n-boot", str(a.n_boot), "--boot-max-genes", str(a.boot_max_genes), "--seed", str(a.seed),
                          "--output", ReproPath(a.output, anchor="output_dir")]
            if a.association_table:
                repro_args += ["--association-table", ReproPath(a.association_table, anchor="auto")]
            if a.specificity_source:
                repro_args += ["--specificity-source", ReproPath(a.specificity_source, anchor="auto")]
            if a.gene_annotations:
                repro_args += ["--gene-annotations", ReproPath(a.gene_annotations, anchor="auto")]
            if a.cl_map:
                repro_args += ["--cl-map", ReproPath(a.cl_map, anchor="auto")]
            if a.exclude_genes:
                repro_args += ["--exclude-genes", a.exclude_genes]
    else:  # pragma: no cover
        repro_args = argv
    a.output.mkdir(parents=True, exist_ok=True)
    write_outputs(a.output, tests, status_rows, terms, names, meta, repro_args, a.demo)
    n_sig = sum(1 for r in tests if r["status"] == "SIGNIFICANT")
    print(f"hpo-celltype-mapper: {len(terms)} terms, {n_sig} significant term x cell-type links -> {a.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
