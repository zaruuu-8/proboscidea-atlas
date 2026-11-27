"""Render report figures (PNG + SVG) from the latest run bundle. Every value comes from the bundle."""

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
OUT = ROOT / "reports" / "figures"

COLORS = {"mammoth": "#A8741F", "asian": "#4A6987", "african": "#6B5697", "outgroup": "#857D70", "distant_outgroup": "#9A8F80"}
INK, RULE, FOREST = "#24272C", "#D8D5CA", "#1F4D3A"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": INK, "axes.labelcolor": INK,
                     "xtick.color": INK, "ytick.color": INK, "svg.hashsalt": "proboscidea", "svg.fonttype": "none"})


def load():
    index = json.loads((ROOT / "artifacts" / "manifest.json").read_text())
    run = ROOT / "artifacts" / index["path"]
    return json.loads((run / "bundle" / "bundle.json").read_text())


def save(fig, name):  # noqa: ANN001
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / f"{name}.png", dpi=200, bbox_inches="tight", metadata={"Software": None})
    fig.savefig(OUT / f"{name}.svg", bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)


def tree_figure(b, key="concatenated", name="fig1_ml_tree", title="Concatenated ML tree"):  # noqa: ANN001
    t = b["trees"][key]["tree"]
    rec = {r["accession"]: r for r in b["records"]}
    leaves = []

    def lay(n, x, depth):  # noqa: ANN001
        x2 = x + (n.get("length") or 0) if depth else 0
        if not n.get("children"):
            y = len(leaves)
            leaves.append(n["name"])
            return {"x": x2, "y": y, "px": x, "n": n, "kids": []}
        kids = [lay(c, x2, depth + 1) for c in n["children"]]
        return {"x": x2, "y": sum(k["y"] for k in kids) / len(kids), "px": x, "n": n, "kids": kids}

    root = lay(t, 0, 0)
    fig, ax = plt.subplots(figsize=(6.4, 3.2))

    def draw(node, depth=0):  # noqa: ANN001
        if depth:
            ax.plot([node["px"], node["x"]], [node["y"], node["y"]], color=INK, lw=1.2)
        if node["kids"]:
            ys = [k["y"] for k in node["kids"]]
            ax.plot([node["x"], node["x"]], [min(ys), max(ys)], color=INK, lw=1.2)
            s = node["n"].get("support") or {}
            if depth and s.get("sh_alrt") is not None:
                ax.text(node["x"] - 0.002, node["y"] - 0.12, f"{s['sh_alrt']:g}/{s['ufboot']:g}", ha="right", va="bottom", fontsize=7.5, color=FOREST)
            for k in node["kids"]:
                draw(k, depth + 1)
        else:
            r = rec[node["n"]["name"]]
            ax.plot(node["x"], node["y"], "o", ms=4, color=COLORS[r["group"]])
            ax.text(node["x"] + 0.004, node["y"], f"{r['common_name']}  {r['accession']}", va="center", fontsize=8)

    draw(root)
    maxx = max(abs(v) for v in [root["x"]] + [k["x"] for k in root["kids"]]) or 1
    ax.set_xlim(-0.005, max(n for n in _xs(root)) * 1.6)
    ax.set_ylim(len(leaves) + 0.4, -0.8)
    ax.axis("off")
    ax.plot([0, 0.02], [len(leaves) - 0.1] * 2, color=INK, lw=1)
    ax.text(0.024, len(leaves) - 0.1, "0.02 substitutions/site", va="center", fontsize=7.5)
    ax.set_title(title, loc="left", fontsize=10, color=INK)
    del maxx
    save(fig, name)


def _xs(node):  # noqa: ANN001
    yield node["x"]
    for k in node["kids"]:
        yield from _xs(k)


def identity_figure(b):  # noqa: ANN001
    accs = [r["accession"] for r in b["records"] if r["role"] == "analysis"]
    rec = {r["accession"]: r for r in b["records"]}
    look = {}
    for r in b["identity"]:
        if r["scope"] == "concatenated" and r["level"] == "nt":
            look[(r["a"], r["b"])] = look[(r["b"], r["a"])] = r["identity"]
    mat = [[(look.get((a, x)) if a != x else None) for x in accs] for a in accs]
    vals = [v for row in mat for v in row if v is not None]
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    disp = [[(v if v is not None else float("nan")) for v in row] for row in mat]
    im = ax.imshow(disp, cmap="Greens", vmin=min(vals), vmax=max(vals))
    for i, row in enumerate(mat):
        for j, v in enumerate(row):
            if v is not None:
                ax.text(j, i, f"{v * 100:.2f}", ha="center", va="center", fontsize=7, color="white" if v > 0.99 else INK)
    labels = [f"{rec[a]['common_name'].replace('African savanna', 'African').replace('American ', '')}\n{a}" for a in accs]
    ax.set_xticks(range(len(accs)), labels, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(accs)), labels, fontsize=7)
    cb = fig.colorbar(im, ax=ax, shrink=0.8)
    cb.set_label("Nucleotide identity (identical / compared sites)")
    n = next(r for r in b["identity"] if r["scope"] == "concatenated" and r["level"] == "nt")["n_columns"]
    ax.set_title(f"Pairwise identity, 13-gene codon alignment ({n:,} columns)", loc="left", fontsize=10)
    save(fig, "fig2_identity")


def per_gene_figure(b):  # noqa: ANN001
    pairs = {"mammoth+asian": ("mammoth + Asian", COLORS["asian"]), "mammoth+african": ("mammoth + African", COLORS["african"]),
             "asian+african": ("Asian + African", COLORS["outgroup"])}
    rows = []
    for g in b["trees"]["per_gene"]:
        q = next((q for q in g["queries"] if q["query"] in pairs and q["monophyletic"]), None)
        rows.append((g["gene"], g["parsimony_informative"], q["query"] if q else None, (q or {}).get("support") or {}))
    rows.sort(key=lambda r: r[1])
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    for i, (gene, pi, pair, sup) in enumerate(rows):
        ax.barh(i, pi, color=pairs[pair][1] if pair else "#cccccc")
        ax.text(pi + 2, i, f"UFBoot {sup.get('ufboot', '–'):g}" if sup.get("ufboot") is not None else "unresolved", va="center", fontsize=7)
    ax.set_yticks(range(len(rows)), [r[0] for r in rows], fontsize=8)
    ax.set_xlabel("Parsimony-informative sites in the gene")
    ax.spines[["top", "right"]].set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for _, c in pairs.values()]
    ax.legend(handles, [f"Recovers {lab}" for lab, _ in pairs.values()], fontsize=7, frameon=False, loc="lower right")
    ax.set_title("Elephantid pairing recovered by each single-gene ML tree", loc="left", fontsize=10)
    ax.set_xlim(0, max(r[1] for r in rows) * 1.25)
    save(fig, "fig3_per_gene")


def variation_figure(b):  # noqa: ANN001
    gs = b["gene_summary"]
    fig, ax = plt.subplots(figsize=(6.4, 3.0))
    x = range(len(gs))
    syn = [g["codon_cols_synonymous"] for g in gs]
    non = [g["codon_cols_nonsynonymous"] for g in gs]
    ax.bar(x, syn, color="#8FB6A0", label="codon columns: synonymous only")
    ax.bar(x, non, bottom=syn, color=FOREST, label="codon columns: non-synonymous")
    ax.set_xticks(list(x), [g["gene"].replace("MT-", "") for g in gs], fontsize=8)
    ax.set_ylabel("Variable codon columns\n(7 records incl. mastodon)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=7, frameon=False)
    ax.set_title("Observed codon-level variation per gene", loc="left", fontsize=10)
    save(fig, "fig4_variation")


if __name__ == "__main__":
    bundle = load()
    tree_figure(bundle)
    identity_figure(bundle)
    per_gene_figure(bundle)
    variation_figure(bundle)
    print("figures written to", OUT.relative_to(ROOT))
