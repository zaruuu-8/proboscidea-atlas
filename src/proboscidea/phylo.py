"""Phylogenetic inference helpers: concatenation, IQ-TREE, NJ baseline, tree queries.

Nothing here encodes an expected topology. Monophyly questions are *queries* evaluated on
whatever tree the data produced; the answer can be yes or no.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

from .compare import pairwise

# ---------------------------------------------------------------- Newick --------------------


@dataclass
class Node:
    name: str = ""
    length: float | None = None
    label: str = ""                       # raw internal-node label (IQ-TREE: "SH-aLRT/UFBoot")
    children: list[Node] = field(default_factory=list)

    @property
    def is_leaf(self) -> bool:
        return not self.children

    def leaves(self) -> list[str]:
        if self.is_leaf:
            return [self.name]
        return [x for c in self.children for x in c.leaves()]

    def walk(self):  # noqa: ANN201
        yield self
        for c in self.children:
            yield from c.walk()


_TOKEN = re.compile(r"\s*('(?:[^']|'')*'|[(),:;]|[^(),:;']+)")


def parse_newick(text: str) -> Node:
    """Minimal, strict Newick parser (quoted labels, branch lengths, internal labels)."""
    tokens = [t for t in _TOKEN.findall(text.strip()) if t.strip()]
    pos = 0

    def peek() -> str:
        return tokens[pos] if pos < len(tokens) else ""

    def take() -> str:
        nonlocal pos
        tok = tokens[pos]
        pos += 1
        return tok

    def label(tok: str) -> str:
        tok = tok.strip()
        return tok[1:-1].replace("''", "'") if tok.startswith("'") else tok

    def subtree() -> Node:
        node = Node()
        if peek() == "(":
            take()
            node.children.append(subtree())
            while peek() == ",":
                take()
                node.children.append(subtree())
            if take() != ")":
                raise ValueError("expected ')'")
            if peek() not in {"", ",", ")", ":", ";"}:
                node.label = label(take())
        elif peek() not in {",", ")", ":", ";"}:
            node.name = label(take())
        if peek() == ":":
            take()
            node.length = float(take())
        return node

    root = subtree()
    if take() != ";":
        raise ValueError("Newick must end with ';'")
    if pos != len(tokens):
        raise ValueError("trailing tokens after ';'")
    return root


def to_newick(node: Node) -> str:
    def q(s: str) -> str:
        return f"'{s}'" if re.search(r"[\s(),:;']", s) else s

    def rec(n: Node) -> str:
        s = "(" + ",".join(rec(c) for c in n.children) + ")" + q(n.label) if n.children else q(n.name)
        if n.length is not None:
            s += f":{n.length:.10g}"
        return s

    return rec(node) + ";"


def parse_support(label: str) -> dict[str, float | None]:
    """IQ-TREE writes 'SH-aLRT/UFBoot' when both tests were requested."""
    parts = label.split("/") if label else []
    vals = [float(p) if p not in {"", "NA"} else None for p in parts]
    if len(vals) == 2:
        return {"sh_alrt": vals[0], "ufboot": vals[1]}
    if len(vals) == 1:
        return {"support": vals[0]}
    return {}


def to_json(node: Node) -> dict:
    d: dict = {"name": node.name or None, "length": node.length}
    if node.children:
        d["support"] = parse_support(node.label)
        d["children"] = [to_json(c) for c in node.children]
    return d


def clades(root: Node) -> list[frozenset[str]]:
    """Leaf sets of all internal nodes (excluding the root) of a rooted tree."""
    out = []
    for n in root.walk():
        if n is not root and n.children:
            out.append(frozenset(n.leaves()))
    return out


def splits(root: Node) -> set[frozenset[str]]:
    """Non-trivial bipartitions of the unrooted tree, each normalised to the side without the
    lexicographically smallest leaf."""
    all_leaves = frozenset(root.leaves())
    anchor = min(all_leaves)
    out = set()
    for c in clades(root):
        side = c if anchor not in c else all_leaves - c
        if 1 < len(side) < len(all_leaves) - 1:
            out.add(frozenset(side))
    return out


def robinson_foulds(a: Node, b: Node) -> dict[str, int]:
    """Unrooted RF distance on the leaves the two trees share."""
    shared = set(a.leaves()) & set(b.leaves())
    sa, sb = splits(prune(a, shared)), splits(prune(b, shared))
    return {"rf": len(sa ^ sb), "max_rf": len(sa) + len(sb), "n_shared_leaves": len(shared)}


def prune(root: Node, keep: set[str]) -> Node:
    def rec(n: Node) -> Node | None:
        if n.is_leaf:
            return Node(n.name, n.length) if n.name in keep else None
        kids = [k for k in (rec(c) for c in n.children) if k is not None]
        if not kids:
            return None
        if len(kids) == 1:
            k = kids[0]
            k.length = (k.length or 0) + (n.length or 0) if (k.length is not None or n.length is not None) else None
            return k
        return Node(n.name, n.length, n.label, kids)

    out = rec(root)
    if out is None:
        raise ValueError("no leaves kept")
    return out


def root_on_outgroup(root: Node, outgroup: set[str]) -> Node:
    """Reroot an (unrooted-style) tree so that `outgroup` is a child of the root."""
    if set(root.leaves()) == outgroup:
        raise ValueError("outgroup cannot be every leaf")
    for c in root.children:
        if set(c.leaves()) == outgroup:
            if len(root.children) == 2:
                return root  # already a bifurcating root on the outgroup edge
            # Multifurcating (unrooted-style) root: place the root on the outgroup edge,
            # splitting that edge length equally between the two sides.
            rest = [k for k in root.children if k is not c]
            half = c.length / 2 if c.length is not None else None
            return Node(children=[Node(children=rest, length=half, label=""), Node(c.name, half, c.label, c.children)])
    # Build an undirected adjacency, then re-hang from the edge above the outgroup clade.
    target = None
    for n in root.walk():
        if n is not root and set(n.leaves()) == outgroup:
            target = n
    if target is None:
        # outgroup may be the complement of a clade (it contains the old root side)
        for n in root.walk():
            if n is not root and set(root.leaves()) - set(n.leaves()) == outgroup:
                target = n
        if target is None:
            raise ValueError(f"outgroup {sorted(outgroup)} is not a clade in this tree")
    parent: dict[int, Node] = {}
    for n in root.walk():
        for c in n.children:
            parent[id(c)] = n

    def hang(node: Node, came_from: Node | None, length: float | None, label: str) -> Node:
        new = Node(node.name, length, label)
        neighbours: list[tuple[Node, float | None, str]] = []
        for c in node.children:
            if c is not came_from:
                neighbours.append((c, c.length, c.label))
        p = parent.get(id(node))
        if p is not None and p is not came_from:
            neighbours.append((p, node.length, node.label))
        for nb, ln, lab in neighbours:
            new.children.append(hang(nb, node, ln, lab))
        # an old root of degree 2 becomes a pass-through node; collapse it
        if not new.name and len(new.children) == 1 and node is root:
            only = new.children[0]
            only.length = (only.length or 0) + (length or 0)
            return only
        return new

    p = parent[id(target)]
    half = target.length / 2 if target.length is not None else None
    side_out = hang(target, p, half, target.label)
    side_in = hang(p, target, half, target.label)
    return Node(children=[side_in, side_out])


def is_monophyletic(root: Node, taxa: set[str]) -> bool:
    if len(taxa) == 1:
        return True
    return frozenset(taxa) in set(clades(root)) or set(root.leaves()) == taxa


# ---------------------------------------------------------------- IQ-TREE -------------------

IQTREE_SEED = 20261127


def iqtree_path() -> str:
    local = sorted(Path(__file__).resolve().parents[2].glob("tools/iqtree-*/bin/iqtree2"))
    path = os.environ.get("IQTREE") or (str(local[-1]) if local else None) or shutil.which("iqtree2")
    if not path:
        raise RuntimeError("IQ-TREE 2 not found: run `make tools` or set IQTREE=/path/to/iqtree2")
    return path


def iqtree_version() -> str:
    out = subprocess.run([iqtree_path(), "--version"], capture_output=True, text=True)
    return out.stdout.splitlines()[0].strip()


def write_partitions(path: Path, loci: list[dict]) -> None:
    lines = ["#nexus", "begin sets;"]
    for loc in loci:
        lines.append(f"  charset {loc['gene'].replace('-', '_')} = {loc['start']}-{loc['end']};")
    lines.append("end;")
    path.write_text("\n".join(lines) + "\n")


def run_iqtree(alignment: Path, prefix: Path, outgroup: str, partitions: Path | None = None,
               bootstrap: int = 1000) -> list[str]:
    """ModelFinder (-m MFP) + ML search, ultrafast bootstrap and SH-aLRT, fixed seed, 1 thread.

    With a partition file, ModelFinder picks a model per gene and branch lengths are linked
    across genes up to a per-partition rate multiplier (IQ-TREE's default edge-proportional model).
    IQ-TREE runs inside the output folder with relative paths, and the host line of its log is
    redacted, so no machine-specific paths or host names end up in the published artifacts.
    """
    workdir = prefix.parent
    cmd = ["iqtree2", "-s", os.path.relpath(alignment, workdir)]
    if partitions is not None:
        cmd += ["-p", os.path.relpath(partitions, workdir)]
    cmd += ["--prefix", prefix.name, "-m", "MFP", "-B", str(bootstrap), "--alrt", "1000",
            "-o", outgroup, "--seed", str(IQTREE_SEED), "-T", "1", "--redo", "--quiet"]
    subprocess.run([iqtree_path(), *cmd[1:]], check=True, capture_output=True, text=True, cwd=workdir)
    exe = iqtree_path()
    for ext in (".log", ".iqtree"):
        f = workdir / f"{prefix.name}{ext}"
        if f.exists():
            text = f.read_text().replace(exe, "iqtree2")
            text = re.sub(r"^Host:.*$", "Host:    [redacted]", text, flags=re.M)
            f.write_text(text)
    return cmd


def parse_iqtree_report(path: Path) -> dict:
    """Extract model choice, likelihood and site statistics from an IQ-TREE .iqtree report.

    Handles both report layouts: single alignment ("Input data: N sequences with S nucleotide
    sites") and partitioned ("Input data: N taxa with P partitions and S total sites").
    """
    text = path.read_text()
    info: dict = {"log_likelihood": None, "best_model_bic": None, "n_sequences": None, "n_sites": None,
                  "parsimony_informative": None, "partitions": []}
    m = re.search(r"Log-likelihood of the tree:\s*(-?[\d.]+)", text)
    if m:
        info["log_likelihood"] = float(m.group(1))
    m = re.search(r"Best-fit model according to BIC:\s*(\S+)", text)
    if m:
        info["best_model_bic"] = m.group(1)
    m = re.search(r"Input data:\s*(\d+) (?:taxa|sequences) with (\d+) partitions and (\d+) total sites", text)
    if m:
        info["n_sequences"], info["n_sites"] = int(m.group(1)), int(m.group(3))
        rows = re.findall(r"^\s*(\d+)\tDNA\t(\d+)\t(\d+)\t(\d+)\t(\d+)\t(\d+)\t(\d+)\t(\S+)$", text, re.M)
        models = dict(reversed(pair.split(":", 1)) for pair in info["best_model_bic"].split(",")) if info["best_model_bic"] else {}
        speeds = {}
        block = re.search(r"ID\s+Model\s+Speed\s+Parameters\n(.*?)\n\s*\n", text, re.S)
        if block:
            for line in block.group(1).splitlines():
                cols = line.split()
                if len(cols) >= 3 and cols[0].isdigit():
                    speeds[int(cols[0])] = float(cols[2])
        for r in rows:
            pid, name = int(r[0]), r[7]
            info["partitions"].append({"id": pid, "name": name.replace("_", "-", 1), "sites": int(r[2]),
                                       "parsimony_informative": int(r[4]), "model": models.get(name),
                                       "relative_rate": speeds.get(pid)})
        info["parsimony_informative"] = sum(p["parsimony_informative"] for p in info["partitions"]) or None
    else:
        m = re.search(r"Input data:\s*(\d+) sequences with (\d+) nucleotide sites", text)
        if m:
            info["n_sequences"], info["n_sites"] = int(m.group(1)), int(m.group(2))
        m = re.search(r"Number of parsimony informative sites:\s*(\d+)", text)
        if m:
            info["parsimony_informative"] = int(m.group(1))
    return info


# ---------------------------------------------------------------- NJ baseline ---------------

def k2p_matrix(aln: dict[str, str]) -> tuple[list[str], list[list[float]]]:
    names = list(aln)
    mat = [[0.0] * len(names) for _ in names]
    for i, a in enumerate(names):
        for j in range(i + 1, len(names)):
            d = pairwise(aln[a], aln[names[j]], "nt").k2p
            if d is None:
                raise ValueError(f"K2P undefined for {a} vs {names[j]}")
            mat[i][j] = mat[j][i] = d
    return names, mat


def neighbor_joining(names: list[str], dist: list[list[float]]) -> Node:
    """Saitou & Nei (1987) neighbor-joining. Returns an unrooted tree (trifurcating root)."""
    nodes = [Node(n) for n in names]
    d = [row[:] for row in dist]
    while len(nodes) > 3:
        n = len(nodes)
        r = [sum(row) for row in d]
        best, bi, bj = None, 0, 1
        for i in range(n):
            for j in range(i + 1, n):
                q = (n - 2) * d[i][j] - r[i] - r[j]
                if best is None or q < best - 1e-15:
                    best, bi, bj = q, i, j
        li = 0.5 * d[bi][bj] + (r[bi] - r[bj]) / (2 * (n - 2))
        lj = d[bi][bj] - li
        a, b = nodes[bi], nodes[bj]
        a.length, b.length = max(li, 0.0), max(lj, 0.0)
        new = Node(children=[a, b])
        new_d = [0.5 * (d[bi][k] + d[bj][k] - d[bi][bj]) for k in range(n)]
        keep = [k for k in range(n) if k not in (bi, bj)]
        d = [[d[x][y] for y in keep] + [new_d[x]] for x in keep] + [[new_d[y] for y in keep] + [0.0]]
        nodes = [nodes[k] for k in keep] + [new]
    a, b, c = nodes
    dab, dac, dbc = d[0][1], d[0][2], d[1][2]
    a.length = max(0.5 * (dab + dac - dbc), 0.0)
    b.length = max(0.5 * (dab + dbc - dac), 0.0)
    c.length = max(0.5 * (dac + dbc - dab), 0.0)
    return Node(children=[a, b, c])
