// Contract tests against the REAL published bundle in public/data (written by `make analyze`).
// They check that what the UI displays equals the downloadable TSV/FASTA/Newick artifacts.
import { readFileSync } from "node:fs";
import { createHash } from "node:crypto";
import { resolve } from "node:path";
import { describe, expect, it } from "vitest";
import { filterVariants } from "../views/Comparison";
import { nwkLeaves, parseNewick, parseTSV, siteDetail, toTSV, treeLeaves, identityLookup } from "../lib/science";
import type { Bundle, FileEntry, GeneBundle, VariantTable } from "../lib/types";

const DATA = resolve(__dirname, "../../public/data");
const read = (p: string) => readFileSync(resolve(DATA, p), "utf8");
const bundle = JSON.parse(read("bundle.json")) as Bundle;
const analysis = bundle.records.filter((r) => r.role === "analysis").map((r) => r.accession).sort();

function fasta(text: string): Record<string, string> {
  const out: Record<string, string> = {};
  let k = "";
  for (const line of text.split("\n")) {
    if (line.startsWith(">")) { k = line.slice(1).trim(); out[k] = ""; } else if (k) out[k] += line.trim();
  }
  return out;
}

describe("heatmap values and denominators equal identity_matrix.tsv", () => {
  const tsv = parseTSV(read("files/identity_matrix.tsv"));
  it("every scope/level/pair", () => {
    expect(tsv.length).toBe(bundle.identity.length);
    for (const level of ["nt", "aa"] as const) {
      for (const scope of ["concatenated", ...bundle.genes]) {
        const get = identityLookup(bundle.identity, scope, level);
        for (const t of tsv.filter((r) => r.scope === scope && r.level === level)) {
          const shown = get(t.b, t.a)!;               // lookup is symmetric, as in the heatmap
          expect(shown.n_compared).toBe(Number(t.n_compared));
          expect(shown.n_gap).toBe(Number(t.n_gap));
          expect(shown.n_ambiguous).toBe(Number(t.n_ambiguous));
          expect(shown.identity).toBeCloseTo(Number(t.identity), 6);
        }
      }
    }
  });
});

describe("trees", () => {
  it("leaf labels equal the analysis records and the downloadable Newick", () => {
    const tree = bundle.trees.concatenated;
    expect([...treeLeaves(tree.tree)].sort()).toEqual(analysis);
    expect(nwkLeaves(parseNewick(read("files/tree.nwk"))).sort()).toEqual(analysis);
    expect(read("files/tree.nwk")).toBe(tree.newick);
    expect([...treeLeaves(bundle.trees.nj.tree)].sort()).toEqual(analysis);
  });
  it("support values shown are exactly those in the Newick file (not generated)", () => {
    const labels: string[] = [];
    const walk = (n: ReturnType<typeof parseNewick>) => { if (n.label) labels.push(n.label); n.children.forEach(walk); };
    walk(parseNewick(read("files/tree.nwk")));
    const shown: string[] = [];
    const walkJ = (n: Bundle["trees"]["concatenated"]["tree"]) => {
      if (n.children?.length && n.support?.sh_alrt != null) shown.push(`${n.support.sh_alrt}/${n.support.ufboot}`);
      n.children?.forEach(walkJ);
    };
    walkJ(bundle.trees.concatenated.tree);
    expect(shown.map((s) => s.replace(/\.0(?=\/|$)/g, "")).sort()).toEqual(labels.map((s) => s.replace(/\.0(?=\/|$)/g, "")).sort());
    expect(labels.length).toBeGreaterThan(0);
  });
});

describe("alignment site details", () => {
  const coord = parseTSV(read("files/coordinate_map.tsv"));
  it.each(["MT-ND6", "MT-CO1", "MT-ND4"])("%s drawer values equal FASTA and coordinate_map.tsv", (gene) => {
    const g = JSON.parse(read(`genes/${gene}.json`)) as GeneBundle;
    const aa = fasta(read(`files/alignments/${gene}.aa.fasta`));
    const nt = fasta(read(`files/alignments/${gene}.codon.fasta`));
    const rows = coord.filter((r) => r.gene === gene);
    const ncol = g.protein[g.accessions[0]].length;
    for (const col0 of [0, Math.floor(ncol / 2), ncol - 1]) {
      const d = siteDetail(g, col0);
      for (const r of d.rows) {
        expect(r.residue).toBe(aa[r.accession][col0]);
        expect(r.codon).toBe(nt[r.accession].slice(3 * col0, 3 * col0 + 3));
        const m = rows.find((x) => x.accession === r.accession && Number(x.aln_codon_col) === col0 + 1);
        if (r.residue === "-") { expect(m).toBeUndefined(); continue; }
        expect(m).toBeDefined();
        expect(r.genomic).toEqual([Number(m!.g1), Number(m!.g2), Number(m!.g3)]);
        expect(r.residueIndex).toBe(Number(m!.residue_index));
      }
    }
  });
});

describe("variant export scope", () => {
  const table = JSON.parse(read("variants.json")) as VariantTable;
  const tsv = parseTSV(read("files/variants.tsv"));
  it("bundle variants equal variants.tsv", () => {
    expect(table.rows.length).toBe(tsv.length);
    expect(table.columns).toEqual(Object.keys(tsv[0]));
  });
  it("a filtered export contains exactly the matching TSV rows", () => {
    const f = { gene: "MT-CYB", cls: "nonsynonymous", pattern: "all", ingroup: true };
    const rows = filterVariants(table, f);
    const expected = tsv.filter((r) => r.gene === "MT-CYB" && r.codon_class === "nonsynonymous" && r.ingroup_variable === "True");
    expect(rows.length).toBe(expected.length);
    expect(rows.length).toBeGreaterThan(0);
    const exported = parseTSV(toTSV(table.columns, rows));
    expect(exported.map((r) => r.variant_id)).toEqual(expected.map((r) => r.variant_id));
  });
});

describe("published files", () => {
  it("every file in the download index exists with the listed SHA-256", () => {
    const index = JSON.parse(read("files/index.json")) as FileEntry[];
    expect(index.length).toBeGreaterThan(20);
    for (const f of index) {
      const buf = readFileSync(resolve(DATA, "files", f.path));
      expect(createHash("sha256").update(buf).digest("hex")).toBe(f.sha256);
    }
  });
  it("evidence files referenced by the pipeline map are published", () => {
    const index = new Set((JSON.parse(read("files/index.json")) as FileEntry[]).map((f) => f.path));
    for (const n of bundle.pipeline) if (!n.evidence.endsWith("/")) expect(index.has(n.evidence)).toBe(true);
  });
});
