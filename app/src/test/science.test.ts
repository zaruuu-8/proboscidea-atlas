// Unit tests of display logic. Trees and alignments here are SYNTHETIC fixtures.
import { describe, expect, it } from "vitest";
import { capRootEdges } from "../components/TreeView";
import { heatBin } from "../views/Comparison";
import {
  angleOf, arcPath, assignLanes, layoutTree, nwkLeaves, parseNewick, parseTSV, scaleBar, siteDetail, toTSV, variableColumns,
} from "../lib/science";
import { href, parseHash } from "../lib/route";
import type { GeneBundle, TreeJson } from "../lib/types";

describe("newick", () => {
  it("parses lengths, IQ-TREE support labels and quoted names", () => {
    const t = parseNewick("((A:0.1,B:0.2)95.2/99:0.05,'C d':0.3);");
    expect(nwkLeaves(t)).toEqual(["A", "B", "C d"]);
    expect(t.children[0].label).toBe("95.2/99");
    expect(t.children[0].length).toBeCloseTo(0.05);
  });
  it("rejects malformed input", () => {
    expect(() => parseNewick("(A,B")).toThrow();
    expect(() => parseNewick("(A,B);x")).toThrow();
  });
});

const T: TreeJson = { name: null, length: null, children: [
  { name: null, length: 0.1, support: { sh_alrt: 90, ufboot: 95 }, children: [{ name: "A", length: 0.2 }, { name: "B", length: 0.3 }] },
  { name: "O", length: 0.5 },
] };

describe("tree layout", () => {
  it("places leaves by cumulative branch length", () => {
    const { nodes, maxX, nLeaves } = layoutTree(T);
    const x = Object.fromEntries(nodes.filter((n) => n.leaf).map((n) => [n.name, n.x]));
    expect(nLeaves).toBe(3);
    expect(x.A).toBeCloseTo(0.3);
    expect(x.B).toBeCloseTo(0.4);
    expect(x.O).toBeCloseTo(0.5);
    expect(maxX).toBeCloseTo(0.5);
  });
  it("cladogram aligns leaves at equal depth", () => {
    const { nodes } = layoutTree(T, true);
    const xs = new Set(nodes.filter((n) => n.leaf).map((n) => n.x));
    expect(xs.size).toBe(1);
  });
  it("shortens only root edges that dwarf the subtrees, reporting true lengths", () => {
    const long: TreeJson = { name: null, length: null, children: [{ ...T.children![0], length: 5 }, { name: "O", length: 5 }] };
    const r = capRootEdges(long, false);
    expect(r.brokenEdges).toEqual([5, 5]);
    expect(r.drawTree.children!.every((c) => (c.length ?? 0) < 1)).toBe(true);
    expect(capRootEdges(T, false).brokenEdges).toBeNull();
  });
  it("scale bar is 1, 2 or 5 x 10^k", () => {
    expect(scaleBar(0.1)).toBe(0.02);
    expect(scaleBar(3.4)).toBe(0.5);
    expect(scaleBar(0)).toBe(0);
  });
});

describe("genome map geometry", () => {
  it("position 1 is at 12 o'clock and angles increase clockwise", () => {
    expect(angleOf(1, 100)).toBeCloseTo(-Math.PI / 2);
    expect(angleOf(26, 100)).toBeCloseTo(0);
    expect(arcPath(1, 10, 100, 5, 10)).toMatch(/^M /);
  });
  it("separates overlapping features into lanes", () => {
    const lanes = assignLanes([{ start: 8366, end: 8569 }, { start: 8527, end: 9207 }, { start: 9300, end: 9400 }]);
    expect(lanes.map((l) => l.lane)).toEqual([0, 1, 0]);
  });
});

const G: GeneBundle = {
  gene: "SYN", accessions: ["x", "y", "z"],
  protein: { x: "MK-W", y: "MRAW", z: "MKAX" },
  codon: { x: "ATGAAA---TGA", y: "ATGCGAGCATGG", z: "ATGAAAGCANNN" },
  coords: { x: [[10, 11, 12], [13, 14, 15], null, [16, 17, 18]], y: [[1, 2, 3], [4, 5, 6], [7, 8, 9], [10, 11, 12]], z: [[30, 29, 28], [27, 26, 25], [24, 23, 22], [21, 20, 19]] },
  strand: { x: 1, y: 1, z: -1 }, location: {}, stop_status: {}, ambiguous_codons: {},
};

describe("alignment helpers", () => {
  it("finds variable columns ignoring gaps and ambiguity", () => {
    expect(variableColumns(G, "aa")).toEqual([1]);            // col 4: W, W, X -> X is not a state
    expect(variableColumns(G, "codon")).toEqual([1, 3]);      // col 4: TGA vs TGG differ (both Trp in table 2)
  });
  it("site details come straight from the gene bundle", () => {
    const d = siteDetail(G, 3);
    expect(d.column).toBe(4);
    const x = d.rows.find((r) => r.accession === "x")!;
    expect(x).toMatchObject({ residue: "W", codon: "TGA", residueIndex: 3, genomic: [16, 17, 18] });
    expect(d.rows.find((r) => r.accession === "z")!.strand).toBe(-1);
    expect(siteDetail(G, 2).rows[0].residueIndex).toBeNull();
  });
});

describe("export and routing", () => {
  it("TSV round-trips and strips tabs/newlines from values", () => {
    const text = toTSV(["a", "b"], [[1, "x\ty"], [null, true]]);
    expect(parseTSV(text)).toEqual([{ a: "1", b: "x y" }, { a: "", b: "true" }]);
  });
  it("hash routes carry view and parameters", () => {
    expect(href("alignment", { gene: "MT-CO1", col: 5 })).toBe("#/alignment?gene=MT-CO1&col=5");
    const r = parseHash("#/alignment?gene=MT-CO1&col=5");
    expect(r.view).toBe("alignment");
    expect(r.params.get("col")).toBe("5");
    expect(parseHash("#/nonsense").view).toBe("overview");
  });
  it("heat bins span the shown range", () => {
    expect(heatBin(0.9, 0.9, 1)).toBe(0);
    expect(heatBin(1, 0.9, 1)).toBe(4);
  });
});
