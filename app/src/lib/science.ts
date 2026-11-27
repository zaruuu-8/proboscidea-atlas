// Pure display logic: tree layout, Newick parsing, circular geometry, alignment windows, exports.
// Kept free of React so it can be unit-tested directly.

import type { GeneBundle, IdentityRow, RecordRow, TreeJson } from "./types";

// ------------------------------------------------------------------ Newick (for verification)

export interface NwkNode { name: string; length: number | null; label: string; children: NwkNode[] }

export function parseNewick(text: string): NwkNode {
  const tokens = text.trim().match(/'(?:[^']|'')*'|[(),:;]|[^(),:;']+/g)?.map((t) => t.trim()).filter(Boolean) ?? [];
  let i = 0;
  const peek = () => tokens[i] ?? "";
  const unq = (t: string) => (t.startsWith("'") ? t.slice(1, -1).replace(/''/g, "'") : t);
  const sub = (): NwkNode => {
    const node: NwkNode = { name: "", length: null, label: "", children: [] };
    if (peek() === "(") {
      i++;
      node.children.push(sub());
      while (peek() === ",") { i++; node.children.push(sub()); }
      if (tokens[i++] !== ")") throw new Error("expected )");
      if (![",", ")", ":", ";", ""].includes(peek())) node.label = unq(tokens[i++]);
    } else if (![",", ")", ":", ";"].includes(peek())) {
      node.name = unq(tokens[i++]);
    }
    if (peek() === ":") { i++; node.length = Number(tokens[i++]); }
    return node;
  };
  const root = sub();
  if (tokens[i++] !== ";" || i !== tokens.length) throw new Error("malformed Newick");
  return root;
}

export function nwkLeaves(n: NwkNode): string[] {
  return n.children.length ? n.children.flatMap(nwkLeaves) : [n.name];
}

export function treeLeaves(n: TreeJson): string[] {
  return n.children?.length ? n.children.flatMap(treeLeaves) : [n.name ?? ""];
}

// ------------------------------------------------------------------ tree layout

export interface LaidNode {
  id: string; name: string | null; x: number; y: number; parentX: number; depth: number;
  leaf: boolean; length: number | null; support: TreeJson["support"]; leaves: string[];
  childYs: number[];
}

/** Phylogram layout: x = cumulative branch length (substitutions/site); leaves evenly spaced in y.
 *  With `cladogram`, x = node depth (topology only, branch lengths ignored). */
export function layoutTree(root: TreeJson, cladogram = false): { nodes: LaidNode[]; maxX: number; nLeaves: number } {
  const nodes: LaidNode[] = [];
  let leafIndex = 0;
  const maxDepth = (n: TreeJson): number => (n.children?.length ? 1 + Math.max(...n.children.map(maxDepth)) : 0);
  const totalDepth = maxDepth(root);
  const rec = (n: TreeJson, parentX: number, depth: number, path: string): LaidNode => {
    const x = cladogram ? depth : parentX + (depth === 0 ? 0 : n.length ?? 0);
    let laid: LaidNode;
    if (!n.children?.length) {
      laid = { id: path, name: n.name, x: cladogram ? totalDepth : x, y: leafIndex++, parentX: cladogram ? depth - 1 : parentX,
        depth, leaf: true, length: n.length, support: undefined, leaves: [n.name ?? ""], childYs: [] };
    } else {
      const kids = n.children.map((c, k) => rec(c, x, depth + 1, `${path}.${k}`));
      laid = { id: path, name: n.name, x, y: (kids[0].y + kids[kids.length - 1].y) / 2, parentX: cladogram ? Math.max(depth - 1, 0) : parentX,
        depth, leaf: false, length: n.length, support: n.support, leaves: kids.flatMap((k) => k.leaves), childYs: kids.map((k) => k.y) };
    }
    nodes.push(laid);
    return laid;
  };
  rec(root, 0, 0, "r");
  return { nodes, maxX: Math.max(...nodes.map((n) => n.x)), nLeaves: leafIndex };
}

/** A "nice" scale-bar length (1, 2 or 5 x 10^k) close to a fraction of the tree width. */
export function scaleBar(maxX: number, fraction = 0.2): number {
  const target = maxX * fraction;
  if (target <= 0) return 0;
  const k = Math.floor(Math.log10(target));
  const base = target / 10 ** k;
  const nice = base < 1.5 ? 1 : base < 3.5 ? 2 : base < 7.5 ? 5 : 10;
  return nice * 10 ** k;
}

// ------------------------------------------------------------------ circular genome map

/** Angle in radians for a 1-based coordinate, position 1 at 12 o'clock, clockwise. */
export function angleOf(pos1: number, genomeLength: number): number {
  return ((pos1 - 1) / genomeLength) * 2 * Math.PI - Math.PI / 2;
}

export function arcPath(start1: number, end1: number, length: number, r0: number, r1: number, cx = 0, cy = 0): string {
  const a0 = angleOf(start1, length);
  const a1 = angleOf(end1 + 1, length);
  const large = (end1 - start1 + 1) / length > 0.5 ? 1 : 0;
  const p = (r: number, a: number) => `${(cx + r * Math.cos(a)).toFixed(2)} ${(cy + r * Math.sin(a)).toFixed(2)}`;
  return `M ${p(r1, a0)} A ${r1} ${r1} 0 ${large} 1 ${p(r1, a1)} L ${p(r0, a1)} A ${r0} ${r0} 0 ${large} 0 ${p(r0, a0)} Z`;
}

/** Assign overlapping features of the same strand to separate lanes (greedy interval packing). */
export function assignLanes<T extends { start: number; end: number }>(items: T[]): (T & { lane: number })[] {
  const sorted = [...items].sort((a, b) => a.start - b.start || b.end - a.end);
  const laneEnds: number[] = [];
  return sorted.map((it) => {
    let lane = laneEnds.findIndex((e) => e < it.start);
    if (lane === -1) { lane = laneEnds.length; laneEnds.push(it.end); } else laneEnds[lane] = it.end;
    return { ...it, lane };
  });
}

// ------------------------------------------------------------------ alignments

export type AlnMode = "aa" | "codon";

/** Columns (0-based codon/protein columns) where at least two records differ. In codon mode a
 *  column is informative if any of its three nucleotide positions varies. Gaps and ambiguity
 *  codes are not counted as a state. */
export function variableColumns(g: GeneBundle, mode: AlnMode): number[] {
  const accs = g.accessions;
  const n = g.protein[accs[0]].length;
  const out: number[] = [];
  for (let c = 0; c < n; c++) {
    if (mode === "aa") {
      const s = new Set(accs.map((a) => g.protein[a][c]).filter((x) => /[ACDEFGHIKLMNPQRSTVWY]/.test(x)));
      if (s.size > 1) out.push(c);
    } else {
      for (let p = 0; p < 3; p++) {
        const s = new Set(accs.map((a) => g.codon[a][3 * c + p]).filter((x) => /[ACGT]/.test(x)));
        if (s.size > 1) { out.push(c); break; }
      }
    }
  }
  return out;
}

export interface SiteDetail {
  column: number;               // 1-based alignment column (codon/protein)
  rows: { accession: string; residue: string; codon: string; residueIndex: number | null;
          genomic: [number, number, number] | null; strand: number }[];
  states: string[];
}

/** Everything shown in the site drawer, read straight from the gene bundle. */
export function siteDetail(g: GeneBundle, col0: number): SiteDetail {
  const rows = g.accessions.map((a) => {
    const residue = g.protein[a][col0];
    const before = g.protein[a].slice(0, col0 + 1).replace(/-/g, "").length;
    return { accession: a, residue, codon: g.codon[a].slice(3 * col0, 3 * col0 + 3),
      residueIndex: residue === "-" ? null : before, genomic: g.coords[a][col0], strand: g.strand[a] };
  });
  return { column: col0 + 1, rows, states: [...new Set(rows.map((r) => r.residue).filter((r) => r !== "-"))] };
}

// ------------------------------------------------------------------ identity matrix

export function identityLookup(rows: IdentityRow[], scope: string, level: "nt" | "aa") {
  const m = new Map<string, IdentityRow>();
  for (const r of rows) if (r.scope === scope && r.level === level) { m.set(`${r.a}|${r.b}`, r); m.set(`${r.b}|${r.a}`, r); }
  return (a: string, b: string) => m.get(`${a}|${b}`);
}

// ------------------------------------------------------------------ export

export function toTSV(columns: string[], rows: (string | number | boolean | null | undefined)[][]): string {
  const clean = (v: unknown) => (v === null || v === undefined ? "" : String(v).replace(/[\t\n\r]/g, " "));
  return [columns.join("\t"), ...rows.map((r) => r.map(clean).join("\t"))].join("\n") + "\n";
}

export function parseTSV(text: string): Record<string, string>[] {
  const [head, ...lines] = text.trimEnd().split("\n");
  const cols = head.split("\t");
  return lines.map((l) => Object.fromEntries(l.split("\t").map((v, i) => [cols[i], v])));
}

export function downloadText(filename: string, text: string, mime = "text/tab-separated-values") {
  const url = URL.createObjectURL(new Blob([text], { type: mime }));
  const a = document.createElement("a");
  a.href = url; a.download = filename; document.body.appendChild(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 0);
}

// ------------------------------------------------------------------ labels

export function recordIndex(records: RecordRow[]) {
  return Object.fromEntries(records.map((r) => [r.accession, r])) as Record<string, RecordRow>;
}

export function fmtPct(x: number | null | undefined, digits = 2): string {
  return x === null || x === undefined ? "n/a" : `${(x * 100).toFixed(digits)}%`;
}

export function fmtSupport(s: { sh_alrt?: number | null; ufboot?: number | null } | null | undefined): string {
  if (!s || (s.sh_alrt == null && s.ufboot == null)) return "no support value";
  return `SH-aLRT ${s.sh_alrt ?? "n/a"} / UFBoot ${s.ufboot ?? "n/a"}`;
}

export const GROUP_LABEL: Record<string, string> = {
  mammoth: "Woolly mammoth", asian: "Asian elephant", african: "African savanna elephant",
  outgroup: "American mastodon (outgroup)", distant_outgroup: "Dugong (distant outgroup)",
};
