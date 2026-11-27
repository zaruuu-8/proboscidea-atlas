import { useMemo, useState } from "react";
import { Empty, ErrorState, FileLink, Loading, Segmented, SectionHead, SortTable, SpecimenName, useBundle } from "../components/common";
import { useJSON } from "../lib/data";
import { href } from "../lib/route";
import { downloadText, fmtPct, identityLookup, toTSV } from "../lib/science";
import type { IdentityRow, VariantTable } from "../lib/types";

type Metric = "identity" | "k2p";

export function ComparisonView() {
  return (
    <>
      <Heatmap />
      <GeneTable />
      <Variants />
    </>
  );
}

// ------------------------------------------------------------------ heatmap

const HEAT = ["--heat-0", "--heat-1", "--heat-2", "--heat-3", "--heat-4"];

export function heatBin(v: number, lo: number, hi: number): number {
  if (hi <= lo) return HEAT.length - 1;
  return Math.min(HEAT.length - 1, Math.max(0, Math.floor(((v - lo) / (hi - lo)) * HEAT.length)));
}

function Heatmap() {
  const { bundle: b } = useBundle();
  const [scope, setScope] = useState("concatenated");
  const [level, setLevel] = useState<"nt" | "aa">("nt");
  const [metric, setMetric] = useState<Metric>("identity");
  const [sel, setSel] = useState<IdentityRow | null>(null);
  const accs = b.records.filter((r) => r.role === "analysis").map((r) => r.accession);
  const short = (a: string) => ({ mammoth: "Mammoth", asian: "Asian el.", african: "African el.", outgroup: "Mastodon" } as Record<string, string>)[b.records.find((r) => r.accession === a)?.group ?? ""] ?? "";
  const get = identityLookup(b.identity, scope, level);
  const m: Metric = level === "aa" ? "identity" : metric;
  const vals = accs.flatMap((a) => accs.filter((x) => x !== a).map((x) => (m === "identity" ? get(a, x)?.identity : get(a, x)?.k2p) ?? NaN)).filter((v) => !Number.isNaN(v));
  const lo = Math.min(...vals), hi = Math.max(...vals);
  const cell = 66, lab = 176, top = 96;
  const W = lab + accs.length * cell + 56, H = top + accs.length * cell;
  const show = (r: IdentityRow | undefined) => {
    if (!r) return "–";
    const v = m === "identity" ? r.identity : r.k2p;
    if (v == null) return "n/a";
    return m === "identity" ? (v * 100).toFixed(2) : v.toFixed(4);
  };
  // In this bin order, darker = more identical for identity, darker = more distant for K2P.
  const bin = (v: number) => heatBin(v, lo, hi);

  return (
    <section className="section" aria-labelledby="hm">
      <SectionHead id="hm" title="Pairwise identity" actions={<>
        <label>Scope <select value={scope} onChange={(e) => { setScope(e.target.value); setSel(null); }}>
          <option value="concatenated">All 13 genes, concatenated</option>
          {b.genes.map((g) => <option key={g}>{g}</option>)}
        </select></label>
        <Segmented label="Sequence level" value={level} onChange={(v) => { setLevel(v); setSel(null); }} options={[{ value: "nt", label: "Nucleotide" }, { value: "aa", label: "Protein" }]} />
        {level === "nt" && <Segmented label="Metric" value={metric} onChange={setMetric} options={[{ value: "identity", label: "Identity %" }, { value: "k2p", label: "K2P distance" }]} />}
      </>}>
        Identity = identical sites ÷ compared sites. Compared sites exclude any column with a gap or an ambiguous symbol in either record; those are counted separately.
      </SectionHead>
      <div className="two-col">
        <div className="heatmap panel panel-pad">
          <svg viewBox={`0 0 ${W} ${H}`} style={{ width: "100%", maxWidth: W, height: "auto" }} role="grid" aria-label={`${m === "identity" ? "Identity" : "K2P distance"} matrix, ${scope}, ${level === "nt" ? "nucleotide" : "protein"} level`}>
            {accs.map((a, j) => (
              <text key={a} transform={`translate(${lab + j * cell + cell / 2}, ${top - 8}) rotate(-40)`} style={{ fontSize: 11, fill: "var(--ink-2)", fontFamily: "var(--mono)" }}>{a}</text>
            ))}
            {accs.map((a, i) => (
              <g key={a} role="row">
                <text x={lab - 8} y={top + i * cell + cell / 2 + 4} textAnchor="end" style={{ fontSize: 12, fill: "var(--ink)" }}>
                  {short(a)}<tspan dx={6} style={{ fontSize: 11, fill: "var(--ink-3)", fontFamily: "var(--mono)" }}>{a}</tspan></text>
                <circle cx={10} cy={top + i * cell + cell / 2} r={4} fill={`var(--${b.records.find((r) => r.accession === a)!.group === "outgroup" ? "outgroup" : b.records.find((r) => r.accession === a)!.group})`} />
                {accs.map((x, j) => {
                  if (a === x) return <rect key={x} x={lab + j * cell} y={top + i * cell} width={cell} height={cell} fill="var(--paper-2)" />;
                  const r = get(a, x);
                  const v = r ? (m === "identity" ? r.identity : r.k2p) : null;
                  const k = v == null ? 0 : bin(v);
                  const isSel = sel && ((sel.a === a && sel.b === x) || (sel.a === x && sel.b === a));
                  return (
                    <g key={x} className="hcell" role="gridcell" tabIndex={0} aria-pressed={!!isSel}
                      aria-label={`${a} versus ${x}: ${show(r)}${m === "identity" ? "%" : ""}, ${r?.n_compared} compared sites`}
                      onClick={() => setSel(r ?? null)} onKeyDown={(e) => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); setSel(r ?? null); } }}
                      data-a={a} data-b={x} data-value={v ?? ""} data-denominator={r?.n_compared ?? ""}>
                      <rect x={lab + j * cell} y={top + i * cell} width={cell} height={cell} fill={`var(${HEAT[k]})`} />
                      <text x={lab + j * cell + cell / 2} y={top + i * cell + cell / 2 + 4} textAnchor="middle" style={{ fill: k >= 3 ? "var(--paper)" : "var(--ink)" }}>{show(r)}</text>
                    </g>
                  );
                })}
              </g>
            ))}
          </svg>
          <div className="legend" style={{ marginTop: 8 }}>
            <span>{m === "identity" ? `${(lo * 100).toFixed(2)}%` : lo.toFixed(4)}</span>
            <span className="legend-ramp" aria-hidden="true">{HEAT.map((h) => <span key={h} style={{ background: `var(${h})` }} />)}</span>
            <span>{m === "identity" ? `${(hi * 100).toFixed(2)}%` : hi.toFixed(4)}</span>
            <span className="muted">{m === "identity" ? "darker = more identical" : "darker = more distant"}; scale spans the values shown</span>
          </div>
          <p className="caption"><b>Figure 3.</b> Pairwise {m === "identity" ? `${level === "nt" ? "nucleotide" : "amino-acid"} identity` : "Kimura 2-parameter distance (substitutions/site)"} for {scope === "concatenated" ? "the concatenated 13-gene alignment" : scope}. Select a cell for its denominator.</p>
        </div>
        <div className="panel panel-pad" aria-live="polite">
          {sel ? (
            <>
              <h3 style={{ marginBottom: 8 }}>Pair detail</h3>
              <p style={{ marginBottom: 8 }}><SpecimenName accession={sel.a} /><br /><SpecimenName accession={sel.b} /></p>
              <dl className="kv">
                <dt>Identity</dt><dd><b>{fmtPct(sel.identity, 2)}</b> ({sel.n_identical.toLocaleString("en")} / {sel.n_compared.toLocaleString("en")})</dd>
                <dt>Different sites</dt><dd>{sel.n_different.toLocaleString("en")}</dd>
                <dt>p-distance</dt><dd>{sel.p_distance?.toFixed(5) ?? "n/a"}</dd>
                {sel.level === "nt" && <><dt>K2P distance</dt><dd>{sel.k2p?.toFixed(5) ?? "undefined"}</dd>
                  <dt>Transitions / transversions</dt><dd>{sel.transitions} / {sel.transversions}</dd></>}
                <dt>Alignment columns</dt><dd>{sel.n_columns.toLocaleString("en")}</dd>
                <dt>Excluded: gap in one</dt><dd>{sel.n_gap}</dd>
                <dt>Excluded: ambiguous</dt><dd>{sel.n_ambiguous}</dd>
                <dt>Gap in both (ignored)</dt><dd>{sel.n_both_gap}</dd>
                {sel.level === "nt" && <><dt>Codons synonymous</dt><dd>{sel.codons_synonymous}</dd>
                  <dt>Codons non-synonymous</dt><dd>{sel.codons_nonsynonymous}</dd>
                  <dt>Codons not comparable</dt><dd>{sel.codons_not_comparable}</dd></>}
              </dl>
              <p className="small muted" style={{ marginTop: 12 }}>Codon counts are observed differences between two codons, not a dN/dS estimate.</p>
            </>
          ) : <p className="muted" style={{ margin: 0 }}>Select a cell to see how its value was computed.</p>}
          <p className="small" style={{ marginTop: 16, marginBottom: 0 }}>Full table: <FileLink path="identity_matrix.tsv" /></p>
        </div>
      </div>
    </section>
  );
}

// ------------------------------------------------------------------ gene table

function GeneTable() {
  const { bundle: b } = useBundle();
  return (
    <section className="section" aria-labelledby="gt">
      <SectionHead id="gt" title="Genes" actions={<FileLink path="gene_summary.tsv"><span className="btn">Download gene_summary.tsv</span></FileLink>}>
        Counts are across the 7 analysis records unless marked “elephantids” (the 6 mammoth and elephant records). Select a gene to open its alignment.
      </SectionHead>
      <SortTable caption="Per-gene summary" rows={b.gene_summary} rowKey={(r) => r.gene}
        onRowClick={(r) => { window.location.hash = href("alignment", { gene: r.gene, var: 1 }); }}
        cols={[
          { key: "gene", label: "Gene", render: (r) => <a href={href("alignment", { gene: r.gene })}>{r.gene}</a> },
          { key: "strand", label: "Strand" },
          { key: "aa_columns", label: "Protein columns", num: true },
          { key: "variable_nt_sites", label: "Variable nt", num: true },
          { key: "variable_nt_sites_ingroup", label: "Variable nt, elephantids", num: true },
          { key: "variable_aa_columns", label: "Variable AA", num: true },
          { key: "variable_aa_columns_ingroup", label: "Variable AA, elephantids", num: true },
          { key: "codon_cols_synonymous", label: "Syn. codons", num: true },
          { key: "codon_cols_nonsynonymous", label: "Non-syn. codons", num: true },
          { key: "mammoth_fixed_distinct_aa", label: "AA distinct in sampled mammoths", num: true },
        ]} />
      <p className="caption"><b>Table 1.</b> “Syn./Non-syn. codons” count codon columns with at least one variable base where all codons are complete; columns with a gap or ambiguity are not classified. “Distinct in sampled mammoths” = both mammoth records share a state absent from all four sampled elephants. With two individuals per species this is an observation about these records, not a fixed species difference.</p>
    </section>
  );
}

// ------------------------------------------------------------------ variants

const PATTERN: Record<string, string> = {
  focal_fixed_distinct: "Distinct in sampled mammoths", shared_with_contrast: "Mammoth state shared",
  focal_polymorphic: "Mammoths differ", focal_missing: "No mammoth base",
};

export function filterVariants(t: VariantTable, f: { gene: string; cls: string; pattern: string; ingroup: boolean }) {
  const ix = (k: string) => t.columns.indexOf(k);
  return t.rows.filter((r) =>
    (f.gene === "all" || r[ix("gene")] === f.gene) && (f.cls === "all" || r[ix("codon_class")] === f.cls) &&
    (f.pattern === "all" || r[ix("mammoth_pattern")] === f.pattern) && (!f.ingroup || r[ix("ingroup_variable")] === true));
}

function Variants() {
  const { bundle: b } = useBundle();
  const t = useJSON<VariantTable>("variants.json");
  const [f, setF] = useState({ gene: "all", cls: "all", pattern: "all", ingroup: true });
  const [limit, setLimit] = useState(100);
  const rows = useMemo(() => (t.state === "ready" ? filterVariants(t.data, f) : []), [t, f]);

  return (
    <section className="section" aria-labelledby="vx">
      <SectionHead id="vx" title="Variant evidence">
        Every variable nucleotide position in the codon alignments, with its reference coordinate in {b.reference.accession}. Filtering changes
        which rows are shown and exported; it does not recompute anything.
      </SectionHead>
      {t.state === "loading" && <Loading what="variant table" />}
      {t.state === "error" && <ErrorState title="Could not load the variant table" message={t.message} retry={t.retry} />}
      {t.state === "ready" && (() => {
        const c = t.data.columns;
        const ix = (k: string) => c.indexOf(k);
        const accs = b.records.filter((r) => r.role === "analysis").map((r) => r.accession);
        type Row = (typeof rows)[number];
        return (
          <>
            <div className="controls">
              <label>Gene <select value={f.gene} onChange={(e) => setF({ ...f, gene: e.target.value })}><option value="all">All genes</option>{b.genes.map((g) => <option key={g}>{g}</option>)}</select></label>
              <label>Codon class <select value={f.cls} onChange={(e) => setF({ ...f, cls: e.target.value })}>
                <option value="all">All</option><option value="synonymous">Synonymous</option><option value="nonsynonymous">Non-synonymous</option><option value="uncertain">Uncertain (gap/ambiguity)</option></select></label>
              <label>Mammoth pattern <select value={f.pattern} onChange={(e) => setF({ ...f, pattern: e.target.value })}>
                <option value="all">All</option>{Object.entries(PATTERN).map(([k, v]) => <option key={k} value={k}>{v}</option>)}</select></label>
              <label><input type="checkbox" checked={f.ingroup} onChange={(e) => setF({ ...f, ingroup: e.target.checked })} /> Variable among elephantids only</label>
              <button className="btn" onClick={() => downloadText(`variants_${f.gene}_${f.cls}_${f.pattern}${f.ingroup ? "_elephantids" : ""}.tsv`, toTSV(c, rows))} disabled={!rows.length}>
                Export {rows.length.toLocaleString("en")} rows (TSV)
              </button>
            </div>
            <p className="small muted" aria-live="polite">{rows.length.toLocaleString("en")} of {t.data.rows.length.toLocaleString("en")} variable sites match.</p>
            {rows.length === 0 ? <Empty title="No sites match these filters">Widen the filters, for example set Codon class to “All”.</Empty> : (
              <SortTable<Row> caption="Variable nucleotide sites" rows={rows} rowKey={(r) => String(r[ix("variant_id")])} maxRows={limit}
                onRowClick={(r) => { window.location.hash = href("alignment", { gene: String(r[ix("gene")]), col: Number(r[ix("codon_col")]), mode: "codon" }); }}
                cols={[
                  { key: "gene", label: "Gene", sort: (r) => String(r[ix("gene")]), render: (r) => String(r[ix("gene")]) },
                  { key: "ref_pos", label: "Ref. position", num: true, sort: (r) => Number(r[ix("ref_pos")] ?? 0), render: (r) => <span className="mono">{String(r[ix("ref_pos")] ?? "gap")}</span> },
                  { key: "nt_col", label: "Aln nt col", num: true, sort: (r) => Number(r[ix("nt_col")]), render: (r) => String(r[ix("nt_col")]) },
                  { key: "codon_pos", label: "Codon pos.", num: true, sort: (r) => Number(r[ix("codon_pos")]), render: (r) => String(r[ix("codon_pos")]) },
                  { key: "codon_class", label: "Class", sort: (r) => String(r[ix("codon_class")]), render: (r) => String(r[ix("codon_class")]) },
                  { key: "bases", label: "Bases (records in order)", sort: (r) => accs.map((a) => r[ix(`base:${a}`)]).join(""),
                    render: (r) => <span className="mono">{accs.map((a) => r[ix(`base:${a}`)]).join(" ")}</span> },
                  { key: "aas", label: "Amino acids", sort: (r) => accs.map((a) => r[ix(`aa:${a}`)]).join(""),
                    render: (r) => <span className="mono">{accs.map((a) => r[ix(`aa:${a}`)]).join(" ")}</span> },
                  { key: "pattern", label: "Mammoth pattern", sort: (r) => String(r[ix("mammoth_pattern")]), render: (r) => PATTERN[String(r[ix("mammoth_pattern")])] ?? "" },
                ]} />
            )}
            {rows.length > limit && <button className="btn" style={{ marginTop: 8 }} onClick={() => setLimit(limit + 200)}>Show 200 more ({rows.length - limit} hidden)</button>}
            <p className="caption"><b>Table 2.</b> Record order in the bases/amino-acid columns: {accs.join(", ")}. Reference position is the 1-based coordinate in {b.reference.accession}; on the − strand (MT-ND6) the listed base is the coding-strand base, the complement of the genome base. Select a row to open that site in the alignment.</p>
          </>
        );
      })()}
    </section>
  );
}
