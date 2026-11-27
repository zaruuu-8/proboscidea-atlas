import { useEffect, useMemo, useRef, useState } from "react";
import { Empty, ErrorState, Loading, Segmented, SectionHead, SpecimenName, Swatch, useBundle, FileLink } from "../components/common";
import { useJSON } from "../lib/data";
import { navigate, type Route } from "../lib/route";
import { siteDetail, variableColumns, type AlnMode } from "../lib/science";
import type { GeneBundle, VariantTable } from "../lib/types";

const AA_CLASS: Record<string, string> = {
  A: "h", V: "h", L: "h", I: "h", M: "h", F: "h", W: "h", C: "h",
  K: "p", R: "p", H: "p", D: "n", E: "n", S: "o", T: "o", N: "o", Q: "o", G: "s", P: "s", Y: "o",
};
const ZOOM = { s: { w: 12, h: 20, fs: 11 }, m: { w: 16, h: 24, fs: 13 }, l: { w: 22, h: 28, fs: 15 } };

export function AlignmentView({ route }: { route: Route }) {
  const { bundle: b } = useBundle();
  const gene = b.genes.includes(route.params.get("gene") ?? "") ? route.params.get("gene")! : b.genes[0];
  const requested = route.params.get("gene");
  const g = useJSON<GeneBundle>(`genes/${gene}.json`);
  return (
    <>
      <SectionHead title="Alignment explorer">
        Protein alignment (MAFFT L-INS-i) with the original codons threaded back. Columns are alignment columns; every residue
        links to its 1-based coordinate in its own GenBank record.
      </SectionHead>
      {requested && !b.genes.includes(requested) && (
        <div className="notice" role="alert"><p>“{requested}” is not one of the aligned genes{b.loci_status[requested]?.reasons?.length ? `: ${b.loci_status[requested].reasons.join("; ")}` : ""}. Showing {gene} instead.</p></div>
      )}
      {g.state === "loading" && <Loading what={`${gene} alignment`} />}
      {g.state === "error" && <ErrorState title={`Could not load the ${gene} alignment`} message={g.message} retry={g.retry} />}
      {g.state === "ready" && <Explorer key={gene} g={g.data} route={route} />}
    </>
  );
}

function Explorer({ g, route }: { g: GeneBundle; route: Route }) {
  const { bundle: b, rec } = useBundle();
  const mode = (route.params.get("mode") === "codon" ? "codon" : "aa") as AlnMode;
  const [onlyVar, setOnlyVar] = useState(route.params.get("var") === "1");
  const [zoom, setZoom] = useState<keyof typeof ZOOM>("m");
  const nCols = g.protein[g.accessions[0]].length;
  const variable = useMemo(() => variableColumns(g, mode), [g, mode]);
  const sel = route.params.has("col") ? Math.min(Math.max(Number(route.params.get("col")) - 1, 0), nCols - 1) : null;
  const columns = onlyVar ? variable : Array.from({ length: nCols }, (_, i) => i);
  const perView = mode === "aa" ? (zoom === "l" ? 50 : zoom === "m" ? 70 : 100) : (zoom === "l" ? 18 : zoom === "m" ? 24 : 34);
  const [start, setStart] = useState(() => {
    if (sel === null) return 0;
    const idx = columns.indexOf(sel);
    return Math.max(0, (idx === -1 ? 0 : idx) - Math.floor(perView / 3));
  });
  const visible = columns.slice(start, start + perView);
  const z = ZOOM[zoom];
  const cellW = mode === "aa" ? z.w : z.w * 0.75;
  const setParam = (p: Record<string, string | number | undefined>) =>
    navigate("alignment", { gene: g.gene, mode, col: sel !== null ? sel + 1 : undefined, var: onlyVar ? 1 : undefined, ...p });

  // Reset the window when the column set changes, but not on first mount (keeps deep links like ?col=455).
  const prevKey = useRef(`${onlyVar}|${mode}`);
  useEffect(() => {
    const key = `${onlyVar}|${mode}`;
    if (prevKey.current === key) return;
    prevKey.current = key;
    const idx = sel === null ? -1 : columns.indexOf(sel);
    setStart(idx >= 0 ? Math.max(0, idx - Math.floor(perView / 3)) : 0);
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [onlyVar, mode]);
  const ref = b.reference.accession;
  const summary = b.gene_summary.find((s) => s.gene === g.gene);
  const gridRef = useRef<HTMLDivElement>(null);

  const consensus = (c: number) => {
    const counts = new Map<string, number>();
    for (const a of g.accessions) { const r = g.protein[a][c]; if (r !== "-") counts.set(r, (counts.get(r) ?? 0) + 1); }
    return [...counts.entries()].sort((x, y) => y[1] - x[1])[0]?.[0] ?? "-";
  };
  const varSet = new Set(variable);

  const onKey = (e: React.KeyboardEvent, ci: number, ri: number) => {
    const moves: Record<string, [number, number]> = { ArrowRight: [1, 0], ArrowLeft: [-1, 0], ArrowDown: [0, 1], ArrowUp: [0, -1] };
    const m = moves[e.key];
    if (!m) return;
    e.preventDefault();
    const nci = ci + m[0], nri = Math.min(Math.max(ri + m[1], 0), g.accessions.length - 1);
    if (nci < 0 && start > 0) { setStart(Math.max(0, start - perView)); return; }
    if (nci >= visible.length && start + perView < columns.length) { setStart(start + perView); return; }
    gridRef.current?.querySelector<HTMLButtonElement>(`[data-ci="${Math.min(Math.max(nci, 0), visible.length - 1)}"][data-ri="${nri}"]`)?.focus();
  };

  return (
    <>
      <div className="controls">
        <label>Gene
          <select value={g.gene} onChange={(e) => navigate("alignment", { gene: e.target.value, mode })}>
            {b.genes.map((x) => <option key={x}>{x}</option>)}
          </select>
        </label>
        <Segmented label="Residues" value={mode} onChange={(m) => setParam({ mode: m })}
          options={[{ value: "aa", label: "Amino acids" }, { value: "codon", label: "Codons" }]} />
        <label><input type="checkbox" checked={onlyVar} onChange={(e) => setOnlyVar(e.target.checked)} /> Variable columns only ({variable.length})</label>
        <Segmented label="Zoom" value={zoom} onChange={setZoom} options={[{ value: "s", label: "S" }, { value: "m", label: "M" }, { value: "l", label: "L" }]} />
        <label>Go to column
          <input type="number" min={1} max={nCols} aria-label="Alignment column" onKeyDown={(e) => {
            if (e.key !== "Enter") return;
            const c = Number((e.target as HTMLInputElement).value) - 1;
            const idx = columns.indexOf(c);
            if (idx >= 0) setStart(Math.max(0, idx - 2));
          }} />
        </label>
      </div>
      <p className="small muted" style={{ marginTop: -4 }}>
        {g.gene}: {nCols} protein columns ({nCols * 3} nt), strand {summary?.strand}, reference location <span className="mono">{summary?.ref_location}</span> in {ref}.
        {" "}{variable.length} {mode === "aa" ? "protein" : "codon"} columns vary across the {g.accessions.length} records.
        {" "}Download the <FileLink path={`alignments/${g.gene}.aa.fasta`}>protein FASTA</FileLink> or <FileLink path={`alignments/${g.gene}.codon.fasta`}>codon FASTA</FileLink>.
      </p>

      <div className="overview-bar" role="slider" tabIndex={0} aria-label="Alignment position" aria-valuemin={1} aria-valuemax={columns.length}
        aria-valuenow={start + 1}
        onKeyDown={(e) => {
          if (e.key === "ArrowRight") setStart(Math.min(start + Math.ceil(perView / 2), Math.max(0, columns.length - perView)));
          if (e.key === "ArrowLeft") setStart(Math.max(0, start - Math.ceil(perView / 2)));
        }}
        onClick={(e) => {
          const r = (e.currentTarget as HTMLDivElement).getBoundingClientRect();
          const frac = (e.clientX - r.left) / r.width;
          setStart(Math.max(0, Math.min(Math.round(frac * columns.length - perView / 2), columns.length - perView)));
        }}>
        {variable.map((c) => <span key={c} className="tickv" style={{ left: `${(onlyVar ? columns.indexOf(c) / columns.length : c / nCols) * 100}%` }} />)}
        <span className="win" style={{ left: `${(start / columns.length) * 100}%`, width: `${Math.min(1, perView / columns.length) * 100}%` }} />
      </div>

      {visible.length === 0 ? (
        <Empty title="No columns to show">No column varies in this gene for the current view. Turn off “Variable columns only”.</Empty>
      ) : (
        <div className="msa" style={{ ["--cell-w" as string]: `${cellW}px`, ["--cell-h" as string]: `${z.h}px`, ["--cell-fs" as string]: `${z.fs}px` }}>
          <div className="msa-grid" ref={gridRef} role="grid" aria-label={`${g.gene} alignment, columns ${visible[0] + 1} to ${visible[visible.length - 1] + 1}`}
            style={{ gridTemplateColumns: `max-content repeat(${visible.length * (mode === "aa" ? 1 : 3)}, var(--cell-w))` }}>
            <div className="msa-head" role="row">Alignment column</div>
            {visible.map((c, i) => (
              <div key={c} className="msa-ruler" style={{ gridColumn: mode === "aa" ? undefined : "span 3", height: onlyVar ? 30 : undefined }} aria-hidden="true">
                {onlyVar ? <span style={{ writingMode: "vertical-rl", transform: "rotate(180deg)", fontSize: 9 }}>{c + 1}</span> : (c + 1) % 10 === 0 || i === 0 ? c + 1 : ""}
              </div>
            ))}
            <div className="msa-head" aria-hidden="true">{ref} position</div>
            {visible.map((c, i) => {
              const gpos = g.coords[ref][c];
              return <div key={c} className="msa-ruler" style={{ gridColumn: mode === "aa" ? undefined : "span 3", height: 36, overflow: "visible" }} aria-hidden="true">
                {gpos && (onlyVar || i % (mode === "aa" ? 10 : 4) === 0) ? <span style={{ writingMode: "vertical-rl", transform: "rotate(180deg)", fontSize: 9, whiteSpace: "nowrap" }}>{gpos[0]}</span> : ""}
              </div>;
            })}
            {g.accessions.map((a, ri) => (
              <div className="msa-row" role="row" key={a}>
                <div className={`msa-label g-${rec[a]?.group}`} role="rowheader">
                  <span className="mono">{a}</span><span className="lab-sp">{rec[a]?.common_name.replace("African savanna elephant", "African elephant").replace(" (outgroup)", "")}</span>
                </div>
                {visible.map((c, ci) => {
                  const res = g.protein[a][c];
                  const isSel = sel === c;
                  if (mode === "aa") {
                    const same = res === consensus(c) && !varSet.has(c);
                    return (
                      <button key={c} role="gridcell" data-ci={ci} data-ri={ri} tabIndex={ri === 0 && ci === 0 ? 0 : -1}
                        className={`msa-cell ${res === "-" ? "gap" : `r-${AA_CLASS[res] ?? "s"}`} ${same ? "same" : ""} ${isSel ? "sel" : ""}`}
                        aria-label={`${a}, column ${c + 1}, ${res === "-" ? "gap" : res}`} aria-selected={isSel}
                        onClick={() => setParam({ col: c + 1 })} onKeyDown={(e) => onKey(e, ci, ri)}>{res}</button>
                    );
                  }
                  const cod = g.codon[a].slice(3 * c, 3 * c + 3);
                  return [0, 1, 2].map((p) => {
                    const base = cod[p];
                    const colBases = new Set(g.accessions.map((x) => g.codon[x][3 * c + p]).filter((x) => /[ACGT]/.test(x)));
                    return (
                      <button key={`${c}.${p}`} role="gridcell" data-ci={ci} data-ri={ri} tabIndex={ri === 0 && ci === 0 && p === 0 ? 0 : -1}
                        className={`msa-cell ${base === "-" ? "gap" : colBases.size > 1 ? `n-${base}` : "same"} ${isSel ? "sel" : ""}`}
                        style={p === 2 ? { borderRight: "1px solid var(--rule)" } : undefined}
                        aria-label={`${a}, column ${c + 1}, codon position ${p + 1}, ${base === "-" ? "gap" : base}`} aria-selected={isSel}
                        onClick={() => setParam({ col: c + 1 })} onKeyDown={(e) => onKey(e, ci, ri)}>{base}</button>
                    );
                  });
                })}
              </div>
            ))}
            <div className="msa-head" aria-hidden="true">Variable</div>
            {visible.map((c) => <div key={c} className="msa-ruler msa-cons" style={{ gridColumn: mode === "aa" ? undefined : "span 3" }} aria-hidden="true">{varSet.has(c) ? "▲" : ""}</div>)}
          </div>
        </div>
      )}
      <div className="controls" style={{ marginTop: 12 }}>
        <button className="btn" disabled={start === 0} onClick={() => setStart(Math.max(0, start - perView))}>Previous window</button>
        <button className="btn" disabled={start + perView >= columns.length} onClick={() => setStart(start + perView)}>Next window</button>
        <span className="small muted">Showing {visible.length ? `columns ${visible[0] + 1}–${visible[visible.length - 1] + 1}` : "none"} of {nCols}{onlyVar ? ` (${columns.length} variable)` : ""}. Arrow keys move between cells.</span>
      </div>
      <p className="caption">
        <b>Legend.</b> {mode === "aa"
          ? "Residues are shaded by chemical class (hydrophobic, positive, negative, polar, special); grey letters are identical to the column consensus. ▲ marks a variable column."
          : "Only nucleotides at variable positions are shaded (A, C, G, T); grey bases are invariant across records."} Gaps are shown as “-”. Rows: <Swatch group="mammoth" />mammoth, <Swatch group="asian" />Asian elephant, <Swatch group="african" />African elephant, <Swatch group="outgroup" />mastodon outgroup.
      </p>
      {sel !== null && <SiteDrawer g={g} col0={sel} onClose={() => setParam({ col: undefined })} />}
    </>
  );
}

function SiteDrawer({ g, col0, onClose }: { g: GeneBundle; col0: number; onClose: () => void }) {
  const { rec } = useBundle();
  const d = siteDetail(g, col0);
  const vars = useJSON<VariantTable>("variants.json");
  const closeRef = useRef<HTMLButtonElement>(null);
  useEffect(() => { closeRef.current?.focus(); }, [col0]);
  useEffect(() => {
    const k = (e: KeyboardEvent) => { if (e.key === "Escape") onClose(); };
    window.addEventListener("keydown", k);
    return () => window.removeEventListener("keydown", k);
  }, [onClose]);
  let classes: { pos: number; cls: string; refPos: string; pattern: string }[] = [];
  if (vars.state === "ready") {
    const c = vars.data.columns;
    const ix = (k: string) => c.indexOf(k);
    classes = vars.data.rows.filter((r) => r[ix("gene")] === g.gene && r[ix("codon_col")] === col0 + 1)
      .map((r) => ({ pos: r[ix("codon_pos")] as number, cls: r[ix("codon_class")] as string, refPos: String(r[ix("ref_pos")] ?? "gap"), pattern: r[ix("mammoth_pattern")] as string }));
  }
  const patternText: Record<string, string> = {
    focal_fixed_distinct: "both sampled mammoth records share a base absent from all four sampled elephants",
    focal_polymorphic: "the two sampled mammoth records differ",
    shared_with_contrast: "the mammoth base also occurs in a sampled elephant",
    focal_missing: "no comparable mammoth base",
  };
  return (
    <aside className="drawer" role="dialog" aria-modal="false" aria-labelledby="site-title">
      <div className="drawer-head">
        <div>
          <h3 id="site-title">{g.gene}, alignment column {d.column}</h3>
          <p className="small muted" style={{ margin: 0 }}>Nucleotide columns {3 * col0 + 1}–{3 * col0 + 3} of the codon alignment</p>
        </div>
        <button ref={closeRef} className="btn" onClick={onClose} aria-label="Close site details">Close</button>
      </div>
      <div className="table-wrap">
        <table>
          <caption className="visually-hidden">Observed residues and codons at this column</caption>
          <thead><tr><th>Record</th><th>AA</th><th>Codon</th><th className="num">Residue</th><th title="1-based genomic coordinates in this record">Position</th></tr></thead>
          <tbody>
            {d.rows.map((r) => (
              <tr key={r.accession}>
                <td><SpecimenName accession={r.accession} short /></td>
                <td className="mono">{r.residue === "-" ? "gap" : r.residue}</td>
                <td className="mono">{r.codon === "---" ? "gap" : r.codon}{/[^ACGT-]/.test(r.codon) ? <span className="tag tag-warn" style={{ marginLeft: 4 }}>ambiguous</span> : null}</td>
                <td className="num">{r.residueIndex ?? "–"}</td>
                <td className="mono small">{r.genomic ? `${r.genomic[0]}–${r.genomic[2]} (${r.strand === 1 ? "+" : "−"})` : "–"}</td>
              </tr>
            ))}
          </tbody>
        </table>
      </div>
      <p className="small" style={{ marginTop: 12 }}>
        {d.states.length > 1 ? `${d.states.length} amino-acid states observed: ${d.states.join(", ")}.` : `Amino acid conserved (${d.states[0] ?? "gap"}) across the records with a residue.`}
      </p>
      <h4 style={{ margin: "16px 0 6px" }}>Variable nucleotide positions (from variants.tsv)</h4>
      {vars.state === "loading" && <p className="small muted">Loading variant table…</p>}
      {vars.state === "error" && <ErrorState title="Variant table unavailable" message={vars.message} retry={vars.retry} />}
      {vars.state === "ready" && (classes.length === 0 ? <p className="small muted">No nucleotide position in this codon varies.</p> : (
        <ul className="small" style={{ paddingLeft: 18 }}>
          {classes.map((c) => (
            <li key={c.pos}>Codon position {c.pos}: {c.cls === "uncertain" ? "class uncertain (gap or ambiguity present)" : c.cls}; reference coordinate <span className="mono">{c.refPos}</span>; {patternText[c.pattern] ?? c.pattern}</li>
          ))}
        </ul>
      ))}
      <h4 style={{ margin: "16px 0 6px" }}>Provenance</h4>
      <ul className="small" style={{ paddingLeft: 18 }}>
        {g.accessions.map((a) => (
          <li key={a}><a href={`https://www.ncbi.nlm.nih.gov/nuccore/${a}`} target="_blank" rel="noreferrer" className="mono">{a}</a> {rec[a]?.common_name}: CDS <span className="mono">{g.location[a]}</span>, 3′ end {g.stop_status[a]}</li>
        ))}
      </ul>
      <p className="small muted">Genomic coordinates are 1-based, inclusive, in each record's own numbering; on the − strand the codon reads from the higher coordinate down.</p>
    </aside>
  );
}
