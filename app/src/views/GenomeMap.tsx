import { useMemo, useState } from "react";
import { Segmented, SectionHead, SortTable, useBundle } from "../components/common";
import { arcPath, assignLanes } from "../lib/science";
import { href, navigate } from "../lib/route";
import type { Feature } from "../lib/types";

const TYPE_LABEL: Record<string, string> = { CDS: "Protein-coding gene", rRNA: "Ribosomal RNA", tRNA: "Transfer RNA", "D-loop": "Control region (D-loop)", misc_feature: "Other feature", rep_origin: "Replication origin" };

interface Seg { f: Feature; key: string; start: number; end: number; strand: number }

export function GenomeMapView() {
  const { bundle: b } = useBundle();
  const ref = b.reference;
  const L = ref.length;
  const [mode, setMode] = useState<"circular" | "linear">("circular");
  const [hover, setHover] = useState<Seg | null>(null);

  // One arc per location part; parts of a join that crosses the origin are drawn separately.
  const segs = useMemo(() => {
    const all: Seg[] = ref.features.flatMap((f, i) => f.parts.map((p, j) => ({ f, key: `${i}.${j}`, start: p[0], end: p[1], strand: p[2] })));
    const plus = assignLanes(all.filter((s) => s.strand === 1));
    const minus = assignLanes(all.filter((s) => s.strand === -1));
    return { plus, minus };
  }, [ref]);

  const open = (f: Feature) => { if (f.gene && b.genes.includes(f.gene)) navigate("alignment", { gene: f.gene }); };
  const labelOf = (f: Feature) => (f.type === "CDS" ? (f.gene ?? f.name) : f.name);

  const featureRows = ref.features.map((f, i) => ({ ...f, i, start: f.parts[0][0], end: f.parts[f.parts.length - 1][1] }));

  return (
    <>
      <SectionHead title="Genome map" actions={<Segmented label="Map style" value={mode} onChange={setMode}
        options={[{ value: "circular", label: "Circular" }, { value: "linear", label: "Linear" }]} />}>
        Features of the reference record <a className="mono" href={`https://www.ncbi.nlm.nih.gov/nuccore/${ref.accession}`}>{ref.accession}</a> (woolly
        mammoth, {L.toLocaleString("en")} bp), drawn from its GenBank coordinates. Select a protein-coding gene to open its alignment.
      </SectionHead>
      <div className="genome-layout">
        <div>
          {mode === "circular"
            ? <Circular segs={segs} L={L} hover={hover} setHover={setHover} open={open} labelOf={labelOf} />
            : <Linear segs={segs} L={L} hover={hover} setHover={setHover} open={open} labelOf={labelOf} />}
          <p className="caption">
            <b>Figure 2.</b> Outer track: features on the forward (+) strand; inner track: reverse (−) strand.
            Overlapping features on the same strand (ATP8/ATP6, ND4L/ND4) are placed in separate lanes. Position 1 is at the top;
            coordinates are 1-based and inclusive, as in GenBank.
          </p>
          <div className="legend" aria-label="Feature types">
            {["CDS", "rRNA", "tRNA", "D-loop"].map((t) => (
              <span key={t}><svg width="12" height="10" aria-hidden="true"><rect className={`ftype-${t}`} width="12" height="10" /></svg> {TYPE_LABEL[t]}</span>
            ))}
          </div>
        </div>
        <div>
          <div className="panel panel-pad" aria-live="polite" style={{ minHeight: 132, marginBottom: 16 }}>
            {hover ? (
              <>
                <h3>{labelOf(hover.f)} <span className="muted small">{TYPE_LABEL[hover.f.type] ?? hover.f.type}</span></h3>
                <dl className="kv" style={{ marginTop: 8 }}>
                  <dt>Product</dt><dd>{hover.f.product || "—"}</dd>
                  <dt>Location</dt><dd className="mono">{hover.f.parts.map((p) => `${p[2] === -1 ? "complement(" : ""}${p[0]}..${p[1]}${p[2] === -1 ? ")" : ""}`).join(", ")}</dd>
                  <dt>Length</dt><dd>{hover.f.parts.reduce((s, p) => s + p[1] - p[0] + 1, 0).toLocaleString("en")} bp</dd>
                  <dt>Strand</dt><dd>{hover.strand === 1 ? "+ (forward)" : "− (reverse)"}</dd>
                </dl>
                {hover.f.gene && b.genes.includes(hover.f.gene) && <a className="btn btn-primary" style={{ marginTop: 12 }} href={href("alignment", { gene: hover.f.gene })}>Open {hover.f.gene} alignment</a>}
              </>
            ) : <p className="muted" style={{ margin: 0 }}>Point at or focus a feature to see its coordinates.</p>}
          </div>
          <h3 style={{ marginBottom: 8 }}>All annotated features</h3>
          <div style={{ maxHeight: 440, overflowY: "auto" }}>
            <SortTable caption="Reference features" rowKey={(r) => String(r.i)} rows={featureRows}
              onRowClick={(r) => open(r)} initial={{ key: "start", dir: 1 }}
              cols={[
                { key: "name", label: "Feature", render: (r) => <span>{labelOf(r)}{r.gene && b.genes.includes(r.gene) ? <span className="tag tag-ok" style={{ marginLeft: 6 }}>aligned</span> : null}</span>, sort: (r) => labelOf(r) },
                { key: "type", label: "Type" },
                { key: "start", label: "Start", num: true },
                { key: "end", label: "End", num: true },
                { key: "strand", label: "Strand", render: (r) => (r.strand === 1 ? "+" : "−") },
              ]} />
          </div>
        </div>
      </div>
    </>
  );
}

interface MapProps {
  segs: { plus: (Seg & { lane: number })[]; minus: (Seg & { lane: number })[] }; L: number;
  hover: Seg | null; setHover: (s: Seg | null) => void; open: (f: Feature) => void; labelOf: (f: Feature) => string;
}

function arcProps(s: Seg, p: MapProps) {
  const clickable = !!s.f.gene;
  return {
    className: `arc ftype-${s.f.type}`, tabIndex: 0, role: clickable ? "button" : "img",
    "aria-label": `${p.labelOf(s.f)}, ${s.f.type}, ${s.start} to ${s.end}, ${s.strand === 1 ? "forward" : "reverse"} strand${clickable ? ". Press Enter to open alignment" : ""}`,
    "aria-pressed": p.hover?.key === s.key ? true : undefined,
    onMouseEnter: () => p.setHover(s), onFocus: () => p.setHover(s),
    onClick: () => p.open(s.f),
    onKeyDown: (e: React.KeyboardEvent) => { if (e.key === "Enter") p.open(s.f); },
    "data-gene": s.f.gene ?? undefined,
  };
}

function Circular(p: MapProps) {
  const R = 210, w = 22;
  const ringR = (strand: number, lane: number) => (strand === 1 ? R + lane * (w + 3) : R - (w + 6) - lane * (w + 3));
  const ticks = Array.from({ length: Math.floor(p.L / 2000) + 1 }, (_, i) => i * 2000 || 1);
  return (
    <svg className="genome-svg" viewBox="-300 -300 600 600" role="group" aria-label={`Circular map of ${p.L} bp reference mitogenome`}>
      <circle className="ring" r={R - 3} />
      <circle className="ring" r={R - 3 - (w + 12) * 2} />
      {ticks.map((t) => {
        const a = ((t - 1) / p.L) * 2 * Math.PI - Math.PI / 2;
        const r0 = R - 3 - (w + 12) * 2, r1 = r0 - 6;
        return (
          <g key={t} className="tick">
            <line x1={r0 * Math.cos(a)} y1={r0 * Math.sin(a)} x2={r1 * Math.cos(a)} y2={r1 * Math.sin(a)} />
            <text x={(r1 - 14) * Math.cos(a)} y={(r1 - 14) * Math.sin(a) + 3} textAnchor="middle">{t === 1 ? "1" : `${t / 1000}k`}</text>
          </g>
        );
      })}
      {[...p.segs.plus, ...p.segs.minus].map((s) => {
        const r0 = ringR(s.strand, s.lane);
        return <path key={s.key} d={arcPath(s.start, s.end, p.L, r0, r0 + w)} {...arcProps(s, p)} />;
      })}
      {[...p.segs.plus, ...p.segs.minus].filter((s) => s.f.type === "CDS" || s.f.type === "rRNA" || s.f.type === "D-loop").map((s) => {
        const mid = (s.start + s.end) / 2;
        const a = ((mid - 1) / p.L) * 2 * Math.PI - Math.PI / 2;
        const outside = s.strand === 1;
        const r = outside ? ringR(1, s.lane) + w + 14 + (s.lane ? 6 : 0) : ringR(-1, s.lane) - 12;
        const txt = p.labelOf(s.f).replace("MT-", "");
        return <text key={`l${s.key}`} className="glabel" x={r * Math.cos(a)} y={r * Math.sin(a) + 3} textAnchor="middle">{txt}</text>;
      })}
      <text textAnchor="middle" y={-6} style={{ fontSize: 15, fontWeight: 600, fill: "var(--ink)" }}>Mammuthus primigenius</text>
      <text textAnchor="middle" y={14} className="mono" style={{ fontSize: 12, fill: "var(--ink-2)" }}>NC_007596.2</text>
      <text textAnchor="middle" y={32} style={{ fontSize: 11, fill: "var(--ink-3)" }}>{p.L.toLocaleString("en")} bp</text>
    </svg>
  );
}

function Linear(p: MapProps) {
  const W = 1000, lh = 18;
  const x = (pos: number) => 10 + ((pos - 1) / p.L) * (W - 20);
  const maxPlus = Math.max(0, ...p.segs.plus.map((s) => s.lane)) + 1;
  const yPlus = (lane: number) => 24 + (maxPlus - 1 - lane) * (lh + 3);
  const axisY = 24 + maxPlus * (lh + 3) + 10;
  const yMinus = (lane: number) => axisY + 14 + lane * (lh + 3);
  const H = axisY + 60;
  return (
    <div style={{ overflowX: "auto" }}>
      <svg viewBox={`0 0 ${W} ${H}`} style={{ minWidth: 760, width: "100%" }} role="group" aria-label="Linear feature map">
        <text x={10} y={14} className="small" style={{ fill: "var(--ink-3)", fontSize: 11 }}>+ strand</text>
        {p.segs.plus.map((s) => <rect key={s.key} x={x(s.start)} y={yPlus(s.lane)} width={Math.max(1, x(s.end + 1) - x(s.start))} height={lh} {...arcProps(s, p)} />)}
        <line x1={10} x2={W - 10} y1={axisY} y2={axisY} stroke="var(--rule-strong)" />
        {Array.from({ length: Math.floor(p.L / 1000) + 1 }, (_, i) => i * 1000 || 1).map((t) => (
          <g key={t} className="tick"><line x1={x(t)} x2={x(t)} y1={axisY - 3} y2={axisY + 3} />
            {t % 2000 === 0 || t === 1 ? <text x={x(t)} y={axisY + 12} textAnchor="middle">{t === 1 ? 1 : `${t / 1000}k`}</text> : null}</g>
        ))}
        {p.segs.minus.map((s) => <rect key={s.key} x={x(s.start)} y={yMinus(s.lane)} width={Math.max(1, x(s.end + 1) - x(s.start))} height={lh} {...arcProps(s, p)} />)}
        <text x={10} y={H - 6} style={{ fill: "var(--ink-3)", fontSize: 11 }}>− strand</text>
        {[...p.segs.plus, ...p.segs.minus].filter((s) => s.f.type === "CDS").map((s) => (
          <text key={`t${s.key}`} className="glabel" x={(x(s.start) + x(s.end)) / 2} y={(s.strand === 1 ? yPlus(s.lane) : yMinus(s.lane)) + 12} textAnchor="middle" style={{ fill: "var(--paper)" }}>
            {(s.f.gene ?? "").replace("MT-", "")}
          </text>
        ))}
      </svg>
    </div>
  );
}
