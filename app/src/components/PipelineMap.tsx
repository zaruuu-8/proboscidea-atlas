import { useState } from "react";
import type { PipelineNode } from "../lib/types";
import { href, type View } from "../lib/route";
import { FileLink, Segmented } from "./common";

// Where each stage's evidence lives in the atlas.
const VIEW_FOR: Record<string, { view: View; label: string }> = {
  ncbi: { view: "methods", label: "Records and provenance" },
  cds: { view: "methods", label: "Per-gene extraction QC" },
  orthologs: { view: "genome", label: "Genome map" },
  alignment: { view: "alignment", label: "Alignment explorer" },
  differences: { view: "comparison", label: "Comparison" },
  tree: { view: "evolution", label: "Evolution" },
};

const UNIT: Record<string, string> = {
  ncbi: "records", cds: "CDS", orthologs: "genes", alignment: "alignments", differences: "variable sites", tree: "ML tree",
};

const METRIC_LABEL: Record<string, string> = {
  records_in_manifest: "Records in manifest", provenance_source_records: "RefSeq source records fetched for checks",
  analysis_records: "Records in the analysis", excluded_duplicates: "Excluded duplicate specimens",
  sensitivity_records: "Sensitivity-only records", cds_extracted: "CDS extracted",
  translation_matches_genbank: "Translations identical to GenBank", incomplete_stops: "Incomplete stop codons handled",
  cds_with_ambiguous_codons: "CDS containing an ambiguous base", unassigned_or_duplicated: "Unassigned or duplicated CDS",
  genes_included: "Genes included", genes_excluded: "Genes excluded", aa_columns: "Protein alignment columns",
  codon_alignment_columns: "Codon alignment columns (nt)", aa_columns_with_gaps: "Protein columns with a gap",
  variable_nt_sites: "Variable nucleotide sites (incl. outgroup)", variable_nt_sites_ingroup: "Variable among elephantids",
  variable_aa_columns: "Variable protein columns", sites: "Sites in concatenated alignment",
  parsimony_informative: "Parsimony-informative sites", log_likelihood: "Log-likelihood",
};

export function PipelineMap({ nodes }: { nodes: PipelineNode[] }) {
  const [sel, setSel] = useState<string>(nodes[0]?.id);
  const [mode, setMode] = useState<"map" | "table">("map");
  const node = nodes.find((n) => n.id === sel) ?? nodes[0];
  const W = 980, nw = 140, nh = 84, gap = (W - 8 - nodes.length * nw) / (nodes.length - 1);

  return (
    <div className="pipeline">
      <div className="controls" style={{ justifyContent: "space-between" }}>
        <span className="snapshot">Computed snapshot, not a live job</span>
        <Segmented label="Pipeline display" value={mode} onChange={setMode}
          options={[{ value: "map", label: "Map" }, { value: "table", label: "Table" }]} />
      </div>
      {mode === "map" ? (
        <svg viewBox={`0 0 ${W} ${nh + 8}`} role="group" aria-label="Analysis pipeline. Select a stage to see its counts and evidence.">
          <defs>
            <marker id="arr" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="7" markerHeight="7" orient="auto">
              <path className="pedge-arrow" d="M0,0 L8,4 L0,8 z" />
            </marker>
          </defs>
          {nodes.slice(1).map((n, i) => {
            const x1 = 4 + i * (nw + gap) + nw, x2 = 4 + (i + 1) * (nw + gap);
            return <path key={n.id} className="pedge" d={`M ${x1 + 2} ${nh / 2 + 4} H ${x2 - 4}`} markerEnd="url(#arr)" />;
          })}
          {nodes.map((n, i) => (
            <g key={n.id} className="pnode" transform={`translate(${4 + i * (nw + gap)}, 4)`} tabIndex={0} role="button"
              aria-pressed={n.id === node.id} aria-label={`${n.label}: ${n.outputs} ${UNIT[n.id] ?? ""}`}
              onClick={() => setSel(n.id)} onKeyDown={(e) => { if (e.key === "Enter" || e.key === " ") { e.preventDefault(); setSel(n.id); } }}>
              <rect width={nw} height={nh} rx={3} />
              <text className="title" x={12} y={22}>{n.label}</text>
              <text className="count" x={12} y={52}>{n.outputs.toLocaleString("en")}</text>
              <text className="unit" x={12} y={70}>{UNIT[n.id]}</text>
            </g>
          ))}
        </svg>
      ) : (
        <div className="table-wrap">
          <table>
            <caption className="visually-hidden">Pipeline stages with inputs and outputs</caption>
            <thead><tr><th>Stage</th><th>What it does</th><th className="num">In</th><th className="num">Out</th><th>Evidence file</th></tr></thead>
            <tbody>
              {nodes.map((n) => (
                <tr key={n.id} className="clickable" tabIndex={0} onClick={() => setSel(n.id)} onKeyDown={(e) => e.key === "Enter" && setSel(n.id)}>
                  <td>{n.label}</td><td>{n.detail}</td><td className="num">{n.inputs.toLocaleString("en")}</td>
                  <td className="num">{n.outputs.toLocaleString("en")}</td><td className="mono">{n.evidence}</td>
                </tr>
              ))}
            </tbody>
          </table>
        </div>
      )}
      <div className="panel panel-pad" style={{ marginTop: 12 }} aria-live="polite">
        <div className="section-head" style={{ marginBottom: 8 }}>
          <div><h3>{node.label}</h3><p className="small">{node.detail}</p></div>
          <div className="controls" style={{ margin: 0 }}>
            <a className="btn" href={href(VIEW_FOR[node.id].view)}>Open {VIEW_FOR[node.id].label}</a>
            {!node.evidence.endsWith("/") && <FileLink path={node.evidence}><span className="btn">Download {node.evidence}</span></FileLink>}
          </div>
        </div>
        <dl className="kv">
          {Object.entries(node.metrics).map(([k, v]) => (
            <div key={k} style={{ display: "contents" }}>
              <dt>{METRIC_LABEL[k] ?? k}</dt>
              <dd className="mono">{v === null ? "not reported" : typeof v === "number" ? v.toLocaleString("en") : v}</dd>
            </div>
          ))}
        </dl>
      </div>
    </div>
  );
}
