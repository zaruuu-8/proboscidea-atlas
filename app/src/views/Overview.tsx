import { PipelineMap } from "../components/PipelineMap";
import { TreeView } from "../components/TreeView";
import { SectionHead, SpecimenLabel, useBundle } from "../components/common";
import { href } from "../lib/route";
import { fmtPct, fmtSupport, GROUP_LABEL } from "../lib/science";
import type { Bundle, TreeResult } from "../lib/types";

const PAIRS = ["mammoth+asian", "mammoth+african", "asian+african"] as const;

/** The pairing of the three elephantid groups that a tree recovers, if any. Read from computed queries. */
export function recoveredPair(t: TreeResult) {
  return t.queries.find((q) => (PAIRS as readonly string[]).includes(q.query) && q.monophyletic) ?? null;
}

export function pairLabel(query: string) {
  const name: Record<string, string> = { mammoth: "woolly mammoth", asian: "Asian elephant", african: "African elephant" };
  return query.split("+").map((g) => name[g] ?? GROUP_LABEL[g]).join(" + ");
}

export function headline(b: Bundle) {
  const ml = recoveredPair(b.trees.concatenated);
  const perGene = b.trees.per_gene.map((g) => recoveredPair(g)?.query ?? "unresolved");
  const agree = ml ? perGene.filter((q) => q === ml.query).length : 0;
  const dug = recoveredPair(b.trees.sensitivity_dugong);
  return { ml, agree, nGenes: perGene.length, dug, perGene };
}

export function Overview() {
  const { bundle: b } = useBundle();
  const h = headline(b);
  const conc = b.trees.concatenated;
  const ident = (ga: string, gb: string) => {
    const recs = (g: string) => b.records.filter((r) => r.group === g && r.role === "analysis").map((r) => r.accession);
    const rows = b.identity.filter((r) => r.scope === "concatenated" && r.level === "nt" &&
      ((recs(ga).includes(r.a) && recs(gb).includes(r.b)) || (recs(gb).includes(r.a) && recs(ga).includes(r.b))));
    const vals = rows.map((r) => r.identity ?? NaN);
    return { min: Math.min(...vals), max: Math.max(...vals), n: rows.length, denom: rows[0]?.n_compared };
  };
  const range = (x: { min: number; max: number }) => (fmtPct(x.min, 2) === fmtPct(x.max, 2) ? fmtPct(x.min, 2) : `${fmtPct(x.min, 2)}–${fmtPct(x.max, 2)}`);
  const ma = ident("mammoth", "asian"), mf = ident("mammoth", "african"), af = ident("asian", "african");
  const shown = b.records.filter((r) => r.role !== "sensitivity");
  const dugong = b.records.find((r) => r.role === "sensitivity");

  return (
    <>
      <section className="hero section" aria-labelledby="q">
        <div>
          <h1 id="q" className="visually-hidden">Research question</h1>
          <p className="question">{b.question}</p>
          <div className="finding">
            {h.ml ? (
              <p className="claim">
                The concatenated maximum-likelihood tree groups the sampled {pairLabel(h.ml.query)} records
                ({fmtSupport(h.ml.support)}), with {h.agree} of {h.nGenes} single-gene trees recovering the same pairing.
              </p>
            ) : (
              <p className="claim">The concatenated tree does not resolve the three elephantid lineages.</p>
            )}
            <p>
              Across {conc.n_sites?.toLocaleString("en")} aligned coding sites ({conc.parsimony_informative} parsimony-informative),
              mammoth and Asian elephant records share {range(ma)} nucleotide identity,
              mammoth and African {range(mf)}, Asian and African {range(af)}.
              {h.dug && <> Rooting with the distant dugong instead of the mastodon keeps the same pairing but lowers its support to {fmtSupport(h.dug.support)}.</>}
            </p>
            <p className="small muted">
              Support values measure how consistently these data favour a split; they are not probabilities that the grouping is true.
              <a href={href("evolution")} style={{ marginLeft: 6 }}>Inspect the trees</a>
            </p>
          </div>
        </div>
        <div className="panel panel-pad">
          <h2 style={{ fontSize: 17, marginBottom: 8 }}>Concatenated ML tree, 13 genes</h2>
          <TreeView tree={conc.tree} title="Concatenated maximum-likelihood tree" compact />
          <p className="caption">
            <b>Figure 1.</b> IQ-TREE 2, gene-partitioned ModelFinder models, rooted on the mastodon. Node labels:
            SH-aLRT / ultrafast bootstrap (%, 1000 replicates each). Mitochondrial DNA is maternally inherited, so this is one
            locus' history, not a species tree.
          </p>
        </div>
      </section>

      <section className="section" aria-labelledby="pipe">
        <SectionHead id="pipe" title="How the result was produced">
          Each stage shows the counts it actually produced in run <span className="mono">{b.run_id}</span>. Select a stage for its evidence.
        </SectionHead>
        <PipelineMap nodes={b.pipeline} />
      </section>

      <section className="section" aria-labelledby="spec">
        <SectionHead id="spec" title="Specimens">
          Version-pinned NCBI records. One record per individual: NC_005129.2 is the curated copy of DQ316068.1, so the latter is excluded
          and a second, independent Asian elephant (EF588275.2) is used instead.
        </SectionHead>
        <div className="specimens">
          {shown.map((r) => <SpecimenLabel key={r.accession} r={r} />)}
        </div>
        {dugong && <p className="small muted" style={{ marginTop: 12 }}>
          Also used, for the outgroup sensitivity test only: {dugong.common_name} <a className="mono" href={dugong.ncbi_url}>{dugong.accession}</a>.
        </p>}
      </section>

      <section className="section limits" aria-label="Scope of the evidence">
        <div>
          <h2 style={{ fontSize: 18, marginBottom: 8 }}>What these data can show</h2>
          <ul>
            <li>Observed nucleotide and amino-acid differences among the sampled records, each traceable to a GenBank coordinate.</li>
            <li>Which grouping the 13 mitochondrial protein-coding genes favour, and how strongly, under a stated model.</li>
            <li>How much single genes disagree, and how sensitive the result is to the choice of outgroup.</li>
          </ul>
        </div>
        <div>
          <h2 style={{ fontSize: 18, marginBottom: 8 }}>What they cannot show</h2>
          <ul>
            <li>A species tree: mtDNA is one maternally inherited locus and can differ from the nuclear genome's history.</li>
            <li>Population-level facts: two individuals per species cannot show that a state is fixed in a species.</li>
            <li>Function, cold adaptation or anything about de-extinction. No divergence dates: no calibrations were used.</li>
          </ul>
        </div>
      </section>
    </>
  );
}
