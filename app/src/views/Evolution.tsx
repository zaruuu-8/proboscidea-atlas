import { useState } from "react";
import { TreeView } from "../components/TreeView";
import { FileLink, Segmented, SectionHead, SortTable, useBundle } from "../components/common";
import { fmtSupport, GROUP_LABEL } from "../lib/science";
import type { Route } from "../lib/route";
import { navigate } from "../lib/route";
import type { TreeResult } from "../lib/types";
import { recoveredPair, pairLabel } from "./Overview";

export function EvolutionView({ route }: { route: Route }) {
  const { bundle: b } = useBundle();
  const t = b.trees;
  const options: { id: string; label: string; tree: TreeResult; file: string }[] = [
    { id: "ml", label: "Concatenated ML (primary)", tree: t.concatenated, file: "tree.nwk" },
    { id: "nj", label: "Neighbor-joining baseline", tree: t.nj, file: "tree_nj.nwk" },
    { id: "dugong", label: "Dugong-rooted sensitivity", tree: t.sensitivity_dugong, file: "sensitivity/tree_dugong.nwk" },
    ...t.per_gene.map((g) => ({ id: g.gene, label: `${g.gene} only`, tree: g as TreeResult, file: `trees/per_gene/${g.gene}.rooted.nwk` })),
  ];
  const id = options.some((o) => o.id === route.params.get("tree")) ? route.params.get("tree")! : "ml";
  const cur = options.find((o) => o.id === id)!;
  const [clado, setClado] = useState(false);
  const isNJ = id === "nj";
  const qs = cur.tree.queries;

  return (
    <>
      <SectionHead title="Evolution" actions={<>
        <label>Tree <select value={id} onChange={(e) => navigate("evolution", { tree: e.target.value })}>
          {options.map((o) => <option key={o.id} value={o.id}>{o.label}</option>)}
        </select></label>
        <Segmented label="Branch lengths" value={clado ? "c" : "p"} onChange={(v) => setClado(v === "c")}
          options={[{ value: "p", label: "To scale" }, { value: "c", label: "Topology only" }]} />
      </>}>
        Trees inferred from the 13 mitochondrial protein-coding genes. Nothing here forces a topology: groupings below are checked on each inferred tree.
      </SectionHead>
      <div className="two-col">
        <div className="panel panel-pad">
          <h3 style={{ marginBottom: 8 }}>{cur.label}</h3>
          <TreeView tree={cur.tree.tree} title={cur.label} cladogram={clado} showSupport={!isNJ} />
          <p className="caption">
            <b>Figure 4.</b> {cur.tree.method}. {clado ? "Cladogram: horizontal positions show branching order only." : "Branch lengths in substitutions per site."}{" "}
            {isNJ ? "No support values were computed for the baseline." : "Node labels: SH-aLRT / ultrafast bootstrap, % of 1000 replicates each, as reported by IQ-TREE."}{" "}
            Rooted on <span className="mono">{cur.tree.outgroup}</span>; the root position is set by the outgroup, not inferred.
          </p>
          <p className="small controls" style={{ margin: 0 }}><FileLink path={cur.file}>Download Newick</FileLink>{id === "ml" && <><FileLink path="trees/concatenated.codon.fasta">Concatenated alignment</FileLink><FileLink path="trees/partitions.nex">Partition file</FileLink><FileLink path="trees/concat.iqtree">IQ-TREE report</FileLink></>}</p>
        </div>
        <div>
          <div className="panel panel-pad">
            <h3 style={{ marginBottom: 8 }}>Groupings in this tree</h3>
            <div className="table-wrap">
              <table>
                <caption className="visually-hidden">Monophyly of groups in the selected tree</caption>
                <thead><tr><th>Group</th><th>Recovered as a clade?</th><th>Support</th></tr></thead>
                <tbody>
                  {qs.map((q) => (
                    <tr key={q.query}>
                      <td>{q.query.split("+").map((g) => GROUP_LABEL[g] ?? (g === "elephantids" ? "All elephantids" : g)).join(" + ")}</td>
                      <td>{q.monophyletic ? "Yes" : "No"}</td>
                      <td className="mono small">{q.monophyletic ? (q.query === "elephantids" ? "root edge (no test)" : isNJ ? "not computed" : fmtSupport(q.support)) : "–"}</td>
                    </tr>
                  ))}
                </tbody>
              </table>
            </div>
            <dl className="kv" style={{ marginTop: 16 }}>
              {(cur.tree.best_model_bic || cur.tree.model) && <><dt>Model (BIC)</dt><dd className="mono small" style={{ wordBreak: "break-word" }}>{cur.tree.best_model_bic ?? cur.tree.model}</dd></>}
              {cur.tree.log_likelihood != null && <><dt>Log-likelihood</dt><dd className="mono">{cur.tree.log_likelihood}</dd></>}
              {cur.tree.n_sites != null && <><dt>Sites</dt><dd>{cur.tree.n_sites.toLocaleString("en")} ({cur.tree.parsimony_informative} parsimony-informative)</dd></>}
              {cur.tree.seed != null && <><dt>Seed / threads</dt><dd className="mono">{cur.tree.seed} / 1</dd></>}
              {cur.tree.rf_vs_ml && <><dt>RF distance to ML</dt><dd>{cur.tree.rf_vs_ml.rf} of max {cur.tree.rf_vs_ml.max_rf}</dd></>}
              {cur.tree.rf_vs_ml_shared_taxa && <><dt>RF to ML (shared taxa)</dt><dd>{cur.tree.rf_vs_ml_shared_taxa.rf} of max {cur.tree.rf_vs_ml_shared_taxa.max_rf} on {cur.tree.rf_vs_ml_shared_taxa.n_shared_leaves} taxa</dd></>}
            </dl>
            {id === "dugong" && <p className="small" style={{ marginTop: 12 }}>The dugong branch is far longer than any ingroup branch (drawn broken). A distant outgroup adds noise at the root, which is the expected reason the mammoth + Asian node loses support here.</p>}
            {cur.tree.command && <details className="small" style={{ marginTop: 12 }}><summary>IQ-TREE command</summary><code style={{ wordBreak: "break-all" }}>{cur.tree.command}</code></details>}
          </div>
        </div>
      </div>
      <PerGene />
    </>
  );
}

function PerGene() {
  const { bundle: b } = useBundle();
  const rows = b.trees.per_gene.map((g) => {
    const p = recoveredPair(g);
    return { gene: g.gene, pair: p ? pairLabel(p.query) : "unresolved", sh: p?.support?.sh_alrt ?? null, uf: p?.support?.ufboot ?? null,
      pi: g.parsimony_informative ?? 0, model: g.model ?? "", rf: g.rf_vs_concatenated.rf, query: p?.query ?? "" };
  });
  const ml = recoveredPair(b.trees.concatenated);
  const counts = rows.reduce<Record<string, number>>((m, r) => ({ ...m, [r.pair]: (m[r.pair] ?? 0) + 1 }), {});
  return (
    <section className="section" aria-labelledby="pg">
      <SectionHead id="pg" title="Do single genes agree?">
        {Object.entries(counts).map(([k, v]) => `${v} genes: ${k}`).join("; ")}. Single mitochondrial genes carry few informative sites for the short internal branch,
        so disagreement with low support is expected; the concatenated analysis pools them.
      </SectionHead>
      <SortTable caption="Per-gene trees" rows={rows} rowKey={(r) => r.gene} initial={{ key: "pi", dir: -1 }}
        onRowClick={(r) => navigate("evolution", { tree: r.gene })}
        cols={[
          { key: "gene", label: "Gene" },
          { key: "pair", label: "Elephantid pairing recovered", render: (r) => <span>{r.pair}{ml && r.query === ml.query ? <span className="tag tag-ok" style={{ marginLeft: 6 }}>same as concatenated</span> : null}</span> },
          { key: "sh", label: "SH-aLRT", num: true, render: (r) => r.sh ?? "–", sort: (r) => r.sh ?? -1 },
          { key: "uf", label: "UFBoot", num: true, render: (r) => r.uf ?? "–", sort: (r) => r.uf ?? -1 },
          { key: "pi", label: "Parsimony-informative sites", num: true },
          { key: "model", label: "Model (BIC)", render: (r) => <span className="mono small">{r.model}</span> },
          { key: "rf", label: "RF to concatenated", num: true },
        ]} />
      <p className="caption"><b>Table 3.</b> One IQ-TREE run per gene (ModelFinder, 1000 UFBoot and SH-aLRT replicates, same seed). Select a row to draw that gene tree.</p>
    </section>
  );
}
