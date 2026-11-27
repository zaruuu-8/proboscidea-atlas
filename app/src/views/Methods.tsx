import { ErrorState, Loading, SectionHead, SortTable, SpecimenName, useBundle, FileLink } from "../components/common";
import { useJSON } from "../lib/data";
import type { FileEntry, GeneRow } from "../lib/types";

export function MethodsView() {
  const { bundle: b } = useBundle();
  const files = useJSON<FileEntry[]>("files/index.json");
  const conc = b.trees.concatenated;
  const flagged = b.genes_table.filter((g) => g.issues || g.stop_status.startsWith("transl_except"));
  return (
    <>
      <SectionHead title="Methods and evidence">
        How every number in this atlas was produced, from which records, with which software. Run <span className="mono">{b.run_id}</span>, generated {b.generated_utc}.
      </SectionHead>

      <section className="section three-col" aria-label="Pipeline steps">
        <div>
          <h3>1. Records</h3>
          <p className="small">GenBank flat files were downloaded with NCBI EFetch (rate-limited to under 3 requests per second), pinned to accession.version and stored with SHA-256 hashes. The analysis reads only this cached snapshot. RefSeq records were compared with the GenBank records they were derived from; identical sequences are treated as one individual.</p>
        </div>
        <div>
          <h3>2. Genes</h3>
          <p className="small">The 13 protein-coding CDS were taken from each record's feature table by standardised gene name, respecting strand, joins and <span className="mono">codon_start</span>, and translated with NCBI table {b.parameters.genetic_code} (vertebrate mitochondrial). Incomplete stop codons (T, TA) are excluded; translations were checked against GenBank's own <span className="mono">/translation</span>.</p>
        </div>
        <div>
          <h3>3. Alignment and trees</h3>
          <p className="small">Proteins aligned with MAFFT ({String(b.parameters.mafft_args)}); codons threaded back so gaps never break a codon. Concatenated codon alignment ({conc.n_sites?.toLocaleString("en")} sites) analysed with IQ-TREE ({b.tools.iqtree.split(" for ")[0]}), gene partitions, ModelFinder, {b.parameters.ufboot} UFBoot and {b.parameters.sh_alrt} SH-aLRT replicates, seed {b.parameters.iqtree_seed}, one thread.</p>
        </div>
      </section>

      <section className="section" aria-labelledby="recs">
        <SectionHead id="recs" title="Records" actions={<FileLink path="records.tsv"><span className="btn">Download records.tsv</span></FileLink>} />
        <SortTable caption="Records and provenance" rows={b.records} rowKey={(r) => r.accession}
          cols={[
            { key: "accession", label: "Record", render: (r) => <SpecimenName accession={r.accession} /> },
            { key: "role", label: "Role" },
            { key: "length_bp", label: "Length", num: true, render: (r) => r.length_bp.toLocaleString("en") },
            { key: "ambiguous_bases", label: "Ambig.", num: true },
            { key: "identical_to", label: "Identical to", render: (r) => <span className="mono">{r.identical_to || "–"}</span> },
            { key: "derived_from", label: "RefSeq source", render: (r) => r.derived_from ? <span className="mono">{r.derived_from} {r.derived_from_identical ? "(identical)" : "(differs)"}</span> : "–" },
            { key: "reference_doi", label: "Study", render: (r) => r.reference_doi ? <a href={`https://doi.org/${r.reference_doi}`}>{r.reference_doi}</a> : <span className="small">{r.reference_text}</span> },
            { key: "sha256", label: "Sequence SHA-256", render: (r) => <span className="mono small" title={r.sha256}>{r.sha256.slice(0, 12)}…</span> },
          ]} />
      </section>

      <section className="section" aria-labelledby="qc">
        <SectionHead id="qc" title="Extraction QC" actions={<FileLink path="genes.tsv"><span className="btn">Download genes.tsv</span></FileLink>}>
          {b.genes_table.length} CDS extracted; {b.genes_table.filter((g) => g.genbank_translation_check === "match").length} translations identical to GenBank. {b.genes.length} of 13 genes included.
          Rows needing attention:
        </SectionHead>
        <SortTable<GeneRow> caption="CDS with notes" rows={flagged} rowKey={(r) => r.accession + r.gene}
          cols={[
            { key: "gene", label: "Gene" },
            { key: "accession", label: "Record", render: (r) => <span className="mono">{r.accession}</span> },
            { key: "location", label: "Location", render: (r) => <span className="mono small">{r.location}</span> },
            { key: "stop_status", label: "3′ end", render: (r) => <span className="mono small">{r.stop_status}</span> },
            { key: "issues", label: "Note", render: (r) => r.issues || (r.stop_status.startsWith("transl_except") ? "Stop declared by /transl_except; 6 nt later than in the other African elephant record" : "") },
          ]} />
        <div className="notice"><p><b>MT-ND4 in both mammoth records</b> ends with AGA (a stop codon in table 2) where every elephant and the mastodon has GGA (Gly), so the annotated mammoth protein is 4 residues shorter (NC_007596.2:11529–11531). It appears as terminal gaps in the alignment. G→A is the typical ancient-DNA damage change, but two independently sequenced specimens share it. No functional inference is made.</p></div>
        <div className="notice"><p><b>Annotation boundaries in NC_000934.1.</b> MT-ND5 is annotated from an ATA codon 9 nt upstream of the start used in every other record (3 extra residues), and MT-ND3 ends 6 nt later through a <span className="mono">/transl_except</span>. The second African elephant record (DQ316069.1) agrees with the other species. These show as terminal gaps and are excluded from identity denominators.</p></div>
      </section>

      <section className="section two-col" aria-label="Software and limitations">
        <div>
          <h3 style={{ marginBottom: 8 }}>Software</h3>
          <dl className="kv">
            {Object.entries(b.tools).map(([k, v]) => <div key={k} style={{ display: "contents" }}><dt>{k}</dt><dd className="mono small">{v}</dd></div>)}
          </dl>
          <h3 style={{ margin: "24px 0 8px" }}>Reproduce</h3>
          <pre className="mono small panel panel-pad" style={{ overflowX: "auto", margin: 0 }}>{`make setup        # uv env, IQ-TREE 2.4.0 (checksummed), npm packages
make fetch-offline  # verify the committed GenBank snapshot
make analyze      # rebuild every artifact in this atlas
make verify       # second run must be byte-identical
make test`}</pre>
        </div>
        <div>
          <h3 style={{ marginBottom: 8 }}>Limitations</h3>
          <ul className="small" style={{ paddingLeft: 18 }}>
            <li>Mitochondrial DNA is a single, maternally inherited locus. Its tree can differ from the species history (incomplete lineage sorting, hybridisation; elephantid nuclear genomes show admixture).</li>
            <li>Two individuals per species. “Distinct in sampled mammoths” does not mean fixed in the species.</li>
            <li>Ancient-DNA records may contain post-mortem damage; consensus sequences from the original studies are used as published.</li>
            <li>Overlapping genes (ATP8/ATP6, ND4L/ND4) contribute a few nucleotides twice to the concatenated alignment.</li>
            <li>Support values (SH-aLRT, UFBoot) are not probabilities of truth. No divergence dates: no calibrations were used.</li>
            <li>No functional, adaptive or phenotypic interpretation of any difference is made.</li>
          </ul>
        </div>
      </section>

      <section className="section" aria-labelledby="dl">
        <SectionHead id="dl" title="Downloads">Every file published with this atlas, with its SHA-256. These are the same files the tests check.</SectionHead>
        {files.state === "loading" && <Loading what="file index" />}
        {files.state === "error" && <ErrorState title="File index unavailable" message={files.message} retry={files.retry} />}
        {files.state === "ready" && (
          <div style={{ maxHeight: 420, overflowY: "auto" }}>
            <SortTable<FileEntry> caption="Downloadable artifacts" rows={files.data} rowKey={(r) => r.path}
              cols={[
                { key: "path", label: "File", render: (r) => <FileLink path={r.path} /> },
                { key: "bytes", label: "Size", num: true, render: (r) => `${(r.bytes / 1024).toFixed(1)} KB` },
                { key: "sha256", label: "SHA-256", render: (r) => <span className="mono small">{r.sha256.slice(0, 16)}…</span> },
              ]} />
          </div>
        )}
      </section>
    </>
  );
}
