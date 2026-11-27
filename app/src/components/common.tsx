import { createContext, useContext, useMemo, useState, type ReactNode } from "react";
import type { Bundle, RecordRow } from "../lib/types";
import { recordIndex } from "../lib/science";

// ------------------------------------------------------------------ bundle context

interface Ctx { bundle: Bundle; rec: Record<string, RecordRow> }
const BundleCtx = createContext<Ctx | null>(null);

export function BundleProvider({ bundle, children }: { bundle: Bundle; children: ReactNode }) {
  const value = useMemo(() => ({ bundle, rec: recordIndex(bundle.records) }), [bundle]);
  return <BundleCtx.Provider value={value}>{children}</BundleCtx.Provider>;
}

export function useBundle(): Ctx {
  const c = useContext(BundleCtx);
  if (!c) throw new Error("useBundle outside provider");
  return c;
}

// ------------------------------------------------------------------ states

export function Loading({ what }: { what: string }) {
  return (
    <div role="status" aria-live="polite" className="state" style={{ borderStyle: "solid" }}>
      <h3>Loading {what}</h3>
      <div className="skeleton" style={{ width: "80%" }} />
      <div className="skeleton" style={{ width: "60%" }} />
    </div>
  );
}

export function ErrorState({ title, message, retry }: { title: string; message: string; retry?: () => void }) {
  return (
    <div role="alert" className="state state-error">
      <h3>{title}</h3>
      <p>{message}</p>
      {retry && <button className="btn btn-primary" onClick={retry}>Try again</button>}
    </div>
  );
}

export function Empty({ title, children }: { title: string; children?: ReactNode }) {
  return (
    <div className="state" role="status">
      <h3>{title}</h3>
      {children}
    </div>
  );
}

// ------------------------------------------------------------------ species & specimen labels

export function Swatch({ group }: { group: string }) {
  return <span className={`sw g-${group}`} aria-hidden="true" />;
}

export function SpecimenName({ accession, short = false }: { accession: string; short?: boolean }) {
  const { rec } = useBundle();
  const r = rec[accession];
  if (!r) return <span className="mono">{accession}</span>;
  return (
    <span className={`g-${r.group}`} style={{ whiteSpace: "nowrap" }}>
      <Swatch group={r.group} />
      {short ? r.common_name.replace("African savanna elephant", "African elephant") : r.common_name}{" "}
      <span className="mono muted">{accession}</span>
    </span>
  );
}

export function SpecimenLabel({ r }: { r: RecordRow }) {
  const excluded = r.role === "excluded_duplicate";
  const roleText: Record<string, string> = {
    analysis: r.group === "outgroup" ? "Outgroup (roots the tree)" : "In analysis",
    excluded_duplicate: `Excluded: same individual as ${r.identical_to || "another record"}`,
    sensitivity: "Outgroup sensitivity test only",
  };
  const ref = r.reference_doi
    ? <a href={`https://doi.org/${r.reference_doi}`} target="_blank" rel="noreferrer">doi:{r.reference_doi}</a>
    : <span>{r.reference_text || "No publication listed"}</span>;
  return (
    <article className={`label-card g-${r.group}${excluded ? " excluded" : ""}`} aria-label={`${r.common_name} ${r.accession}`}>
      <div className="sp">{r.species}</div>
      <div className="cn">{r.common_name}</div>
      <div className="acc"><a href={r.ncbi_url} target="_blank" rel="noreferrer">{r.accession}</a></div>
      <dl>
        <dt>Length</dt><dd>{r.length_bp.toLocaleString("en")} bp, {r.topology}</dd>
        <dt>Status</dt><dd>{roleText[r.role] ?? r.role}</dd>
        {r.derived_from && <><dt>Source</dt><dd>RefSeq of <span className="mono">{r.derived_from}</span>{r.derived_from_identical ? ", identical" : ""}</dd></>}
        <dt>Ambiguous</dt><dd>{r.ambiguous_bases} base{r.ambiguous_bases === 1 ? "" : "s"}</dd>
        <dt>Study</dt><dd>{ref}</dd>
      </dl>
    </article>
  );
}

// ------------------------------------------------------------------ small controls

export function Segmented<T extends string>({ value, options, onChange, label }:
  { value: T; options: { value: T; label: string }[]; onChange: (v: T) => void; label: string }) {
  return (
    <div className="seg" role="group" aria-label={label}>
      {options.map((o) => (
        <button key={o.value} type="button" aria-pressed={o.value === value} onClick={() => onChange(o.value)}>{o.label}</button>
      ))}
    </div>
  );
}

export function SectionHead({ title, children, actions, id }: { title: string; children?: ReactNode; actions?: ReactNode; id?: string }) {
  return (
    <div className="section-head">
      <div>
        <h2 id={id}>{title}</h2>
        {children && <p>{children}</p>}
      </div>
      {actions && <div className="controls" style={{ margin: 0 }}>{actions}</div>}
    </div>
  );
}

export function FileLink({ path, children }: { path: string; children?: ReactNode }) {
  return <a href={`./data/files/${path}`} download>{children ?? path}</a>;
}

/** Sortable table: rows are plain objects; columns declare how to render and sort. */
export interface Col<T> { key: string; label: string; num?: boolean; render?: (r: T) => ReactNode; sort?: (r: T) => number | string }

export function SortTable<T>({ rows, cols, caption, initial, onRowClick, rowKey, maxRows }:
  { rows: T[]; cols: Col<T>[]; caption: string; initial?: { key: string; dir: 1 | -1 };
    onRowClick?: (r: T) => void; rowKey: (r: T) => string; maxRows?: number }) {
  const [sort, setSort] = useState(initial ?? { key: cols[0].key, dir: 1 as 1 | -1 });
  const col = cols.find((c) => c.key === sort.key) ?? cols[0];
  const get = col.sort ?? ((r: T) => (r as Record<string, unknown>)[col.key] as number | string);
  const sorted = [...rows].sort((a, b) => {
    const x = get(a), y = get(b);
    return (x < y ? -1 : x > y ? 1 : 0) * sort.dir;
  });
  const shown = maxRows ? sorted.slice(0, maxRows) : sorted;
  return (
    <div className="table-wrap">
      <table>
        <caption className="visually-hidden">{caption}</caption>
        <thead>
          <tr>
            {cols.map((c) => (
              <th key={c.key} className={c.num ? "num" : undefined}
                aria-sort={sort.key === c.key ? (sort.dir === 1 ? "ascending" : "descending") : "none"}>
                <button className="sort" onClick={() => setSort({ key: c.key, dir: sort.key === c.key ? (-sort.dir as 1 | -1) : 1 })}>
                  {c.label}<span aria-hidden="true">{sort.key === c.key ? (sort.dir === 1 ? "▲" : "▼") : ""}</span>
                </button>
              </th>
            ))}
          </tr>
        </thead>
        <tbody>
          {shown.map((r) => (
            <tr key={rowKey(r)} className={onRowClick ? "clickable" : undefined}
              onClick={onRowClick ? () => onRowClick(r) : undefined}
              onKeyDown={onRowClick ? (e) => { if (e.key === "Enter") onRowClick(r); } : undefined}
              tabIndex={onRowClick ? 0 : undefined}>
              {cols.map((c) => (
                <td key={c.key} className={c.num ? "num" : undefined}>
                  {c.render ? c.render(r) : String((r as Record<string, unknown>)[c.key] ?? "")}
                </td>
              ))}
            </tr>
          ))}
        </tbody>
      </table>
    </div>
  );
}
