import { useMemo } from "react";
import type { TreeJson } from "../lib/types";
import { layoutTree, scaleBar } from "../lib/science";
import { useBundle } from "./common";

const GROUP_VAR: Record<string, string> = {
  mammoth: "var(--mammoth)", asian: "var(--asian)", african: "var(--african)",
  outgroup: "var(--outgroup)", distant_outgroup: "var(--distant)",
};

/** Rectangular phylogram. Branch lengths are drawn to scale unless `cladogram` is set.
 *  Support labels are printed exactly as computed by IQ-TREE (never generated here).
 *  `breakLongest` draws the outgroup branch broken when it would dwarf the ingroup. */
export function TreeView({ tree, title, cladogram = false, compact = false, showSupport = true, breakOutgroup = true }:
  { tree: TreeJson; title: string; cladogram?: boolean; compact?: boolean; showSupport?: boolean; breakOutgroup?: boolean }) {
  const { rec } = useBundle();
  // When the root edges (the outgroup edge split at the root) are much longer than anything inside
  // the subtrees, draw them shortened with break marks; their true lengths are printed instead.
  const { drawTree, brokenEdges } = useMemo(() => capRootEdges(tree, cladogram || !breakOutgroup), [tree, cladogram, breakOutgroup]);
  const lay = useMemo(() => layoutTree(drawTree, cladogram), [drawTree, cladogram]);
  const effMax = lay.maxX;
  const xOf = (x: number) => x;
  const rowH = compact ? 22 : 34;
  const labelW = compact ? 190 : 270;
  const W = compact ? 520 : 680;
  const plotW = W - labelW - 24;
  const H = lay.nLeaves * rowH + (cladogram ? 16 : 46);
  const sx = (x: number) => 12 + (effMax > 0 ? (x / effMax) * plotW : 0);
  const sy = (y: number) => 14 + y * rowH;
  const bar = scaleBar(effMax);

  const description = describe(tree, rec);
  return (
    <figure style={{ margin: 0 }}>
      <svg className={`tree-svg${compact ? "" : " tree-lg"}`} viewBox={`0 0 ${W} ${H}`} role="img" aria-label={`${title}. ${description}`}>
        {lay.nodes.map((n) => {
          const isBroken = n.depth === 1 && brokenEdges !== null;
          const x = sx(xOf(n.x));
          const px = sx(n.parentX);
          const y = sy(n.y);
          const r = n.leaf ? rec[n.name ?? ""] : undefined;
          return (
            <g key={n.id}>
              {n.depth > 0 && <path className="branch" d={`M ${px} ${y} H ${x}`} strokeDasharray={isBroken ? "0" : undefined} />}
              {isBroken && (
                <g aria-hidden="true">
                  <rect x={(px + x) / 2 - 5} y={y - 6} width={10} height={12} fill="var(--card)" />
                  <path className="branch" d={`M ${(px + x) / 2 - 6} ${y + 5} l 4 -10 M ${(px + x) / 2 + 2} ${y + 5} l 4 -10`} />
                </g>
              )}
              {!n.leaf && <path className="branch" d={`M ${x} ${sy(Math.min(...n.childYs))} V ${sy(Math.max(...n.childYs))}`} />}
              {!n.leaf && showSupport && n.depth > 0 && n.support && (n.support.sh_alrt != null || n.support.ufboot != null) && (
                <text className="sup" x={x - 4} y={y - 5} textAnchor="end">
                  {n.support.sh_alrt ?? "–"}/{n.support.ufboot ?? "–"}
                </text>
              )}
              {n.leaf && (
                <g>
                  <circle cx={x} cy={y} r={3.2} fill={GROUP_VAR[r?.group ?? ""] ?? "var(--ink)"} />
                  <text className="tip" x={x + 8} y={y + 4}>
                    {r ? r.common_name.replace(" (outgroup)", "") : n.name}
                    <tspan className="tip-acc" dx={6}>{n.name}</tspan>
                    {isBroken && <tspan className="tip-acc" dx={6}>(root edges shortened, see caption)</tspan>}
                  </text>
                </g>
              )}
            </g>
          );
        })}
        {!cladogram && bar > 0 && (
          <g transform={`translate(0, ${H - 22})`}>
            <line className="axis" x1={sx(0)} x2={sx(bar)} y1={0} y2={0} />
            <line className="axis" x1={sx(0)} x2={sx(0)} y1={-4} y2={4} />
            <line className="axis" x1={sx(bar)} x2={sx(bar)} y1={-4} y2={4} />
            <text className="axis-label" x={sx(bar) + 8} y={4}>{bar} substitutions/site</text>
          </g>
        )}
      </svg>
      {brokenEdges && <p className="small muted" style={{ margin: "4px 0 0" }}>Root edges drawn shortened (break marks); true lengths {brokenEdges.map((x) => x.toFixed(3)).join(" and ")} substitutions/site.</p>}
      <details className="small" style={{ marginTop: 8 }}>
        <summary>Text version of this tree</summary>
        <TextTree node={tree} />
      </details>
    </figure>
  );
}

function depthBelow(n: TreeJson): number {
  return n.children?.length ? Math.max(...n.children.map((c) => (c.length ?? 0) + depthBelow(c))) : 0;
}

export function capRootEdges(tree: TreeJson, disabled: boolean): { drawTree: TreeJson; brokenEdges: number[] | null } {
  const kids = tree.children ?? [];
  if (disabled || kids.length !== 2) return { drawTree: tree, brokenEdges: null };
  const inner = Math.max(...kids.map(depthBelow));
  const longest = Math.max(...kids.map((k) => k.length ?? 0));
  if (inner <= 0 || longest <= 6 * inner) return { drawTree: tree, brokenEdges: null };
  const cap = 0.35 * inner;
  return { drawTree: { ...tree, children: kids.map((k) => ({ ...k, length: cap })) }, brokenEdges: kids.map((k) => k.length ?? 0) };
}

function describe(tree: TreeJson, rec: Record<string, { common_name: string }>): string {
  const name = (n: TreeJson): string =>
    n.children?.length ? `(${n.children.map(name).join(", ")})` : rec[n.name ?? ""]?.common_name ?? n.name ?? "";
  return `Grouping: ${name(tree)}`;
}

function TextTree({ node }: { node: TreeJson }) {
  const { rec } = useBundle();
  const s = node.support;
  return (
    <ul style={{ margin: "4px 0", paddingLeft: 18 }}>
      {node.children?.map((c, i) => (
        <li key={i}>
          {c.children?.length ? (
            <>
              Clade of {c.children.length} branches
              {c.support && (c.support.sh_alrt != null || c.support.ufboot != null)
                ? ` (SH-aLRT ${c.support.sh_alrt}, UFBoot ${c.support.ufboot})` : ""}
              {c.length != null ? `, branch ${c.length.toPrecision(3)}` : ""}
              <TextTree node={c} />
            </>
          ) : (
            <>{rec[c.name ?? ""]?.common_name} <span className="mono">{c.name}</span>{c.length != null ? `, branch ${c.length.toPrecision(3)}` : ""}</>
          )}
        </li>
      ))}
      {!node.children?.length && s ? null : null}
    </ul>
  );
}
