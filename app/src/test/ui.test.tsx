// Component tests: the app is rendered against the REAL published bundle, served by a mocked fetch.
import { readFileSync, existsSync } from "node:fs";
import { resolve } from "node:path";
import { act, fireEvent, render, screen, within } from "@testing-library/react";
import { afterEach, beforeEach, describe, expect, it, vi } from "vitest";
import { App } from "../App";
import { clearCache } from "../lib/data";
import { parseTSV } from "../lib/science";
import type { GeneBundle } from "../lib/types";

const DATA = resolve(__dirname, "../../public/data");
let failNext = 0;
let missing = new Set<string>();

function serve(url: string) {
  const path = url.replace(/^\.\/data\//, "");
  if (failNext > 0) { failNext--; return Promise.reject(new TypeError("Failed to fetch")); }
  const file = resolve(DATA, path);
  if (missing.has(path) || !existsSync(file)) return Promise.resolve(new Response("not found", { status: 404 }));
  return Promise.resolve(new Response(readFileSync(file), { status: 200 }));
}

beforeEach(() => {
  clearCache(); failNext = 0; missing = new Set();
  vi.stubGlobal("fetch", vi.fn((u: string) => serve(u)));
  window.scrollTo = vi.fn() as unknown as typeof window.scrollTo;
  window.matchMedia = vi.fn(() => ({ matches: false })) as unknown as typeof window.matchMedia;
});
afterEach(() => vi.unstubAllGlobals());

async function go(hash: string) {
  await act(async () => { window.location.hash = hash; window.dispatchEvent(new HashChangeEvent("hashchange")); });
}

describe("loading and errors", () => {
  it("shows an error with a working retry when the bundle fetch fails", async () => {
    failNext = 1;
    render(<App />);
    expect(await screen.findByRole("alert")).toHaveTextContent("could not be loaded");
    fireEvent.click(screen.getByRole("button", { name: "Try again" }));
    expect(await screen.findByText(/concatenated maximum-likelihood tree groups/)).toBeTruthy();
  });

  it("reports an HTTP 404 with the command to regenerate the bundle", async () => {
    missing.add("bundle.json");
    render(<App />);
    expect(await screen.findByRole("alert")).toHaveTextContent("make analyze");
  });

  it("shows a missing-gene alignment as an error without breaking the page", async () => {
    missing.add("genes/MT-CO1.json");
    await go("#/alignment?gene=MT-CO1");
    render(<App />);
    expect(await screen.findByText(/Could not load the MT-CO1 alignment/)).toBeTruthy();
    expect(screen.getByRole("navigation")).toBeTruthy();
  });

  it("explains an unknown gene in the URL", async () => {
    await go("#/alignment?gene=MT-XYZ");
    render(<App />);
    expect(await screen.findByText(/is not one of the aligned genes/)).toBeTruthy();
  });
});

describe("overview", () => {
  it("states the finding from computed tree queries and shows all specimens", async () => {
    render(<App />);
    const claim = await screen.findByText(/concatenated maximum-likelihood tree groups/);
    const b = JSON.parse(readFileSync(resolve(DATA, "bundle.json"), "utf8"));
    const q = b.trees.concatenated.queries.find((x: { query: string }) => x.query === "mammoth+asian");
    expect(claim.textContent).toContain(`SH-aLRT ${q.support.sh_alrt}`);
    expect(screen.getByLabelText("Woolly mammoth NC_007596.2")).toBeTruthy();
    expect(screen.getByLabelText("Asian elephant DQ316068.1")).toHaveTextContent("Excluded");
  });

  it("pipeline stages are keyboard selectable", async () => {
    render(<App />);
    const node = await screen.findByRole("button", { name: /^Tree:/ });
    fireEvent.keyDown(node, { key: "Enter" });
    expect(node.getAttribute("aria-pressed")).toBe("true");
    expect(screen.getByText("Parsimony-informative sites")).toBeTruthy();
  });
});

describe("genome map", () => {
  it("activating a gene arc opens that gene's alignment", async () => {
    await go("#/genome");
    render(<App />);
    const arc = await screen.findByRole("button", { name: /^MT-ND6, CDS/ });
    expect(arc.getAttribute("aria-label")).toContain("reverse strand");
    fireEvent.click(arc);
    expect(window.location.hash).toBe("#/alignment?gene=MT-ND6");
    await go("#/genome");
    fireEvent.keyDown(await screen.findByRole("button", { name: /^MT-CO1, CDS/ }), { key: "Enter" });
    expect(window.location.hash).toBe("#/alignment?gene=MT-CO1");
  });
});

describe("alignment explorer", () => {
  it("site drawer shows the codon and coordinates of the selected column", async () => {
    await go("#/alignment?gene=MT-CYB&col=5");
    render(<App />);
    const drawer = await screen.findByRole("dialog");
    const g = JSON.parse(readFileSync(resolve(DATA, "genes/MT-CYB.json"), "utf8")) as GeneBundle;
    for (const a of g.accessions) {
      const row = within(within(drawer).getByRole("table")).getByText(a).closest("tr")!;
      expect(row).toHaveTextContent(g.codon[a].slice(12, 15));
      const c = g.coords[a][4]!;
      expect(row).toHaveTextContent(`${c[0]}–${c[2]}`);
    }
    fireEvent.keyDown(window, { key: "Escape" });
    expect(window.location.hash).not.toContain("col=");
  });
});

describe("comparison", () => {
  it("heatmap cells carry the TSV identity and denominator", async () => {
    await go("#/comparison");
    render(<App />);
    const tsv = parseTSV(readFileSync(resolve(DATA, "files/identity_matrix.tsv"), "utf8"));
    const row = tsv.find((r) => r.scope === "concatenated" && r.level === "nt" && r.a === "NC_007596.2" && r.b === "NC_005129.2")!;
    const cell = await screen.findByRole("gridcell", { name: /^NC_007596.2 versus NC_005129.2/ });
    expect(cell.getAttribute("data-denominator")).toBe(row.n_compared);
    expect(Number(cell.getAttribute("data-value"))).toBeCloseTo(Number(row.identity), 6);
    fireEvent.click(cell);
    expect(screen.getByText(`(${Number(row.n_identical).toLocaleString("en")} / ${Number(row.n_compared).toLocaleString("en")})`)).toBeTruthy();
  });

  it("variant filters show an empty state when nothing matches", async () => {
    await go("#/comparison");
    render(<App />);
    await screen.findByText(/variable sites match/);
    fireEvent.change(screen.getByLabelText(/^Gene/, { selector: "select" }), { target: { value: "MT-ATP8" } });
    fireEvent.change(screen.getByLabelText(/Codon class/), { target: { value: "uncertain" } });
    expect(await screen.findByText("No sites match these filters")).toBeTruthy();
    expect(screen.getByRole("button", { name: /Export 0 rows/ })).toBeDisabled();
  });
});

describe("evolution", () => {
  it("lists every per-gene tree and draws the selected one with its leaves", async () => {
    await go("#/evolution");
    render(<App />);
    const table = await screen.findByRole("table", { name: "Per-gene trees" });
    expect(within(table).getAllByRole("row").length).toBe(14);
    expect(screen.getByRole("img", { name: /Concatenated ML/ }).getAttribute("aria-label")).toContain("Woolly mammoth");
  });
});
