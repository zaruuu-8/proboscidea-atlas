import { useEffect, useState } from "react";
import { BundleProvider, ErrorState, Loading } from "./components/common";
import { useJSON, validateBundle } from "./lib/data";
import { href, useRoute, type View } from "./lib/route";
import type { Bundle } from "./lib/types";
import { AlignmentView } from "./views/Alignment";
import { ComparisonView } from "./views/Comparison";
import { EvolutionView } from "./views/Evolution";
import { GenomeMapView } from "./views/GenomeMap";
import { MethodsView } from "./views/Methods";
import { Overview } from "./views/Overview";

const NAV: { view: View; label: string }[] = [
  { view: "overview", label: "Overview" }, { view: "genome", label: "Genome map" }, { view: "alignment", label: "Alignments" },
  { view: "comparison", label: "Comparison" }, { view: "evolution", label: "Evolution" }, { view: "methods", label: "Methods & evidence" },
];

export function App() {
  const route = useRoute();
  const bundle = useJSON<Bundle>("bundle.json", validateBundle);
  const [theme, setTheme] = useState<string | null>(() => { try { return localStorage.getItem("theme"); } catch { return null; } });
  useEffect(() => {
    if (theme) document.documentElement.dataset.theme = theme; else delete document.documentElement.dataset.theme;
    try { if (theme) localStorage.setItem("theme", theme); } catch { /* storage unavailable */ }
  }, [theme]);
  useEffect(() => {
    const label = NAV.find((n) => n.view === route.view)?.label;
    document.title = route.view === "overview" ? "Proboscidea Atlas" : `${label} · Proboscidea Atlas`;
    window.scrollTo({ top: 0 });
  }, [route.view]);
  const dark = theme ? theme === "dark" : window.matchMedia?.("(prefers-color-scheme: dark)").matches;

  return (
    <>
      <a className="skip" href="#main" onClick={(e) => { e.preventDefault(); document.getElementById("main")?.focus(); }}>Skip to content</a>
      <header className="topbar">
        <div className="topbar-inner">
          <a className="brand" href={href("overview")}>
            <svg width="22" height="22" viewBox="0 0 32 32" aria-hidden="true"><circle cx="16" cy="16" r="11" fill="none" stroke="var(--forest)" strokeWidth="4" /><path d="M16 5a11 11 0 0 1 11 11" fill="none" stroke="var(--mammoth)" strokeWidth="4" /></svg>
            Proboscidea Atlas
          </a>
          <nav className="nav" aria-label="Sections">
            {NAV.map((n) => <a key={n.view} href={href(n.view)} aria-current={route.view === n.view ? "page" : undefined}>{n.label}</a>)}
          </nav>
          <button className="theme-toggle" onClick={() => setTheme(dark ? "light" : "dark")} aria-label={`Switch to ${dark ? "light" : "dark"} theme`}>{dark ? "Light" : "Dark"}</button>
        </div>
      </header>
      <main id="main" tabIndex={-1}>
        {bundle.state === "loading" && <Loading what="the analysis bundle" />}
        {bundle.state === "error" && <ErrorState title="The analysis bundle could not be loaded" message={bundle.message} retry={bundle.retry} />}
        {bundle.state === "ready" && (
          <BundleProvider bundle={bundle.data}>
            {route.view === "overview" && <Overview />}
            {route.view === "genome" && <GenomeMapView />}
            {route.view === "alignment" && <AlignmentView route={route} />}
            {route.view === "comparison" && <ComparisonView />}
            {route.view === "evolution" && <EvolutionView route={route} />}
            {route.view === "methods" && <MethodsView />}
          </BundleProvider>
        )}
      </main>
      <footer>
        <div className="inner">
          <span>Independent educational project analysing public NCBI records. Not affiliated with any institution or company.</span>
          {bundle.state === "ready" && <span>Run <span className="mono">{bundle.data.run_id}</span>, schema v{bundle.data.schema_version}</span>}
          <a href={href("methods")}>Sources and licences</a>
        </div>
      </footer>
    </>
  );
}
