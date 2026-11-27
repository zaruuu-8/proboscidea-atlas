import { useEffect, useState } from "react";

export const VIEWS = ["overview", "genome", "alignment", "comparison", "evolution", "methods"] as const;
export type View = (typeof VIEWS)[number];

export interface Route { view: View; params: URLSearchParams }

export function parseHash(hash: string): Route {
  const [path, query = ""] = hash.replace(/^#\/?/, "").split("?");
  const view = (VIEWS as readonly string[]).includes(path) ? (path as View) : "overview";
  return { view, params: new URLSearchParams(query) };
}

export function href(view: View, params: Record<string, string | number | undefined> = {}): string {
  const q = new URLSearchParams();
  for (const [k, v] of Object.entries(params)) if (v !== undefined && v !== "") q.set(k, String(v));
  const s = q.toString();
  return `#/${view}${s ? `?${s}` : ""}`;
}

export function navigate(view: View, params: Record<string, string | number | undefined> = {}) {
  window.location.hash = href(view, params);
}

export function useRoute(): Route {
  const [route, setRoute] = useState(() => parseHash(window.location.hash));
  useEffect(() => {
    const on = () => setRoute(parseHash(window.location.hash));
    window.addEventListener("hashchange", on);
    return () => window.removeEventListener("hashchange", on);
  }, []);
  return route;
}
