import { useCallback, useEffect, useState } from "react";
import { SUPPORTED_SCHEMA, type Bundle } from "./types";

export const DATA_BASE = "./data";

export type Load<T> =
  | { state: "loading" }
  | { state: "error"; message: string; retry: () => void }
  | { state: "ready"; data: T };

export async function fetchJSON<T>(path: string, fetcher: typeof fetch = fetch): Promise<T> {
  let res: Response;
  try {
    res = await fetcher(`${DATA_BASE}/${path}`);
  } catch (e) {
    throw new Error(`Could not reach ${path}: ${(e as Error).message}. Check that the atlas is served over http (make dev).`);
  }
  if (!res.ok) throw new Error(`${path} returned HTTP ${res.status}. Run \`make analyze\` to regenerate the bundle.`);
  return (await res.json()) as T;
}

export function validateBundle(b: Bundle): Bundle {
  if (b.schema_version !== SUPPORTED_SCHEMA) {
    throw new Error(`Bundle schema ${b.schema_version} is not supported (expected ${SUPPORTED_SCHEMA}). Rebuild the app or re-run the analysis.`);
  }
  return b;
}

const cache = new Map<string, Promise<unknown>>();

/** Fetch a JSON file once per session; failed requests are evicted so Retry really re-fetches. */
export function useJSON<T>(path: string | null, post?: (x: T) => T): Load<T> {
  const [nonce, setNonce] = useState(0);
  const [state, setState] = useState<Load<T>>({ state: "loading" });
  const retry = useCallback(() => { if (path) cache.delete(path); setNonce((n) => n + 1); }, [path]);
  useEffect(() => {
    if (!path) return;
    let alive = true;
    setState({ state: "loading" });
    let p = cache.get(path) as Promise<T> | undefined;
    if (!p) { p = fetchJSON<T>(path).then((x) => (post ? post(x) : x)); cache.set(path, p); }
    p.then((data) => alive && setState({ state: "ready", data }))
      .catch((e: Error) => { cache.delete(path); if (alive) setState({ state: "error", message: e.message, retry }); });
    return () => { alive = false; };
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [path, nonce]);
  return state;
}

export function clearCache() { cache.clear(); }
