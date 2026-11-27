/// <reference types="vitest" />
import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";

// base "./" makes the static build work from any sub-path (GitHub Pages, a USB stick, file server).
export default defineConfig({
  base: "./",
  plugins: [react()],
  test: { environment: "jsdom", setupFiles: ["./src/test/setup.ts"], globals: false },
});
