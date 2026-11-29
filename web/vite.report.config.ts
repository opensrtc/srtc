import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";
import { viteSingleFile } from "vite-plugin-singlefile";

// Builds report.html into a single self-contained file (all JS/CSS inlined, incl. the
// 3D viewer), so an exported report can be opened offline / emailed. Appended to the
// main build's dist without wiping it.
export default defineConfig({
  plugins: [react(), viteSingleFile()],
  build: {
    outDir: "dist",
    emptyOutDir: false,
    rollupOptions: { input: "report.html" },
  },
});
