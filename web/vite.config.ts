import { defineConfig } from "vite";
import react from "@vitejs/plugin-react";

// Dev server proxies API calls to the Rust backend (srtc-viewer, default :8080).
export default defineConfig({
  plugins: [react()],
  server: {
    // Bind all interfaces so the dev UI is reachable from other machines on the
    // LAN (e.g. http://10.0.0.84:5173). The /api proxy runs on the server, so the
    // backend can stay on localhost for the dev path.
    host: true,
    port: 5173,
    proxy: {
      "/api": {
        target: process.env.SRTC_VIEWER_API ?? "http://127.0.0.1:8080",
        changeOrigin: true,
      },
    },
  },
  preview: {
    host: true,
    port: 4173,
  },
  build: {
    outDir: "dist",
  },
});
