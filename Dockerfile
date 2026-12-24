# Backend image: builds the light viewer-server AND the srtc binary it subprocesses.
# Physics data (data/processed) is NOT baked in — mount it as a volume at /data.
FROM rust:1-bookworm AS build
RUN apt-get update \
 && apt-get install -y --no-install-recommends libhdf5-dev pkg-config cmake \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY . .
# Skip the build-time physics-data synthesis; runtime reads a mounted /data volume.
ENV SRTC_SKIP_DATA_BUILD=1
# Provenance for /api/health. `.dockerignore` excludes .git/, so the build scripts
# cannot derive the commit themselves — scripts/deploy.sh passes it in. Left
# "unknown" the binary still runs; only the frontend's redeploy detection degrades.
ARG SRTC_GIT_COMMIT=unknown
ENV SRTC_GIT_COMMIT=${SRTC_GIT_COMMIT}
# Digest of the cross-section sources this image expects the mounted /data library to
# carry. scripts/data_version.sh can run here (its inputs all survive .dockerignore),
# but passing it from the host guarantees the image and the machine that BUILT the
# libraries agree rather than merely being computed the same way.
ARG SRTC_XS_SOURCE_VERSION=
ENV SRTC_XS_SOURCE_VERSION=${SRTC_XS_SOURCE_VERSION}
# BuildKit cache mount keeps the cargo target dir (including the ~15-min static
# OpenCASCADE build that srtc-cad triggers) across image rebuilds; binaries are
# copied out because cache mounts don't persist into layers.
RUN --mount=type=cache,target=/src/target,id=srtc-cargo-target \
    cargo build --release -p viewer-server \
 && cargo build --release --features geometry_3d --bin srtc \
 && cargo build --release -p srtc-cad \
 && mkdir -p /out \
 && cp target/release/srtc-viewer target/release/srtc target/release/srtc-cad /out/

FROM debian:bookworm-slim
RUN apt-get update \
 && apt-get install -y --no-install-recommends ca-certificates curl libgomp1 \
 && (apt-get install -y --no-install-recommends libhdf5-103-1t64 \
     || apt-get install -y --no-install-recommends libhdf5-103) \
 && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY --from=build /out/srtc-viewer /usr/local/bin/srtc-viewer
COPY --from=build /out/srtc /usr/local/bin/srtc
COPY --from=build /out/srtc-cad /usr/local/bin/srtc-cad
# Runtime inputs the backend reads: examples (dose-depth curves live under
# examples/raytrace/curves), the material registry, and default test spectra.
COPY --from=build /src/examples /app/examples
COPY --from=build /src/data/compendium/materials.csv /app/data/compendium/materials.csv
COPY --from=build /src/data/compendium/material_elements.csv /app/data/compendium/material_elements.csv
COPY --from=build /src/test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv /app/spectra/proton_ap9.csv
# The shipped example decks reference their inputs relative to the deck — a smoke test
# of the manual's worked examples found every one of them failing in the bundle:
#   PHYSICS DATA_DIR=../../data/processed
#   SPECTRUM ... ../../test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv
# With the container cwd at /app those resolve to /app/data/processed and
# /app/test_spectrums, neither of which existed. There is no --data-dir flag in
# primary mode to work around it, so the paths are provided instead: the same 4 KB
# spectrum at the path the decks expect, and symlinks onto the mounted library.
# Links are made per entry so BOTH reference styles resolve — bare `data/processed`
# (the h5 files directly) and `data/processed/jendl-5`. They dangle until /data is
# mounted at runtime, which is exactly when they are read.
COPY --from=build /src/test_spectrums/350kmx350kmx53deg_proton_0gcm2.csv /app/test_spectrums/
RUN mkdir -p /app/data/processed \
 && ln -s /data/jendl-5 /app/data/processed/jendl-5 \
 && for f in em_stopping.h5 em_photon.h5 em_electron_scatter.h5 hadronic.h5 \
             fragmentation.h5 materials.h5 multigroup_coupled.h5 index.toml \
             run_materials.txt; do ln -s "/data/jendl-5/$f" "/app/data/processed/$f"; done
COPY --from=build /src/test_spectrums/350x350x53_export/350x350x53.AE9.output_mean_fluenceIntv.txt /app/spectra/electron_ae9.txt
ENV SRTC_BIN=/usr/local/bin/srtc \
    SRTC_CAD_BIN=/usr/local/bin/srtc-cad \
    SRTC_WORK_DIR=/work \
    SRTC_DATA_DIR=/data/jendl-5 \
    SRTC_CURVES_DIR=/app/examples/raytrace/curves \
    SRTC_MATERIALS_CSV=/app/data/compendium/materials.csv \
    SRTC_DEFAULT_PROTON_CSV=/app/spectra/proton_ap9.csv \
    SRTC_DEFAULT_ELECTRON_CSV=/app/spectra/electron_ae9.txt
# Run as an unprivileged user. The backend only ever writes under /work, and
# running as root meant that anything written through a bind-mounted /work
# landed on the host owned by root — unreadable to a subsequent non-root run.
RUN useradd --uid 10001 --create-home --shell /usr/sbin/nologin srtc \
 && mkdir -p /work /data \
 && chown -R srtc:srtc /work /data /app
USER srtc
EXPOSE 8080
VOLUME ["/work", "/data"]
HEALTHCHECK --interval=30s --timeout=5s --start-period=10s --retries=3 \
    CMD curl -fsS http://localhost:8080/api/health || exit 1
CMD ["srtc-viewer", "--host", "0.0.0.0", "--port", "8080"]
