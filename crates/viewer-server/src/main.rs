//! `srtc-viewer` binary — a thin wrapper over the library.
//!
//! Everything of substance lives in `lib.rs` so integration tests can build the
//! router directly (see `viewer_server::app`) instead of shelling out to a server.

use anyhow::Result;
use clap::Parser;
use viewer_server::{dispatch, init_tracing, Cli};

#[tokio::main]
async fn main() -> Result<()> {
    init_tracing();
    dispatch(Cli::parse()).await
}
