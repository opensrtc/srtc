//! Lightweight detector *descriptors* — geometric placement only.
//!
//! Tallies, scoring, and HDF5 output live in the transport crate; this crate
//! only records where a detector is and what kind it is, as parsed from `FC`
//! cards. The transport crate builds its runtime detector objects from these.

use glam::DVec3;
use serde::{Deserialize, Serialize};

/// Geometric kind/placement of a detector.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum DetectorKind {
    /// Point detector at a fixed location.
    Point { position: DVec3 },
    /// Surface detector scoring crossings of `surface_id` (a surface index).
    Surface { surface_id: usize },
    /// Volumetric detector scoring inside region `region_id` (a region index).
    Volume { region_id: usize },
}

/// A detector descriptor parsed from an `FC<id>` card.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Detector {
    pub id: usize,
    pub name: String,
    pub kind: DetectorKind,
}

impl Detector {
    pub fn point(id: usize, name: impl Into<String>, position: DVec3) -> Self {
        Self {
            id,
            name: name.into(),
            kind: DetectorKind::Point { position },
        }
    }

    pub fn surface(id: usize, name: impl Into<String>, surface_id: usize) -> Self {
        Self {
            id,
            name: name.into(),
            kind: DetectorKind::Surface { surface_id },
        }
    }

    pub fn volume(id: usize, name: impl Into<String>, region_id: usize) -> Self {
        Self {
            id,
            name: name.into(),
            kind: DetectorKind::Volume { region_id },
        }
    }
}
