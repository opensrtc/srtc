//! A CSV-row (NIST format) stopping-power lookup with total/collision modes.
//! Not used by the transport engines, which read stopping powers from the
//! pointwise library through `PhysicsTables::stopping_power`.

pub mod provider;

pub use provider::{StoppingMode, StoppingProvider};
