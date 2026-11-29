#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PhotonProcess {
    Photoelectric,
    Compton,
    PairProduction,
}

pub mod mechanisms;
pub mod tables;

pub use tables::{PhotonInteractionRow, PhotonTables};
