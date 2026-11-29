//! Tabulated reaction channels: evaluated (JENDL-5 cascade, MT-named), Geant4
//! `_g4he` / `_g4ion`, and the hand-authored sample rows (`reactions.csv`) all
//! share one lookup, as rows of `hadronic.h5`.
//!
//! Each channel (elastic, inelastic, capture, MT-specific, `_g4he`, `_g4ion`,
//! …) has its own σ(E) curve [barn]. At runtime all channels for a
//! projectile/target pair compete through σ-weighted sampling in `sampling.rs`;
//! a channel contributes nothing above its top tabulated energy.

pub mod channel_id;
pub mod channels;
pub mod products;
pub mod sampling;

pub use channel_id::mt_to_channel;
pub use channels::ReactionChannelCurve;
pub use products::spawn_products;
pub use sampling::{reaction_channels_at_energy, sample_channel, total_sigma_barn};
