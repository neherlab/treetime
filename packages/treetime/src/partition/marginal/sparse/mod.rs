#[cfg(test)]
mod __tests__;

pub(crate) mod alignment_indels;
pub(crate) mod backward;
pub(crate) mod candidate_sites;
pub(crate) mod edge_profiles;
pub(crate) mod forward;
pub(crate) mod message;
pub mod partition;
pub(crate) mod path_states;
// Scoring of attachments; used by the tests of the placement prototype until the walk lands.
#[cfg(test)]
pub(crate) mod placement;
pub(crate) mod reconstruct;
// Applying a move of the placement walk; used by its tests until the walk lands.
#[cfg(test)]
pub(crate) mod regraft;
pub(crate) mod reroot;
// Rounds of moves: candidates, selection, acceptance; used by tests until the walk lands.
#[cfg(test)]
pub(crate) mod rounds;
pub(crate) mod sequences;
pub(crate) mod transition_counts;
pub(crate) mod vertex;
