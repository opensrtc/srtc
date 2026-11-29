//! Boolean region trees over surface halfspaces.

use glam::DVec3;
use serde::{Deserialize, Serialize};

use crate::surface::Surface;

/// Sense of a surface halfspace. Negative = the inside (`f < 0`) halfspace.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Sense {
    Positive,
    Negative,
}

/// Node in a CSG boolean tree. `surface_id` indexes into [`crate::Geometry::surfaces`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub enum RegionNode {
    Halfspace { surface_id: usize, sense: Sense },
    Intersection(Vec<RegionNode>),
    Union(Vec<RegionNode>),
    Complement(Box<RegionNode>),
}

impl RegionNode {
    /// True if point `p` is contained in this CSG node.
    pub fn contains(&self, p: DVec3, surfaces: &[Surface]) -> bool {
        match self {
            RegionNode::Halfspace { surface_id, sense } => {
                let Some(surface) = surfaces.get(*surface_id) else {
                    return false;
                };
                let f = surface.evaluate(p);
                match sense {
                    Sense::Negative => f < 0.0,
                    Sense::Positive => f > 0.0,
                }
            }
            RegionNode::Intersection(children) => children.iter().all(|c| c.contains(p, surfaces)),
            RegionNode::Union(children) => children.iter().any(|c| c.contains(p, surfaces)),
            RegionNode::Complement(child) => !child.contains(p, surfaces),
        }
    }
}

/// A material region (MCNP cell), addressed by its 0-based index in
/// [`crate::Geometry::regions`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Region {
    pub id: usize,
    pub name: String,
    pub material_id: usize,
    pub importance: f64,
    pub is_void: bool,
    pub is_world: bool,
    pub tree: RegionNode,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::Surface;

    #[test]
    fn halfspace_sense() {
        let surfaces = vec![Surface::So(5.0)];
        let inside = RegionNode::Halfspace {
            surface_id: 0,
            sense: Sense::Negative,
        };
        assert!(inside.contains(DVec3::ZERO, &surfaces));
        assert!(!inside.contains(DVec3::new(6.0, 0.0, 0.0), &surfaces));
    }

    #[test]
    fn shell_intersection() {
        // Region between r=5 and r=10: +1 -2.
        let surfaces = vec![Surface::So(5.0), Surface::So(10.0)];
        let shell = RegionNode::Intersection(vec![
            RegionNode::Halfspace {
                surface_id: 0,
                sense: Sense::Positive,
            },
            RegionNode::Halfspace {
                surface_id: 1,
                sense: Sense::Negative,
            },
        ]);
        assert!(shell.contains(DVec3::new(0.0, 0.0, 7.5), &surfaces));
        assert!(!shell.contains(DVec3::ZERO, &surfaces));
        assert!(!shell.contains(DVec3::new(0.0, 0.0, 15.0), &surfaces));
    }

    #[test]
    fn complement_inverts() {
        let surfaces = vec![Surface::So(5.0)];
        let outside = RegionNode::Complement(Box::new(RegionNode::Halfspace {
            surface_id: 0,
            sense: Sense::Negative,
        }));
        assert!(!outside.contains(DVec3::ZERO, &surfaces));
        assert!(outside.contains(DVec3::new(6.0, 0.0, 0.0), &surfaces));
    }
}
