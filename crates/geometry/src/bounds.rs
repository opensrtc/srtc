//! Conservative axis-aligned bounds for CSG regions (spatial tallies).

use glam::DVec3;

use crate::region::{RegionNode, Sense};
use crate::surface::Surface;
use crate::Geometry;

/// Axis-aligned bounding box. Unbounded axes use ±∞.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Aabb {
    pub min: [f64; 3],
    pub max: [f64; 3],
}

impl Aabb {
    pub fn unbounded() -> Self {
        Self {
            min: [f64::NEG_INFINITY; 3],
            max: [f64::INFINITY; 3],
        }
    }

    pub fn is_valid(&self) -> bool {
        (0..3).all(|i| self.min[i] <= self.max[i])
    }

    pub fn intersect(self, other: Self) -> Option<Self> {
        let min = [
            self.min[0].max(other.min[0]),
            self.min[1].max(other.min[1]),
            self.min[2].max(other.min[2]),
        ];
        let max = [
            self.max[0].min(other.max[0]),
            self.max[1].min(other.max[1]),
            self.max[2].min(other.max[2]),
        ];
        let out = Self { min, max };
        out.is_valid().then_some(out)
    }

    pub fn contains(&self, p: DVec3) -> bool {
        p.x >= self.min[0]
            && p.x <= self.max[0]
            && p.y >= self.min[1]
            && p.y <= self.max[1]
            && p.z >= self.min[2]
            && p.z <= self.max[2]
    }

    /// Map a point to a flattened `(ix, iy, iz)` voxel index.
    pub fn voxel_index(&self, nx: usize, ny: usize, nz: usize, p: DVec3) -> usize {
        if nx == 0 || ny == 0 || nz == 0 {
            return 0;
        }
        let ix = axis_bin(self.min[0], self.max[0], nx, p.x);
        let iy = axis_bin(self.min[1], self.max[1], ny, p.y);
        let iz = axis_bin(self.min[2], self.max[2], nz, p.z);
        ix + nx * (iy + ny * iz)
    }
}

fn axis_bin(min: f64, max: f64, n: usize, coord: f64) -> usize {
    if n <= 1 || !min.is_finite() || !max.is_finite() || max <= min {
        return 0;
    }
    let t = ((coord - min) / (max - min)).clamp(0.0, 1.0 - f64::EPSILON);
    (t * n as f64) as usize
}

pub(crate) fn halfspace_aabb(surface: &Surface, sense: Sense) -> Aabb {
    match surface {
        Surface::Px(d) => match sense {
            Sense::Negative => Aabb {
                min: [f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY],
                max: [*d, f64::INFINITY, f64::INFINITY],
            },
            Sense::Positive => Aabb {
                min: [*d, f64::NEG_INFINITY, f64::NEG_INFINITY],
                max: [f64::INFINITY, f64::INFINITY, f64::INFINITY],
            },
        },
        Surface::Py(d) => match sense {
            Sense::Negative => Aabb {
                min: [f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY],
                max: [f64::INFINITY, *d, f64::INFINITY],
            },
            Sense::Positive => Aabb {
                min: [f64::NEG_INFINITY, *d, f64::NEG_INFINITY],
                max: [f64::INFINITY, f64::INFINITY, f64::INFINITY],
            },
        },
        Surface::Pz(d) => match sense {
            Sense::Negative => Aabb {
                min: [f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY],
                max: [f64::INFINITY, f64::INFINITY, *d],
            },
            Sense::Positive => Aabb {
                min: [f64::NEG_INFINITY, f64::NEG_INFINITY, *d],
                max: [f64::INFINITY, f64::INFINITY, f64::INFINITY],
            },
        },
        Surface::So(r) => sphere_aabb(0.0, 0.0, 0.0, *r, sense),
        Surface::S { cx, cy, cz, r } => sphere_aabb(*cx, *cy, *cz, *r, sense),
        Surface::Sph { cx, cy, cz, r } => sphere_aabb(*cx, *cy, *cz, *r, sense),
        Surface::Cx(r) => cylinder_aabb(0, *r, sense),
        Surface::Cy(r) => cylinder_aabb(1, *r, sense),
        Surface::Cz(r) => cylinder_aabb(2, *r, sense),
        Surface::Rpp {
            xmin,
            xmax,
            ymin,
            ymax,
            zmin,
            zmax,
        } => match sense {
            Sense::Negative => Aabb {
                min: [*xmin, *ymin, *zmin],
                max: [*xmax, *ymax, *zmax],
            },
            Sense::Positive => Aabb::unbounded(),
        },
        Surface::BoxMb { v, a1, a2, a3 } => match sense {
            // AABB over the 8 corners: v + ε1·a1 + ε2·a2 + ε3·a3.
            Sense::Negative => {
                let mut min = *v;
                let mut max = *v;
                for e in [a1, a2, a3] {
                    for i in 0..3 {
                        min[i] += e[i].min(0.0);
                        max[i] += e[i].max(0.0);
                    }
                }
                Aabb { min, max }
            }
            Sense::Positive => Aabb::unbounded(),
        },
        Surface::Mesh(m) => match sense {
            Sense::Negative => {
                let (lo, hi) = m.aabb();
                Aabb {
                    min: [lo.x, lo.y, lo.z],
                    max: [hi.x, hi.y, hi.z],
                }
            }
            Sense::Positive => Aabb::unbounded(),
        },
        _ => Aabb::unbounded(),
    }
}

fn sphere_aabb(cx: f64, cy: f64, cz: f64, r: f64, sense: Sense) -> Aabb {
    match sense {
        Sense::Negative => Aabb {
            min: [cx - r, cy - r, cz - r],
            max: [cx + r, cy + r, cz + r],
        },
        Sense::Positive => Aabb::unbounded(),
    }
}

fn cylinder_aabb(axis: u8, r: f64, sense: Sense) -> Aabb {
    match sense {
        Sense::Negative => {
            let mut min = [f64::NEG_INFINITY; 3];
            let mut max = [f64::INFINITY; 3];
            match axis {
                0 => {
                    min[1] = -r;
                    max[1] = r;
                    min[2] = -r;
                    max[2] = r;
                }
                1 => {
                    min[0] = -r;
                    max[0] = r;
                    min[2] = -r;
                    max[2] = r;
                }
                _ => {
                    min[0] = -r;
                    max[0] = r;
                    min[1] = -r;
                    max[1] = r;
                }
            }
            Aabb { min, max }
        }
        Sense::Positive => Aabb::unbounded(),
    }
}

fn node_aabb(node: &RegionNode, surfaces: &[Surface]) -> Option<Aabb> {
    match node {
        RegionNode::Halfspace { surface_id, sense } => {
            let surface = surfaces.get(*surface_id)?;
            Some(halfspace_aabb(surface, *sense))
        }
        RegionNode::Intersection(children) => {
            // An unbounded child (e.g. a Complement) doesn't unbound the
            // intersection — any bounded sibling still confines it. Only if
            // *no* child is bounded is the result unbounded.
            let mut acc: Option<Aabb> = None;
            for child in children {
                let Some(b) = node_aabb(child, surfaces) else {
                    continue;
                };
                acc = Some(match acc {
                    None => b,
                    Some(a) => a.intersect(b)?,
                });
            }
            acc
        }
        RegionNode::Union(children) => {
            let mut acc: Option<Aabb> = None;
            for child in children {
                let b = node_aabb(child, surfaces)?;
                acc = Some(match acc {
                    None => b,
                    Some(a) => Aabb {
                        min: [
                            a.min[0].min(b.min[0]),
                            a.min[1].min(b.min[1]),
                            a.min[2].min(b.min[2]),
                        ],
                        max: [
                            a.max[0].max(b.max[0]),
                            a.max[1].max(b.max[1]),
                            a.max[2].max(b.max[2]),
                        ],
                    },
                });
            }
            acc
        }
        RegionNode::Complement(_) => None,
    }
}

impl Geometry {
    /// Conservative axis-aligned bounds for `region_id`, when derivable from the CSG tree.
    pub fn region_aabb(&self, region_id: usize) -> Option<Aabb> {
        let region = self.regions.get(region_id)?;
        node_aabb(&region.tree, &self.surfaces)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::build_test_geometry;

    #[test]
    fn inner_sphere_bounds() {
        let g = build_test_geometry();
        let b = g.region_aabb(0).expect("inner sphere");
        assert!(b.contains(DVec3::ZERO));
        assert!(!b.contains(DVec3::new(6.0, 0.0, 0.0)));
    }

    #[test]
    fn water_shell_bounds() {
        let g = build_test_geometry();
        let b = g.region_aabb(1).expect("water shell");
        // Conservative AABB: pos-sense inner sphere is unbounded, so bounds = outer r=10 sphere.
        assert!(b.contains(DVec3::new(0.0, 0.0, 7.5)));
        assert!(b.contains(DVec3::ZERO));
        assert!(!b.contains(DVec3::new(11.0, 0.0, 0.0)));
    }

    #[test]
    fn voxel_index_inside_box() {
        let b = Aabb {
            min: [0.0, 0.0, 0.0],
            max: [10.0, 10.0, 10.0],
        };
        assert_eq!(b.voxel_index(2, 2, 2, DVec3::new(2.0, 2.0, 2.0)), 0);
        assert_eq!(b.voxel_index(2, 2, 2, DVec3::new(8.0, 8.0, 8.0)), 7);
    }
}
