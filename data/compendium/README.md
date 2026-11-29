# PNNL Materials Compendium

`materials.csv` and `material_elements.csv` are a compact registry derived from
PNNL-15870 Rev. 2, the *Compendium of Material Composition Data for Radiation
Transport Modeling*.

The source data were taken from the PyNE `materials-compendium` JSON package,
which mirrors Revision 2 of the compendium. SRTC stores the derived fields needed
at runtime:

- material name, slug, aliases, and density
- atom-fraction weighted effective `Z`
- atom-fraction weighted effective atomic mass
- elemental weight fractions, atom fractions, and atom densities

These tables define material composition and density only. Cross sections and
stopping powers still come from SRTC's processed physics tables when available;
otherwise SRTC uses composition-based fallback scaling.
