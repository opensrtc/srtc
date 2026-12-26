"""Script the SRTC space-radiation transport code.

>>> import srtc
>>> geo = srtc.Geometry()
>>> shell, cavity = geo.add_shell(inner_radius=5.0, thickness=0.2, material="aluminum")
>>> geo.add_detector((0, 0, 0), name="centre")
>>> result = srtc.adjoint(geo, {"proton": "ap9.csv", "electron": "ae9.csv"})
>>> result.dose("rad")

See ``docs/python/`` in the SRTC repository for the guide and cookbook.
"""

from . import points
from .cad import UNSET, Assembly, CadImportError, Instance, Part, TreeNode
from .dosemap import DoseMap
from .engine import CompletedRun, Engine, default_engine, set_default_engine
from .errors import (
    EngineError,
    EngineNotFound,
    EngineTooOld,
    GeometryError,
    MissingLibraryMaterial,
    SrtcError,
    SrtcWarning,
    UnknownMaterial,
)
from .geometry import (
    Body,
    Box,
    Cylinder,
    DeckGeometry,
    Geometry,
    OrientedBox,
    PointDetector,
    Shape,
    Sphere,
    VolumeDetector,
)
from .materials import CustomMaterial, Material, Materials
from .response import Response, spectrum_weighted
from .results import AdjointResult, ForwardDetector, ForwardResult, Groups, RaytraceResult, TableResult
from .run import (
    Beam,
    Environment,
    MeshTally,
    PointSource,
    adjoint,
    cli,
    dose_depth_curve,
    forward,
    raytrace,
    raytrace_detectors,
    run_deck,
)
from .spectrum import Spectrum
from .study import Study
from .sweep import replicate, sweep

__version__ = "0.1.0"

__all__ = [
    "AdjointResult", "Assembly", "Beam", "Body", "Box", "CadImportError", "CompletedRun", "CustomMaterial", "Cylinder", "DeckGeometry", "DoseMap",
    "Engine", "EngineError", "EngineNotFound", "EngineTooOld", "Environment",
    "ForwardDetector", "ForwardResult", "Geometry", "GeometryError", "Groups", "Instance", "Material",
    "Materials", "MeshTally", "MissingLibraryMaterial", "OrientedBox", "Part", "PointDetector",
    "PointSource", "RaytraceResult", "Response", "Shape", "Sphere", "Spectrum", "SrtcError", "SrtcWarning", "Study", "TableResult", "TreeNode",
    "UnknownMaterial", "VolumeDetector", "adjoint", "cli", "default_engine",
    "dose_depth_curve", "forward", "points", "raytrace", "raytrace_detectors", "replicate", "run_deck",
    "set_default_engine", "spectrum_weighted", "sweep",
]
