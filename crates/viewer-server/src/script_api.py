"""Describe the srtc package for the script console's editor: every public name,
what kind of thing it is, how it is called and the first paragraph of its help.

Printed as one JSON object on standard output. Run with `python -c`, so it must
not depend on its own file name or location.
"""

import dataclasses
import inspect
import json
import re

import srtc


def _doc(obj):
    text = inspect.getdoc(obj) or ""
    first = text.split("\n\n")[0].strip()
    return " ".join(first.split())[:600]


class _Plain(str):
    """An annotation that prints as its own text, with no quotes."""

    def __repr__(self):
        return self.replace("'", "").replace('"', "")


def _signature(obj):
    try:
        sig = inspect.signature(obj)
    except (TypeError, ValueError):
        return "", None
    params = [p for name, p in sig.parameters.items() if name not in ("self", "cls")]
    ret = sig.return_annotation
    if ret is inspect.Signature.empty:
        ret = None
    elif not isinstance(ret, str):
        ret = getattr(ret, "__name__", None) or str(ret)
    if ret:
        ret = ret.replace("'", "").replace('"', "")
    # Annotations are kept as strings by the package; show them without quotes.
    params = [
        p.replace(annotation=_Plain(p.annotation)) if isinstance(p.annotation, str) else p
        for p in params
    ]
    text = str(sig.replace(parameters=params, return_annotation=inspect.Signature.empty))
    return text, ret


def _callable(obj, kind):
    sig, ret = _signature(obj)
    return {"kind": kind, "sig": sig, "returns": ret, "doc": _doc(obj)}


def _class(cls):
    members = {}
    if dataclasses.is_dataclass(cls):
        for f in dataclasses.fields(cls):
            if not f.name.startswith("_"):
                kind = f.type if isinstance(f.type, str) else getattr(f.type, "__name__", str(f.type))
                members[f.name] = {"kind": "property", "sig": "", "returns": kind, "doc": ""}
    # Each class's own dictionary, base classes first (not getmembers_static,
    # which needs Python 3.11).
    raw_members = {}
    for klass in reversed(cls.__mro__[:-1]):
        raw_members.update(vars(klass))
    for name, raw in sorted(raw_members.items()):
        if name.startswith("_"):
            continue
        if isinstance(raw, property):
            _, ret = _signature(raw.fget) if raw.fget else ("", None)
            members[name] = {"kind": "property", "sig": "", "returns": ret, "doc": _doc(raw)}
        elif isinstance(raw, (staticmethod, classmethod)):
            members[name] = _callable(getattr(cls, name), "method")
        elif inspect.isfunction(raw):
            members[name] = _callable(raw, "method")
        elif not callable(raw) and not inspect.isdatadescriptor(raw):
            members.setdefault(name, {"kind": "property", "sig": "", "returns": type(raw).__name__, "doc": ""})
    out = _callable(cls, "class")
    out["returns"] = cls.__name__
    out["members"] = members
    # Attributes set in __init__ (`self.name = ...`), which no inspection of the
    # class object shows.
    try:
        for attr in re.findall(r"^\s+self\.([a-z][A-Za-z0-9_]*)\s*(?::[^=\n]+)?=", inspect.getsource(cls.__init__), re.M):
            members.setdefault(attr, {"kind": "property", "sig": "", "returns": None, "doc": ""})
    except (OSError, TypeError):
        pass
    return out


def _module(mod, names):
    members = {}
    for name in names:
        if name.startswith("_") or not hasattr(mod, name):
            continue
        obj = getattr(mod, name)
        if inspect.isclass(obj):
            members[name] = _class(obj)
        elif inspect.ismodule(obj):
            if obj.__name__.startswith("srtc."):
                own = getattr(obj, "__all__", None) or [
                    n for n, v in vars(obj).items()
                    if not n.startswith("_") and getattr(v, "__module__", None) == obj.__name__
                ]
                members[name] = {"kind": "module", "sig": "", "returns": None, "doc": _doc(obj),
                                 "members": _module(obj, own)}
        elif callable(obj):
            members[name] = _callable(obj, "function")
        else:
            members[name] = {"kind": "variable", "sig": "", "returns": type(obj).__name__, "doc": ""}
    return members


names = list(getattr(srtc, "__all__", None) or [n for n in dir(srtc) if not n.startswith("_")])
names += [n for n, v in vars(srtc).items() if inspect.ismodule(v) and v.__name__.startswith("srtc.") and not n.startswith("_")]
print(json.dumps({"version": getattr(srtc, "__version__", None), "members": _module(srtc, sorted(set(names)))}))
