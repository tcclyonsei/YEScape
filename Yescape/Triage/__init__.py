"""Yescape.Triage: Density-sensitivity triage and GFN2-xTB reaction analysis.

Provides both the `Triage` workflow class and direct access to all functions and
models in `external/triage` (`predict`, `compute_gfn2_xtb`, `webui`, `decompose`,
`applicability`, `aggregate`, `triage_band`, `classify_coverage`, `launch_webui`).
"""
from __future__ import annotations

import sys
import types

from .core import (
    BANDS,
    CALIBRATED_ELEMENTS,
    FLAG,
    LEVERS,
    SUPPORTED_ELEMENTS,
    Triage,
    TriageResult,
    TriageTranspiler,
    _find_triage_command,
    _find_triage_dir,
    classify_coverage,
    launch_webui,
    load_triage_module,
    triage_band,
)

__all__ = [
    'Triage',
    'TriageResult',
    'TriageTranspiler',
    'FLAG',
    'BANDS',
    'LEVERS',
    'CALIBRATED_ELEMENTS',
    'SUPPORTED_ELEMENTS',
    'triage_band',
    'classify_coverage',
    'load_triage_module',
    'launch_webui',
    '_find_triage_dir',
    '_find_triage_command',
]


class _CallableTriageModule(types.ModuleType):
    """Module subclass that allows `Yescape.Triage(...)` to instantiate `Triage(...)` directly
    while remaining a standard package module (`from Yescape.Triage import Triage, triage_band, ...`).
    """

    def __call__(self, *args, **kwargs):
        return Triage(*args, **kwargs)

    def __instancecheck__(self, instance):
        return isinstance(instance, Triage)

    def __subclasscheck__(self, subclass):
        return issubclass(subclass, Triage)

    def __getattr__(self, name: str):
        if name in ('predict', 'compute_gfn2_xtb', 'webui'):
            return load_triage_module(name)
        pred_mod = load_triage_module('predict')
        if hasattr(pred_mod, name):
            return getattr(pred_mod, name)
        raise AttributeError(f"module 'Yescape.Triage' has no attribute {name!r}")


sys.modules[__name__].__class__ = _CallableTriageModule
