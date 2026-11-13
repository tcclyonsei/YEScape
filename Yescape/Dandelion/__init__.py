"""Yescape.Dandelion (aliased as Yescape.Dand): Automated chemical reaction space sampling.

Exposes the `Dandelion` (`Dand`) workflow class and lazy access to submodules in
`external/dand/dandelion` (`dandelion_prep`, `dandelion_sample`, `dandelion_refine`,
`prep`, `segsm`, `neb`, `refine`, `utils`, `cli`).
"""
from __future__ import annotations

import sys
import types

from .core import (
    STAGES,
    Dand,
    Dandelion,
    _find_dand_command,
    _find_dand_dir,
    load_dandelion_module,
)

__all__ = [
    'Dandelion',
    'Dand',
    'STAGES',
    'load_dandelion_module',
    '_find_dand_dir',
    '_find_dand_command',
]


class _CallableDandelionModule(types.ModuleType):
    """Module subclass allowing `Yescape.Dandelion(...)` or `Yescape.Dand(...)` to instantiate
    `Dandelion(...)` directly while also serving as a package namespace.
    """

    def __call__(self, *args, **kwargs):
        return Dandelion(*args, **kwargs)

    def __instancecheck__(self, instance):
        return isinstance(instance, Dandelion)

    def __subclasscheck__(self, subclass):
        return issubclass(subclass, Dandelion)

    def __getattr__(self, name: str):
        if name in ('prep', 'segsm', 'neb', 'refine', 'utils', 'cli',
                    'dandelion_prep', 'dandelion_sample', 'dandelion_refine'):
            return load_dandelion_module(name)
        mod = load_dandelion_module(None)
        if hasattr(mod, name):
            return getattr(mod, name)
        raise AttributeError(f"module 'Yescape.Dandelion' has no attribute {name!r}")


sys.modules[__name__].__class__ = _CallableDandelionModule
