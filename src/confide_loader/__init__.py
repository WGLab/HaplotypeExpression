"""CONFIDE loader -- turns LongAllele dumps + GTEx WGS + reference FASTA into the training schema.

Implements ``notes/internal_refs/data_contract.md`` (v3.1). See
``notes/brainstorm/2026-06-13_loader_implementation_plan.md`` for the build architecture.

P3.1: ``contract`` schema + ``window`` tier logic + test fixtures.
P3.2: ``wgs_cache`` -- Pass A reader (needs pyarrow; imported lazily, NOT re-exported here so that
``confide_loader.contract`` / ``.window`` stay importable in a stdlib-only env). Use
``from confide_loader.wgs_cache import WgsCache``.
Later: ``io`` / ``aggregate`` / ``reconcile`` / ``l1`` / ``l2`` / ``l3``.
"""

from . import contract, window

__all__ = ["contract", "window"]
