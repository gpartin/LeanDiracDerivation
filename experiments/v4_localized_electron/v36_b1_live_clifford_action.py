"""Provenance facade for the V3.6-normalized V4 research action."""

from __future__ import annotations

import v36_b1_runtime

v36_b1_runtime.activate()

import live_clifford_bond_action as base


B = v36_b1_runtime.B
KAPPA = v36_b1_runtime.KAPPA
SCALE = base.SCALE
LINK_SOURCE = base.LINK_SOURCE
SPACETIME_PLAQUETTE_SCALE = base.SPACETIME_PLAQUETTE_SCALE
PARALLEL_MATCHED_SCALE = base.PARALLEL_MATCHED_SCALE
PARALLEL_MATCHED_POTENTIAL_SCALE = base.PARALLEL_MATCHED_POTENTIAL_SCALE
PLAQUETTE_SCALE = base.PLAQUETTE_SCALE
SYMPLECTIC_PLAQUETTE_SCALE = base.SYMPLECTIC_PLAQUETTE_SCALE
PARALLEL_OVERLAP_SCALE = base.PARALLEL_OVERLAP_SCALE
PARALLEL_FACE_SCALE = base.PARALLEL_FACE_SCALE
TRIANGLE_DELTA_SCALE = base.TRIANGLE_DELTA_SCALE
MATERIAL_AREA_SCALE = base.MATERIAL_AREA_SCALE
CHI_PAYLOAD = base.CHI_PAYLOAD


def interval(left, right, dt):
    v36_b1_runtime.activate()
    return base.interval(left, right, dt)


def del_residual(previous, current, following, dt):
    v36_b1_runtime.activate()
    return base.del_residual(previous, current, following, dt)
