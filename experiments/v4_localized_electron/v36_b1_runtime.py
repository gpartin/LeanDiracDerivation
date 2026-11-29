"""Activate the V3.6 equal-grade normalization in one experiment process.

Historical source files and B=1197 artifacts remain unchanged. This module
changes only imported Python module globals in the current process before a
fresh V3.6 evidence artifact is generated.
"""

from __future__ import annotations


B = 1.0
KAPPA = 19.0


def activate() -> None:
    import canonical_noncoplanar_bifurcation_audit as native_time
    import edge_snap_action_rank as rank
    import live_clifford_bond_action as action
    import localized_stability as native

    rank.B = B
    rank.KAPPA = KAPPA
    rank.lock_inertia()
    native.B = B
    native_time.B = B
    action.KAPPA = KAPPA
    action.SCALE = B

    configuration = {
        "B": native_time.B,
        "kappa": action.KAPPA,
        "scale": action.SCALE,
        "link": action.LINK_SOURCE,
        "spacetime": action.SPACETIME_PLAQUETTE_SCALE,
        "parallel_matched": action.PARALLEL_MATCHED_SCALE,
        "parallel_potential": action.PARALLEL_MATCHED_POTENTIAL_SCALE,
        "optional": [
            action.PLAQUETTE_SCALE,
            action.SYMPLECTIC_PLAQUETTE_SCALE,
            action.PARALLEL_OVERLAP_SCALE,
            action.PARALLEL_FACE_SCALE,
            action.TRIANGLE_DELTA_SCALE,
            action.MATERIAL_AREA_SCALE,
        ],
        "chi_payload": action.CHI_PAYLOAD,
    }
    expected = {
        "B": 1.0,
        "kappa": 19.0,
        "scale": 1.0,
        "link": "joint_face_laplacian_plus_frame_oscillator",
        "spacetime": 6 / 361,
        "parallel_matched": 1.0,
        "parallel_potential": 1.0,
        "optional": [0.0] * 6,
        "chi_payload": 1.0,
    }
    if configuration != expected:
        raise RuntimeError(
            f"V3.6 B=1 runtime configuration mismatch: {configuration}")
