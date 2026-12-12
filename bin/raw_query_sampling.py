"""Deterministic whole-unit depth matching for Raw Query vNext.

Each draw is a random permutation prefix; select its nearest nonempty prefix.
Reads and fragments are never truncated or duplicated within a draw.
"""
from dataclasses import dataclass
import hashlib
import math
import numpy as np


@dataclass(frozen=True)
class QueryArm:
    name: str
    mate_side: str
    query_ids: np.ndarray
    target_bases: int
    slots: int


@dataclass(frozen=True)
class UnitDraw:
    indices: np.ndarray
    actual_bases: int
    target_bases: int
    available_bases: int
    delta_bases: int
    within_tolerance: bool
    sampling_status: str


@dataclass(frozen=True)
class ReferenceCandidates:
    """Owned, validated IDs for one immutable reference pool and mate side."""
    pool: object
    indices: np.ndarray
    available_bases: int


def prepare_reference_units(pool, mate_side):
    """Prepare once per reference/mate; caller releases before the next pool."""
    ids = _validated_ids(pool, compatible_reference_ids(pool, mate_side))
    available = int(pool.unit_bases[ids].sum(dtype=np.int64))
    ids.flags.writeable = False
    return ReferenceCandidates(pool, ids, available)


def _validate_target(target_bases, tolerance_bp):
    if not isinstance(target_bases, (int, np.integer)) or target_bases < 0:
        raise ValueError('target_bases must be nonnegative integer')
    if not isinstance(tolerance_bp, (int, np.integer)) or tolerance_bp < 0:
        raise ValueError('tolerance_bp must be nonnegative integer')


def _validated_ids(pool, eligible_ids):
    ids = np.asarray(eligible_ids, dtype=np.intp)
    if ids.ndim != 1 or np.any(ids < 0) or np.any(ids >= len(pool)):
        raise ValueError('eligible_ids must be unique in-range unit IDs')
    # arange/flatnonzero already produce strictly increasing unique IDs. Avoid
    # constructing a full unique set for that common case; preserve arbitrary
    # unique input order and the legacy duplicate rejection for all other IDs.
    if len(ids) > 1 and np.any(ids[1:] <= ids[:-1]) and len(np.unique(ids)) != len(ids):
        raise ValueError('eligible_ids must be unique in-range unit IDs')
    return ids


def _draw_candidates(pool, ids, available, rng, target_bases, tolerance_bp):
    if target_bases == 0 or not len(ids):
        return UnitDraw(ids[:0], 0, int(target_bases), 0,
                        -int(target_bases), False, 'NO_ELIGIBLE_UNITS')
    # Retain the full original permutation, including its exact RNG consumption.
    order = rng.permutation(ids)
    accumulated = 0
    best, actual = len(ids), 0
    for start in range(0, len(ids), 65536):
        running = np.cumsum(pool.unit_bases[order[start:start+65536]], dtype=np.int64)
        at = int(np.searchsorted(running, int(target_bases)-accumulated, side='left'))
        if at < len(running):
            best = start + at + 1
            after = accumulated + int(running[at])
            before = accumulated + int(running[at-1]) if at else accumulated
            actual = after
            # The empty prefix is forbidden; ties prefer the shorter nonempty one.
            if start + at > 0 and abs(before-target_bases) <= abs(after-target_bases):
                best -= 1
                actual = before
            break
        accumulated += int(running[-1])
        actual = accumulated
    chosen = order[:best]
    delta = actual - int(target_bases)
    status = 'EXACT' if delta == 0 else 'OVERSHOOT' if delta > 0 else 'UNDERSHOOT'
    return UnitDraw(chosen, actual, int(target_bases), available, delta,
                    abs(delta) <= tolerance_bp, status)


def select_prepared_units(pool, candidates, rng, target_bases, tolerance_bp):
    """Exact legacy draw from cached candidates; immutable pool is required."""
    _validate_target(target_bases, tolerance_bp)
    if not isinstance(candidates, ReferenceCandidates) or candidates.pool is not pool:
        raise ValueError('Prepared candidates belong to a different reference pool')
    return _draw_candidates(pool, candidates.indices, candidates.available_bases,
                            rng, target_bases, tolerance_bp)


def query_arms(pool, sampling_unit, reference_draws):
    """Separate PE mate-stratified draws without dividing query depth by two."""
    if sampling_unit not in ('read', 'fragment'):
        raise ValueError('sampling_unit must be read or fragment')
    if reference_draws < 2:
        raise ValueError('reference_draws must be >=2')
    indices = np.arange(len(pool), dtype=np.intp)
    if sampling_unit == 'fragment':
        return [QueryArm('paired', 'both', indices, int(pool.total_bases), reference_draws)]
    roles = getattr(pool, 'unit_mate_sides', None)
    if roles is None:
        raise ValueError('Read-unit geometry lacks mate-side metadata')
    roles = np.asarray(roles)
    if len(roles) != len(pool):
        raise ValueError('Mate-side metadata length mismatch')
    if (roles == 1).any() and (roles == 2).any() and not np.any(roles == 0):
        left, right = reference_draws // 2, reference_draws - reference_draws // 2
        return [QueryArm('read1', 'read1', indices[roles == 1],
                         int(pool.unit_bases[roles == 1].sum()), left),
                QueryArm('read2', 'read2', indices[roles == 2],
                         int(pool.unit_bases[roles == 2].sum()), right)]
    # Mixed/partial mate information is handled as unstratified independent reads;
    # never drop valid reads silently just to force a two-arm split.
    return [QueryArm('single', 'all', indices, int(pool.total_bases), reference_draws)]


def compatible_reference_ids(pool, mate_side):
    if mate_side not in ('both', 'unpaired', 'all', 'read1', 'read2'):
        raise ValueError('Invalid mate side')
    if mate_side in ('both', 'unpaired', 'all'):
        return np.arange(len(pool), dtype=np.intp)
    roles = getattr(pool, 'unit_mate_sides', None)
    if roles is None:
        raise ValueError('Reference read geometry lacks mate-side metadata')
    side = 1 if mate_side == 'read1' else 2
    return np.flatnonzero(np.asarray(roles) == side).astype(np.intp)


def select_nearest_units(pool, eligible_ids, rng, target_bases, tolerance_bp):
    """Closest nonempty permutation prefix; undershoot is a reported outcome.

    If reference capacity is lower than requested, use every eligible unit and
    report the deficit. Out-of-tolerance draws retain their geometry for QC,
    but must not silently enter an accepted reference distribution.
    """
    _validate_target(target_bases, tolerance_bp)
    ids = _validated_ids(pool, eligible_ids)
    available = int(pool.unit_bases[ids].sum(dtype=np.int64)) if target_bases and len(ids) else 0
    return _draw_candidates(pool, ids, available, rng, target_bases, tolerance_bp)


def high_depth_options(mode='full', target_depth=None):
    """Validate the independent opt-in high-depth interface for plans and specs."""
    if mode not in ('full', 'matched'):
        raise ValueError('high_depth_mode must be full or matched')
    if mode == 'full':
        if target_depth is not None:
            raise ValueError('high_target_depth is only allowed with high_depth_mode=matched')
        return mode, None
    if (target_depth is None or isinstance(target_depth, bool)
            or not math.isfinite(float(target_depth)) or float(target_depth) <= 0):
        raise ValueError('high_target_depth must be explicit, positive and finite for matched mode')
    return mode, float(target_depth)


def sample_high_query(pool, sampling_unit, reference_draws, target_depth,
                      genome_length, tolerance_bp, make_rng):
    """Sample once at combined-mate depth, preserving the original mate mass ratio.

    make_rng(arm_name) returns an independent generator and its provenance token.
    Reference draws subsequently match each arm's achieved mass. Both per-arm
    and combined target tolerances must pass; an unsuccessful sample is QC only.
    """
    requested = float(target_depth) * genome_length
    if not math.isfinite(requested) or not 1 <= round(requested) <= np.iinfo(np.int64).max:
        raise ValueError('high_target_depth must represent at least one in-range aligned base')
    total_target = round(requested)
    total_original = int(pool.total_bases)
    original_arms = query_arms(pool, sampling_unit, reference_draws)
    arms, records, assigned = [], [], 0
    for number, arm in enumerate(original_arms):
        allocation = (total_target - assigned if number == len(original_arms)-1 else
                      (total_target * arm.target_bases + total_original // 2) // total_original
                      if total_original else 0)
        assigned += allocation
        generator, token = make_rng(arm.name)
        selected = select_nearest_units(pool, arm.query_ids, generator, allocation, tolerance_bp)
        identity = pool.source_unit_ids[selected.indices].astype('<i8')
        records.append(dict(name=arm.name, mate_side=arm.mate_side,
                            original_bases=arm.target_bases, target_bases=allocation,
                            actual_bases=selected.actual_bases, delta_bases=selected.delta_bases,
                            selected_units=len(selected.indices), available_bases=selected.available_bases,
                            within_tolerance=selected.within_tolerance, status=selected.sampling_status,
                            rng_sha256=token, selected_ids_sha256=hashlib.sha256(identity.tobytes()).hexdigest()))
        arms.append(QueryArm(arm.name, arm.mate_side, selected.indices, selected.actual_bases, arm.slots))
    indices = np.concatenate([a.query_ids for a in arms])
    actual = sum(a.target_bases for a in arms)
    delta = actual-total_target
    within = all(r['within_tolerance'] for r in records) and abs(delta) <= tolerance_bp
    audit = dict(target_depth=float(target_depth), target_bases=total_target,
                 original_bases=total_original, original_depth=total_original/genome_length,
                 actual_bases=actual, actual_depth=actual/genome_length,
                 delta_bases=delta, tolerance_bp=tolerance_bp, within_tolerance=within,
                 status=('EXACT' if delta == 0 else 'OVERSHOOT' if delta > 0 else 'UNDERSHOOT')
                        if within else 'OUT_OF_TOLERANCE',
                 selected_ids_sha256=hashlib.sha256(pool.source_unit_ids[indices].astype('<i8').tobytes()).hexdigest(),
                 arms=records)
    return indices, arms, audit
