"""Pure-stdlib binomial confidence helpers for TBScape clonality checks."""

from __future__ import annotations

import math

ONE_SIDED_95_Z = 1.6448536269514722


def _validate_counts(successes: int, total: int, z: float) -> None:
    if isinstance(successes, bool) or isinstance(total, bool):
        raise ValueError("Binomial counts must be integers, not booleans.")
    if total <= 0:
        raise ValueError(f"Binomial trial count must be positive, got {total}.")
    if successes < 0 or successes > total:
        raise ValueError(
            f"Binomial success count out of domain [0, {total}]: got {successes}."
        )
    if not math.isfinite(z) or z < 0.0:
        raise ValueError(f"Z-score must be finite and non-negative, got {z!r}.")


def wilson_lower_bound(successes: int, total: int, z: float = ONE_SIDED_95_Z) -> float:
    """Return the lower Wilson score bound for successes / total in [0.0, 1.0]."""
    _validate_counts(successes, total, z)
    p_hat = successes / total
    z2 = z * z
    denom = 1.0 + z2 / total
    center = (p_hat + z2 / (2.0 * total)) / denom
    radicand = max(0.0, (p_hat * (1.0 - p_hat) + z2 / (4.0 * total)) / total)
    half = (z * math.sqrt(radicand)) / denom
    return max(0.0, center - half)


def wilson_upper_bound(successes: int, total: int, z: float = ONE_SIDED_95_Z) -> float:
    """Return the upper Wilson score bound for successes / total in [0.0, 1.0]."""
    _validate_counts(successes, total, z)
    p_hat = successes / total
    z2 = z * z
    denom = 1.0 + z2 / total
    center = (p_hat + z2 / (2.0 * total)) / denom
    radicand = max(0.0, (p_hat * (1.0 - p_hat) + z2 / (4.0 * total)) / total)
    half = (z * math.sqrt(radicand)) / denom
    return min(1.0, center + half)
