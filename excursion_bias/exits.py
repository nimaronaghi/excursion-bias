"""Competing first exits on a top-hat walk. No interpolation between monitoring nodes."""

import numpy as np
from scipy.special import ndtr

from .estimators import integrated
from .walks import monitoring_grid, residual_walk

DEPTH, HEIGHT = 2.81, 1.686
# label, lower distance, upper distance, monitoring stride
WALLS = (
    ("void", DEPTH, HEIGHT, 1),
    ("turn", DEPTH, 1.06, 1),
    ("eds", 2.717, HEIGHT, 1),
    ("coarse", DEPTH, HEIGHT, 4),
)
CHANNELS = ("halo", "lower", "void", "repeat")
CASES = ("halo", "lower", *(wall[0] for wall in WALLS))
EDGES = np.arange(81) / 4


class ExitInterval:
    """Bounds on intercepts still inside. Freeze at equality once the set empties."""

    def __init__(self, size, depth, height):
        self.lower = np.full(size, -np.inf)
        self.upper = np.full(size, np.inf)
        self.depth = depth
        self.height = height

    def update(self, x):
        # Only one side can shrink past the previous interval at a single node.
        # Clip *before* forgetting which side absorbed the final survivors.
        np.maximum(self.lower, np.minimum(-self.depth - x, self.upper), out=self.lower)
        np.minimum(self.upper, np.maximum(self.height - x, self.lower), out=self.upper)


def lower_moments(limit, sd):
    """Mean CDF, first and second shift derivatives for A + shift <= limit."""
    z = limit / sd
    pdf = np.exp(-0.5 * z**2) / np.sqrt(2 * np.pi)
    weighted = np.multiply(z, pdf, out=np.zeros_like(pdf), where=pdf != 0)
    return ndtr(z).mean(), -pdf.mean() / sd, -weighted.mean() / sd**2


def increment(previous, current, sd, *, upper=False):
    """Average over newly captured intercept intervals without subtracting CDF means."""
    changed = current > previous
    if not np.any(changed):
        return 0.0, 0.0, 0.0
    pair = np.stack((previous[changed], current[changed]))
    mass, d1, d2 = integrated(pair, 0.0, sd**2)
    # For lower hits the absorbed set is A <= limit. Reflecting A gives
    # the upper-tail integral with the opposite direction of uniform shift.
    n = previous.size
    return mass.sum() / n, (1 if upper else -1) * d1.sum() / n, d2.sum() / n


def correlated_batch(size, rng, anchor=0.0625, step=0.0125):
    """Return integrated (p,d1,d2) and integer counts for a single shared batch.

    The first reporting interval includes any hit at the anchor. The path is
    unmonitored before then. Repeat means lower, return to zero, lower again,
    with no upper veto. It uses the sampled intercept throughout.
    """
    if not 0 < anchor < EDGES[1]:
        raise ValueError("anchor must lie inside the first bin")
    grid, nodes = monitoring_grid(np.r_[anchor, EDGES[1:]], step, stride=4)
    sd = np.sqrt(5 * anchor / 6)
    a = rng.normal(0, sd, size)
    states = [ExitInterval(size, d, c) for _, d, c, _ in WALLS]
    minimum = np.full(size, np.inf)
    maximum = np.full(size, -np.inf)
    returned = np.zeros(size, dtype=bool)
    repeated = returned.copy()
    accepted = returned.copy()
    weights = np.zeros((len(CASES), 3, len(EDGES) - 1))
    previous = np.full((len(CASES), size), -np.inf)
    counts = np.zeros((len(CHANNELS), len(EDGES)), dtype=np.int64)
    edge = 1
    for i, (x, _) in enumerate(residual_walk(grid, size, rng)):
        np.minimum(minimum, x, out=minimum)
        np.maximum(maximum, x, out=maximum)
        # Track the sampled event explicitly. A frozen interval does not
        # record which wall owned its endpoint in an exact floating-point tie.
        height = a + x
        accepted |= (height <= -DEPTH) & (a + maximum < HEIGHT)
        returned |= (a + minimum <= -DEPTH) & (height >= 0)
        repeated |= returned & (height <= -DEPTH)
        for state, (_, _, _, stride) in zip(states, WALLS):
            if i % stride == 0:
                state.update(x)
        if i != nodes[edge]:
            continue

        limits = (maximum - HEIGHT, -DEPTH - minimum, *(state.lower for state in states))
        for k, limit in enumerate(limits):
            weights[k, :, edge - 1] = increment(previous[k], limit, sd, upper=(k == 0))
            previous[k] = limit
        counts[:, edge] = (
            np.count_nonzero(a + maximum >= HEIGHT),
            np.count_nonzero(a + minimum <= -DEPTH),
            accepted.sum(),
            repeated.sum(),
        )
        edge += 1
    return weights, np.diff(counts)
