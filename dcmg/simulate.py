
from __future__ import annotations

import time
from dataclasses import dataclass, field
import numpy as np


@dataclass
class Result:
    t: np.ndarray
    x: np.ndarray
    q: np.ndarray
    record_idx: np.ndarray
    n_steps: int = 0
    n_events: int = 0
    events_per_conv: np.ndarray = None
    wall: float = 0.0
    extra: dict = field(default_factory=dict)

    def col(self, dof):
        j = np.searchsorted(self.record_idx, dof)
        assert self.record_idx[j] == dof, "DOF was not recorded"
        return self.x[:, j]


def _rk4(sys, x, u, h):
    k1 = sys.rhs(x, u)
    k2 = sys.rhs(x + 0.5 * h * k1, u)
    k3 = sys.rhs(x + 0.5 * h * k2, u)
    k4 = sys.rhs(x + h * k3, u)
    return x + (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)


class _Bank:
    """Glue: concatenates guards / time events of all controllers."""

    def __init__(self, sys, controllers):
        self.sys, self.ctrls = sys, controllers
        covered = np.concatenate([c.idx for c in controllers]) if controllers else np.zeros(0, int)
        if sorted(covered.tolist()) != list(range(sys.n_conv)):
            raise ValueError("every converter must be driven by exactly one controller")

    def guards(self, t, x, u):
        parts, owners = [], []
        for ci, c in enumerate(self.ctrls):
            g = c.guard(t, x, u[c.idx], self.sys)
            if g is not None:
                parts.append(g); owners.append(np.full(g.size, ci))
        if not parts:
            return np.zeros(0), np.zeros(0, int), None
        return np.concatenate(parts), np.concatenate(owners), None

    def jump_state_events(self, t, x, u):
        """Apply jump map to every controller whose guard is >= 0."""
        n = 0
        for c in self.ctrls:
            g = c.guard(t, x, u[c.idx], self.sys)
            if g is None:
                continue
            mask = g >= 0
            if mask.any():
                u[c.idx] = c.jump(t, x, u[c.idx], mask, self.sys)
                self.ev[c.idx[mask]] += 1
                n += int(mask.sum())
        return n

    def next_time_event(self, t, u):
        tn = np.inf
        for c in self.ctrls:
            te = c.next_event_time(t, u[c.idx])
            if te is not None and te.size:
                tn = min(tn, float(te.min()))
        return tn

    def jump_time_events(self, t, x, u, tol):
        n = 0
        for c in self.ctrls:
            te = c.next_event_time(t - tol, u[c.idx])
            if te is None:
                continue
            mask = te <= t + tol
            if mask.any():
                new = c.jump(t, x, u[c.idx], mask, self.sys)
                changed = new != u[c.idx]
                u[c.idx] = new
                self.ev[c.idx[changed]] += 1
                n += int(changed.sum())
        return n


class SwitchingMode:
    """Strategy interface for advancing one simulator interval."""

    def advance(self, t, t_lim, x, u, bank, sys, dt, max_events_per_step):
        raise NotImplementedError


class RootFinder:
    """Interface for locating a guard crossing in a normalized step."""

    def locate(self, guard, lo, hi, flo, fhi, tolerance):
        raise NotImplementedError


class LinearInterpolationRootFinder(RootFinder):
    """Safeguarded false-position refinement with a fixed iteration budget."""

    def __init__(self, iterations=8):
        self.iterations = iterations

    def locate(self, guard, lo, hi, flo, fhi, tolerance):
        side = 0
        for _ in range(self.iterations):
            theta = lo + (hi - lo) * flo / (flo - fhi)
            value = guard(theta)
            if value >= 0:
                hi, fhi = theta, value
                if side == 1:
                    flo *= 0.5
                side = 1
            else:
                lo, flo = theta, value
                if side == -1:
                    fhi *= 0.5
                side = -1
            if hi - lo < tolerance:
                break
        return hi


class IllinoisRootFinder(RootFinder):
    """Illinois regula-falsi root finder for bracketed guard crossings."""

    def __init__(self, iterations=8):
        self.iterations = iterations

    def locate(self, guard, lo, hi, flo, fhi, tolerance):
        for _ in range(self.iterations):
            theta = lo + (hi - lo) * flo / (flo - fhi)
            value = guard(theta)
            if value >= 0:
                hi, fhi = theta, value
                flo *= 0.5
            else:
                lo, flo = theta, value
                fhi *= 0.5
            if hi - lo < tolerance:
                break
        return hi


def _advance_hybrid(t, t_lim, x, u, bank, sys, max_events_per_step,
                    event_iterations=8, project_events=False, root_finder=None):
    t_lim = min(t_lim, bank.next_time_event(t, u))
    k = 0
    while bank.jump_state_events(t, x, u):
        k += 1
        if k > max_events_per_step:
            raise RuntimeError(f"Zeno-like chattering at t={t}")
    h = t_lim - t
    g0, _, _ = bank.guards(t, x, u)
    x1 = _rk4(sys, x, u, h)
    g1, _, _ = bank.guards(t_lim, x1, u)
    if g1.size and (g1 >= 0).any():
        cr = np.nonzero(g1 >= 0)[0]
        theta = g0[cr] / (g0[cr] - g1[cr])
        j = cr[np.argmin(theta)]
        lo, hi, glo, ghi = 0.0, 1.0, g0[j], g1[j]
        if root_finder is None:
            root_finder = LinearInterpolationRootFinder(event_iterations)
        guard = lambda theta: bank.guards(
            t + theta * h, _rk4(sys, x, u, theta * h), u
        )[0][j]
        hi = root_finder.locate(guard, lo, hi, glo, ghi, 1e-12 / max(h, 1e-30))
        h = hi * h
        x = _rk4(sys, x, u, h)
        t = t + h
        if project_events:
            g, _, _ = bank.guards(t, x, u)
            direction = sys.rhs(x, u)
            eps = 1e-8 / max(1.0, np.linalg.norm(direction))
            dg = (bank.guards(t, x + eps * direction, u)[0] - g) / eps
            if abs(dg[j]) > 1e-14:
                x = x - (g[j] / dg[j]) * direction
        n = bank.jump_state_events(t, x, u)
        k += n
    else:
        x, t = x1, t_lim
    n = bank.jump_time_events(t, x, u, 1e-12)
    return x, t, k + n, 1


class EventDrivenMode(SwitchingMode):
    """Locate state-dependent switch events with bounded refinement."""

    def __init__(self, event_iterations=8, project_events=False,
                 root_finder=None):
        self.event_iterations = event_iterations
        self.project_events = project_events
        self.root_finder = root_finder

    def advance(self, t, t_lim, x, u, bank, sys, dt, max_events_per_step):
        return _advance_hybrid(
            t, t_lim, x, u, bank, sys, max_events_per_step,
            self.event_iterations, self.project_events, self.root_finder)


class SampledMode(SwitchingMode):
    """Update switches on the fixed time grid and use zero-order hold."""

    def advance(self, t, t_lim, x, u, bank, sys, dt, max_events_per_step):
        for c in bank.ctrls:
            new = c.sample(t, x, u[c.idx], sys)
            bank.ev[c.idx[new != u[c.idx]]] += 1
            u[c.idx] = new
        return _rk4(sys, x, u, t_lim - t), t_lim, 0, 1


class AveragedMode(SwitchingMode):
    """Replace binary switches with controller-provided equivalent duty ratios."""

    def advance(self, t, t_lim, x, u, bank, sys, dt, max_events_per_step):
        for c in bank.ctrls:
            u[c.idx] = c.duty(t, x, u, sys, dt=dt)
        return _rk4(sys, x, u, t_lim - t), t_lim, 0, 1


class NonExactZeroCrossingMode(SwitchingMode):
    """Detect crossings at step endpoints without locating their exact time."""

    def advance(self, t, t_lim, x, u, bank, sys, dt, max_events_per_step):
        t_lim = min(t_lim, bank.next_time_event(t, u))
        x1 = _rk4(sys, x, u, t_lim - t)
        g1, _, _ = bank.guards(t_lim, x1, u)
        n = 0
        if g1.size and (g1 >= 0).any():
            n = bank.jump_state_events(t_lim, x1, u)
        n += bank.jump_time_events(t_lim, x1, u, 1e-12)
        return x1, t_lim, n, 1


class ReducedOrderMode(AveragedMode):
    """Reduced-fidelity model using equivalent-control dynamics.

    This removes individual switch events while retaining the assembled state
    vector. State-space reduction can be layered on later through a reduced
    system adapter without changing the switching strategy API.
    """


class LinearizedProjectionMode(EventDrivenMode):
    """Cheap event prediction followed by projection onto the guard surface."""

    def __init__(self):
        super().__init__(
            event_iterations=0,
            project_events=True,
            root_finder=LinearInterpolationRootFinder(iterations=0),
        )


def _make_mode(mode):
    if isinstance(mode, SwitchingMode):
        return mode
    modes = {
        "hybrid": EventDrivenMode(),
        "sampled": SampledMode(),
        "averaged": AveragedMode(),
        "non_exact": NonExactZeroCrossingMode(),
        "reduced_order": ReducedOrderMode(),
        "linearized": LinearizedProjectionMode(),
    }
    try:
        return modes[mode]
    except KeyError:
        raise ValueError(f"unknown switching mode: {mode}") from None


def simulate(sys, controllers, t_end, x0=None, mode="hybrid", dt=1e-6,
             supervisors=(), actions=(), record_dt=None, record_idx=None,
             max_events_per_step=50):
    """Integrate the closed-loop microgrid."""
    x = sys.initial_state() if x0 is None else np.array(x0, float)
    bank = _Bank(sys, controllers)
    bank.ev = np.zeros(sys.n_conv, dtype=np.int64)
    u = np.zeros(sys.n_conv)
    for c in controllers:
        u[c.idx] = c.initial_q(0.0, x, sys)
    mode = _make_mode(mode)
    if isinstance(mode, AveragedMode):
        for c in controllers:
            u[c.idx] = c.duty(0.0, x, u, sys, dt=dt)

    rec_idx = np.arange(sys.n_dof) if record_idx is None else np.sort(np.asarray(record_idx))
    T, X, Q = [0.0], [x[rec_idx].copy()], [u.copy()]
    next_rec = record_dt or 0.0

    sup_next = [s.period for s in supervisors]
    acts = sorted(actions, key=lambda a: a[0])
    ai = 0
    t = 0.0
    n_steps = n_events = 0
    tol_t = 1e-12
    wall0 = time.perf_counter()

    while t < t_end - tol_t:
        t_lim = min(t + dt, t_end)
        if sup_next:
            t_lim = min(t_lim, min(sup_next))
        if ai < len(acts):
            t_lim = min(t_lim, acts[ai][0])

        x, t, step_events, step_count = mode.advance(
            t, t_lim, x, u, bank, sys, dt, max_events_per_step)
        n_events += step_events
        n_steps += step_count

        for i, s in enumerate(supervisors):
            if t >= sup_next[i] - tol_t:
                s.update(t, x, sys)
                sup_next[i] += s.period
        while ai < len(acts) and t >= acts[ai][0] - tol_t:
            acts[ai][1](sys)
            ai += 1
        if record_dt is None or t >= next_rec - tol_t:
            T.append(t); X.append(x[rec_idx].copy()); Q.append(u.copy())
            if record_dt:
                next_rec += record_dt

    if not isinstance(mode, EventDrivenMode):
        n_events = int(bank.ev.sum())
    return Result(t=np.array(T), x=np.array(X), q=np.array(Q), record_idx=rec_idx,
                  n_steps=n_steps, n_events=n_events, events_per_conv=bank.ev.copy(),
                  wall=time.perf_counter() - wall0)
