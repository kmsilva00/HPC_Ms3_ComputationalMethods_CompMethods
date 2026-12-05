from __future__ import annotations

from dataclasses import dataclass
import numpy as np
import scipy.sparse as sp

from .elements import (BuckConverter, ConstantCurrentLoad,
                       ConstantPowerLoad, Line, ResistiveLoad, cpl_current)


@dataclass(frozen=True)
class ParallelBuckStateMap:
    """Global DOF mapping for converter branches connected to one common bus."""

    converter_current_dof: np.ndarray
    converter_voltage_dof: np.ndarray
    line_current_dof: np.ndarray
    line_current_sign: np.ndarray
    bus_voltage_dof: int
    converter_element: np.ndarray
    line_element: np.ndarray


def parallel_buck_state_map(sys):
    """Map each buck and its unique line branch to the common bus.

    The line-current sign is positive from the converter node toward the bus,
    independent of the ``Line(a, b)`` endpoint ordering.
    """
    elements = sys.network.elements
    if len(sys.conn) != len(elements):
        raise ValueError("assembled connectivity does not match network elements")

    converter_elements = [
        k for k, element in enumerate(elements)
        if isinstance(element, BuckConverter)
    ]
    line_elements = [
        k for k, element in enumerate(elements)
        if isinstance(element, Line)
    ]
    if not converter_elements:
        raise ValueError("network contains no buck converters")
    if len(converter_elements) != sys.n_conv:
        raise ValueError("assembled converter indices do not match network")

    n_conv = len(converter_elements)
    current_dof = np.empty(n_conv, dtype=np.int64)
    voltage_dof = np.empty(n_conv, dtype=np.int64)
    line_dof = np.empty(n_conv, dtype=np.int64)
    line_sign = np.empty(n_conv, dtype=np.int64)
    line_for_converter = np.empty(n_conv, dtype=np.int64)
    bus_nodes = []
    used_lines = set()

    for converter_id, converter_element in enumerate(converter_elements):
        converter = elements[converter_element]
        converter_node = converter.node
        if sys.conv_node[converter_id] != converter_node:
            raise ValueError("assembled converter/node mapping is inconsistent")
        if sys.conv_state[converter_id] != sys.conn[converter_element][0]:
            raise ValueError("assembled converter/current mapping is inconsistent")

        candidates = []
        for line_element in line_elements:
            line = elements[line_element]
            if line.a == converter_node and line.b != converter_node:
                candidates.append((line_element, line.b, 1))
            elif line.b == converter_node and line.a != converter_node:
                candidates.append((line_element, line.a, -1))

        if len(candidates) != 1:
            raise ValueError(
                f"buck converter at node {converter_node} must have exactly "
                f"one incident line to the common bus; found {len(candidates)}"
            )
        line_element, bus_node, sign = candidates[0]
        if line_element in used_lines:
            raise ValueError("a line branch cannot belong to multiple converters")
        used_lines.add(line_element)

        current_dof[converter_id] = sys.conv_state[converter_id]
        voltage_dof[converter_id] = converter_node
        line_dof[converter_id] = sys.conn[line_element][0]
        line_sign[converter_id] = sign
        line_for_converter[converter_id] = line_element
        bus_nodes.append(bus_node)

    bus_node = bus_nodes[0]
    if any(node != bus_node for node in bus_nodes[1:]):
        raise ValueError("all converter branches must connect to the same bus")

    return ParallelBuckStateMap(
        converter_current_dof=current_dof,
        converter_voltage_dof=voltage_dof,
        line_current_dof=line_dof,
        line_current_sign=line_sign,
        bus_voltage_dof=bus_node,
        converter_element=np.asarray(converter_elements, dtype=np.int64),
        line_element=line_for_converter,
    )


class PartitionedSystem:
    """Local RHS for parallel bucks with a replicated common-bus voltage.

    ``local_state`` rows are ordered as buck current, converter voltage, and
    converter-to-bus line current. ``rhs`` returns the corresponding local
    derivatives and the replicated bus-voltage derivative. A communicator is
    duck-typed; only its ``allreduce`` method is required. Callers must provide
    the same synchronized bus voltage on each process.
    """

    def __init__(self, sys, local_converter_ids, comm=None):
        self.sys = sys
        self.mapping = parallel_buck_state_map(sys)
        self.rhs_evaluations = 0
        ids = np.asarray(local_converter_ids)
        if ids.ndim != 1 or (
            ids.size and not np.issubdtype(ids.dtype, np.integer)
        ):
            raise ValueError("local_converter_ids must be a one-dimensional integer array")
        self.local_converter_ids = ids.astype(np.int64, copy=True)
        if np.unique(self.local_converter_ids).size != self.local_converter_ids.size:
            raise ValueError("local_converter_ids must be unique")
        if np.any(self.local_converter_ids < 0) or np.any(
            self.local_converter_ids >= sys.n_conv
        ):
            raise ValueError("local_converter_ids contains an invalid converter index")
        if comm is not None and not callable(getattr(comm, "allreduce", None)):
            raise ValueError("comm must provide a callable allreduce method")
        self.comm = comm

        elements = sys.network.elements
        mapped_lines = set(self.mapping.line_element.tolist())
        all_lines = {
            k for k, element in enumerate(elements) if isinstance(element, Line)
        }
        if mapped_lines != all_lines:
            raise ValueError("every line in the network must belong to one converter")

        for element in elements:
            if isinstance(element, (BuckConverter, Line)):
                continue
            if isinstance(element, (ResistiveLoad, ConstantCurrentLoad,
                                    ConstantPowerLoad)):
                if element.node != self.mapping.bus_voltage_dof:
                    raise ValueError("loads must be connected to the common bus")
                if isinstance(element, ResistiveLoad) and (
                    not np.isfinite(element.R) or element.R <= 0
                ):
                    raise ValueError("bus resistance must be finite and positive")
                continue
            raise ValueError(
                f"unsupported element for parallel-buck partitioning: "
                f"{type(element).__name__}"
            )

        converter_elements = self.mapping.converter_element[self.local_converter_ids]
        line_elements = self.mapping.line_element[self.local_converter_ids]
        converters = [elements[k] for k in converter_elements]
        lines = [elements[k] for k in line_elements]
        self.E = np.asarray([element.E for element in converters], dtype=float)
        self.L = np.asarray([element.L for element in converters], dtype=float)
        self.rL = np.asarray([element.rL for element in converters], dtype=float)
        self.C = sys.m[self.mapping.converter_voltage_dof[
            self.local_converter_ids
        ]].copy()
        self.R_line = np.asarray([element.R for element in lines], dtype=float)
        self.L_line = np.asarray([element.L for element in lines], dtype=float)
        self.line_current_sign = self.mapping.line_current_sign[
            self.local_converter_ids
        ].copy()

        bus = self.mapping.bus_voltage_dof
        self.C_bus = float(sys.m[bus])
        self.load_conductance = sum(
            1.0 / element.R
            for element in elements
            if isinstance(element, ResistiveLoad)
        )
        self.constant_current = sum(
            element.I
            for element in elements
            if isinstance(element, ConstantCurrentLoad)
        )
        cpls = [
            element for element in elements
            if isinstance(element, ConstantPowerLoad)
        ]
        self.cpl_power = np.asarray([element.P for element in cpls], dtype=float)
        self.cpl_vmin = np.asarray([element.v_min for element in cpls], dtype=float)

    @property
    def n_local_converters(self):
        return self.local_converter_ids.size

    def _checked_state(self, local_state):
        state = np.asarray(local_state, dtype=float)
        expected = (self.n_local_converters, 3)
        if state.shape != expected:
            raise ValueError(f"local_state must have shape {expected}")
        return state

    def state_from_global(self, x):
        """Gather this rank's branch states from a monolithic state vector."""
        x = np.asarray(x, dtype=float)
        if x.shape != (self.sys.n_dof,):
            raise ValueError(f"x must have shape ({self.sys.n_dof},)")
        ids = self.local_converter_ids
        return np.column_stack((
            x[self.mapping.converter_current_dof[ids]],
            x[self.mapping.converter_voltage_dof[ids]],
            self.line_current_sign * x[self.mapping.line_current_dof[ids]],
        ))

    def state_for_local_controllers(self, local_state, v_bus):
        """Build a global-shaped view with this rank's states and the bus.

        Non-owned converter states are zero placeholders. Built-in controllers
        that use only their own converter and the common bus can evaluate guards
        on this view without exchanging remote branch states.
        """
        state = self._checked_state(local_state)
        bus_voltage = np.asarray(v_bus, dtype=float)
        if bus_voltage.ndim != 0:
            raise ValueError("v_bus must be a scalar")
        x = np.zeros(self.sys.n_dof)
        ids = self.local_converter_ids
        x[self.mapping.converter_current_dof[ids]] = state[:, 0]
        x[self.mapping.converter_voltage_dof[ids]] = state[:, 1]
        x[self.mapping.line_current_dof[ids]] = (
            self.line_current_sign * state[:, 2]
        )
        x[self.mapping.bus_voltage_dof] = float(bus_voltage)
        return x

    def local_line_current(self, local_state):
        """Sum local line currents, positive toward the common bus."""
        state = self._checked_state(local_state)
        return float(state[:, 2].sum())

    def global_bus_derivative(
        self, local_state, v_bus, total_line_current=None
    ):
        """Evaluate the bus derivative using the global total line current."""
        state = self._checked_state(local_state)
        bus_voltage = np.asarray(v_bus, dtype=float)
        if bus_voltage.ndim != 0:
            raise ValueError("v_bus must be a scalar")
        v_bus = float(bus_voltage)
        if total_line_current is None:
            local_total = self.local_line_current(state)
            if self.comm is not None:
                total_line_current = self.comm.allreduce(local_total)
            elif self.n_local_converters == self.sys.n_conv:
                total_line_current = local_total
            else:
                raise ValueError(
                    "a partition needs comm.allreduce or total_line_current "
                    "to evaluate the common-bus equation"
                )
        elif np.asarray(total_line_current).ndim != 0:
            raise ValueError("total_line_current must be a scalar")
        load_current = (
            self.load_conductance * v_bus + self.constant_current
        )
        if self.cpl_power.size:
            load_current += np.sum(
                cpl_current(v_bus, self.cpl_power, self.cpl_vmin)
            )
        return (float(total_line_current) - load_current) / self.C_bus

    def rhs(self, local_state, u, v_bus, total_line_current=None):
        """Return ``(local_state_dot, v_bus_dot)`` for one RHS evaluation."""
        self.rhs_evaluations += 1
        state = self._checked_state(local_state)
        u = np.asarray(u, dtype=float)
        if u.shape != (self.n_local_converters,):
            raise ValueError(
                f"u must have shape ({self.n_local_converters},)"
            )
        i_buck, v_converter, i_line = state.T
        local_derivative = np.column_stack((
            (self.E * u - v_converter - self.rL * i_buck) / self.L,
            (i_buck - i_line) / self.C,
            (v_converter - v_bus - self.R_line * i_line) / self.L_line,
        ))
        bus_derivative = self.global_bus_derivative(
            state, v_bus, total_line_current=total_line_current
        )
        return local_derivative, bus_derivative


def partitioned_rk4_step(system, local_state, u, v_bus, h):
    """Advance one coupled partitioned step with four synchronized RHS calls."""
    if not np.isfinite(h) or h < 0:
        raise ValueError("h must be finite and non-negative")
    state = system._checked_state(local_state).copy()
    u = np.asarray(u, dtype=float)
    if u.shape != (system.n_local_converters,):
        raise ValueError(f"u must have shape ({system.n_local_converters},)")
    v_bus = float(v_bus)

    k1, b1 = system.rhs(state, u, v_bus)
    k2, b2 = system.rhs(
        state + 0.5 * h * k1, u, v_bus + 0.5 * h * b1
    )
    k3, b3 = system.rhs(
        state + 0.5 * h * k2, u, v_bus + 0.5 * h * b2
    )
    k4, b4 = system.rhs(state + h * k3, u, v_bus + h * b3)
    next_state = state + (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
    next_bus = v_bus + (h / 6.0) * (b1 + 2 * b2 + 2 * b3 + b4)
    return next_state, next_bus


def bus_graph(sys, conv_weight=4, line_weight=1):
    net = sys.network
    nb = sys.n_nodes
    w = np.ones(nb, dtype=np.int64)
    owner = np.empty(sys.n_dof, dtype=np.int64)
    owner[:nb] = np.arange(nb)
    nbrs = [set() for _ in range(nb)]
    for el, lm in zip(net.elements, sys.conn):
        if isinstance(el, BuckConverter):
            owner[lm[0]] = el.node; w[el.node] += conv_weight
        elif isinstance(el, Line):
            owner[lm[0]] = el.a; w[el.a] += line_weight
            if el.a != el.b:
                nbrs[el.a].add(el.b); nbrs[el.b].add(el.a)
    xadj = np.zeros(nb + 1, dtype=np.int64)
    adj = []
    for i in range(nb):
        s = sorted(nbrs[i]); adj.extend(s); xadj[i + 1] = xadj[i] + len(s)
    return xadj, np.array(adj, dtype=np.int64), w, owner


def partition_metis(sys, nparts, conv_weight=4, seed=0):
    """METIS k-way partition of the bus graph -> rank of every global DOF."""
    import pymetis
    xadj, adjncy, w, owner = bus_graph(sys, conv_weight)
    if nparts == 1:
        return np.zeros(sys.n_dof, dtype=np.int64)
    opts = pymetis.Options(seed=seed)
    adjacency = pymetis.CSRAdjacency(xadj, adjncy)
    _, part_bus = pymetis.part_graph(nparts, adjacency, vweights=w.tolist(), options=opts)
    return np.asarray(part_bus, dtype=np.int64)[owner]


def partition_block(sys, nparts, order=None):
    """Naive: chop the bus list (in `order`) into equal contiguous blocks."""
    _, _, _, owner = bus_graph(sys)
    nb = sys.n_nodes
    order = np.arange(nb) if order is None else np.asarray(order)
    part_bus = np.empty(nb, dtype=np.int64)
    part_bus[order] = (np.arange(nb) * nparts) // nb
    return part_bus[owner]


def partition_one_element_per_rank(sys):
    """Anti-pattern baseline: every element is its own rank."""
    part = -np.ones(sys.n_dof, dtype=np.int64)
    for r, (el, lm) in enumerate(zip(sys.network.elements, sys.conn)):
        part[lm[:el.n_internal]] = r
        for n in lm[el.n_internal:]:
            if part[n] < 0:
                part[n] = r
    return part


@dataclass
class RankPlan:
    rank: int
    owned: np.ndarray
    ghosts: np.ndarray
    ghost_owner: np.ndarray
    A_loc: sp.csr_matrix


def distributed_plan(sys, part):
    """Build what an MPI code would build: per-rank local CSR + halo lists."""
    A = sys.A.tocsr()
    plans = []
    for r in range(int(part.max()) + 1):
        owned = np.nonzero(part == r)[0]
        sub = A[owned]
        cols = np.unique(sub.indices)
        ghosts = np.setdiff1d(cols, owned, assume_unique=True)
        local_cols = np.concatenate([owned, ghosts])
        g2l = -np.ones(sys.n_dof, dtype=np.int64)
        g2l[local_cols] = np.arange(local_cols.size)
        A_loc = sp.csr_matrix((sub.data, g2l[sub.indices], sub.indptr),
                              shape=(owned.size, local_cols.size))
        plans.append(RankPlan(r, owned, ghosts, part[ghosts], A_loc))
    return plans


def emulate_distributed_spmv(plans, x, n_dof):
    """Distributed y = A x, emulated rank by rank."""
    y = np.zeros(n_dof)
    for p in plans:
        xl = np.concatenate([x[p.owned], x[p.ghosts]])
        y[p.owned] = p.A_loc @ xl
    return y


def partition_stats(sys, part, conv_weight=4):
    """Load balance and communication metrics of a DOF partition."""
    plans = distributed_plan(sys, part)
    work = np.zeros(len(plans))
    is_conv = np.zeros(sys.n_dof, bool); is_conv[sys.conv_state] = True
    for p in plans:
        work[p.rank] = p.owned.size + (conv_weight - 1) * is_conv[p.owned].sum() + p.A_loc.nnz
    halo = np.array([p.ghosts.size for p in plans])
    neigh = np.array([np.unique(p.ghost_owner).size for p in plans])
    return dict(
        nparts=len(plans),
        imbalance=float(work.max() / work.mean()),
        halo_total=int(halo.sum()),
        halo_max=int(halo.max()),
        neighbours_max=int(neigh.max()),
        comm_to_comp=float(halo.sum() / work.sum()),
    )
