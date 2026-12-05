from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np

from .partition import PartitionedSystem, parallel_buck_state_map


@dataclass(frozen=True)
class EquivalentGroup:
    """Exact three-state equivalent of identical converter branches.

    The aggregate state is the sum ``[I, V, J]`` of member states. Individual
    switch inputs remain available to the RHS and are summed for the aggregate
    buck input. Individual controller guards cannot be reconstructed from these
    sums; controllers that need member states must retain them separately.
    """

    converter_ids: np.ndarray
    converter_current_dof: np.ndarray
    converter_voltage_dof: np.ndarray
    line_current_dof: np.ndarray
    line_current_sign: np.ndarray
    bus_voltage_dof: int
    n_dof: int
    E: float
    L: float
    rL: float
    C: float
    R_line: float
    L_line: float
    source_system: object = field(repr=False, compare=False)

    @classmethod
    def from_system(cls, sys, converter_ids):
        ids = np.asarray(converter_ids)
        if ids.ndim != 1 or ids.size == 0 or not np.issubdtype(
            ids.dtype, np.integer
        ):
            raise ValueError("converter_ids must be a non-empty integer array")
        ids = ids.astype(np.int64, copy=True)
        if np.unique(ids).size != ids.size:
            raise ValueError("converter_ids must be unique")
        if np.any(ids < 0) or np.any(ids >= sys.n_conv):
            raise ValueError("converter_ids contains an invalid converter index")

        mapping = parallel_buck_state_map(sys)
        elements = sys.network.elements
        converter_elements = mapping.converter_element[ids]
        line_elements = mapping.line_element[ids]
        converters = [elements[index] for index in converter_elements]
        lines = [elements[index] for index in line_elements]
        parameters = {
            "E": np.asarray([element.E for element in converters], dtype=float),
            "L": np.asarray([element.L for element in converters], dtype=float),
            "rL": np.asarray([element.rL for element in converters], dtype=float),
            "C": sys.m[mapping.converter_voltage_dof[ids]],
            "R_line": np.asarray([element.R for element in lines], dtype=float),
            "L_line": np.asarray([element.L for element in lines], dtype=float),
        }
        for name, values in parameters.items():
            if not np.isfinite(values).all():
                raise ValueError(f"equivalent group has non-finite {name}")
            if not np.all(values == values[0]):
                raise ValueError(
                    f"exact equivalent group requires identical {name} values"
                )
        if parameters["L"][0] <= 0 or parameters["C"][0] <= 0:
            raise ValueError("buck inductance and converter capacitance must be positive")
        if parameters["rL"][0] < 0:
            raise ValueError("buck resistance must be non-negative")
        if parameters["R_line"][0] <= 0 or parameters["L_line"][0] <= 0:
            raise ValueError("line resistance and inductance must be positive")

        converter_current_dof = mapping.converter_current_dof[ids].copy()
        converter_voltage_dof = mapping.converter_voltage_dof[ids].copy()
        line_current_dof = mapping.line_current_dof[ids].copy()
        line_current_sign = mapping.line_current_sign[ids].copy()
        for array in (
            ids,
            converter_current_dof,
            converter_voltage_dof,
            line_current_dof,
            line_current_sign,
        ):
            array.setflags(write=False)

        return cls(
            converter_ids=ids,
            converter_current_dof=converter_current_dof,
            converter_voltage_dof=converter_voltage_dof,
            line_current_dof=line_current_dof,
            line_current_sign=line_current_sign,
            bus_voltage_dof=mapping.bus_voltage_dof,
            n_dof=sys.n_dof,
            E=float(parameters["E"][0]),
            L=float(parameters["L"][0]),
            rL=float(parameters["rL"][0]),
            C=float(parameters["C"][0]),
            R_line=float(parameters["R_line"][0]),
            L_line=float(parameters["L_line"][0]),
            source_system=sys,
        )

    @property
    def size(self):
        return self.converter_ids.size

    def aggregate_state(self, local_state):
        """Sum member rows ``[i_k, v_k, j_k]`` into ``[I, V, J]``."""
        state = np.asarray(local_state, dtype=float)
        expected = (self.size, 3)
        if state.shape != expected:
            raise ValueError(f"local_state must have shape {expected}")
        return state.sum(axis=0)

    def aggregate_from_global(self, x):
        """Map a global state vector to this group's summed state."""
        x = np.asarray(x, dtype=float)
        if x.shape != (self.n_dof,):
            raise ValueError(f"x must have shape ({self.n_dof},)")
        local_state = np.column_stack((
            x[self.converter_current_dof],
            x[self.converter_voltage_dof],
            self.line_current_sign * x[self.line_current_dof],
        ))
        return self.aggregate_state(local_state)

    def rhs(self, aggregate_state, switch_inputs, v_bus):
        """Evaluate the exact aggregate derivative for member switch inputs."""
        state = np.asarray(aggregate_state, dtype=float)
        if state.shape != (3,):
            raise ValueError("aggregate_state must have shape (3,)")
        switches = np.asarray(switch_inputs, dtype=float)
        if switches.shape != (self.size,):
            raise ValueError(f"switch_inputs must have shape ({self.size},)")
        bus_voltage = np.asarray(v_bus, dtype=float)
        if bus_voltage.ndim != 0:
            raise ValueError("v_bus must be a scalar")
        total_current, total_voltage, total_line_current = state
        return np.asarray((
            (self.E * switches.sum() - self.rL * total_current - total_voltage)
            / self.L,
            (total_current - total_line_current) / self.C,
            (
                total_voltage
                - self.size * float(bus_voltage)
                - self.R_line * total_line_current
            )
            / self.L_line,
        ))


class EquivalentCircuitSystem:
    """Aggregate parallel-buck branches into exact homogeneous groups."""

    def __init__(self, sys, groups, local_group_ids=None, comm=None):
        self.sys = sys
        self.groups = tuple(
            group if isinstance(group, EquivalentGroup)
            else EquivalentGroup.from_system(sys, group)
            for group in groups
        )
        if not self.groups:
            raise ValueError("at least one equivalent group is required")
        owned = np.concatenate([group.converter_ids for group in self.groups])
        if sorted(owned.tolist()) != list(range(sys.n_conv)):
            raise ValueError(
                "equivalent groups must partition every converter exactly once"
            )
        if any(group.source_system is not sys for group in self.groups):
            raise ValueError("equivalent groups must belong to this assembled system")
        bus_nodes = {group.bus_voltage_dof for group in self.groups}
        if len(bus_nodes) != 1:
            raise ValueError("equivalent groups must share one common bus")

        group_ids = np.arange(len(self.groups)) if local_group_ids is None else np.asarray(
            local_group_ids
        )
        if group_ids.ndim != 1 or (
            group_ids.size and not np.issubdtype(group_ids.dtype, np.integer)
        ):
            raise ValueError("local_group_ids must be a one-dimensional integer array")
        self.local_group_ids = group_ids.astype(np.int64, copy=True)
        if np.unique(self.local_group_ids).size != self.local_group_ids.size:
            raise ValueError("local_group_ids must be unique")
        if np.any(self.local_group_ids < 0) or np.any(
            self.local_group_ids >= len(self.groups)
        ):
            raise ValueError("local_group_ids contains an invalid group index")
        if comm is not None and (
            not callable(getattr(comm, "allreduce", None))
            or not callable(getattr(comm, "allgather", None))
        ):
            raise ValueError("comm must provide callable allreduce and allgather methods")
        if comm is None:
            if self.local_group_ids.size != len(self.groups):
                raise ValueError(
                    "partial equivalent-group ownership requires a communicator"
                )
        else:
            ownership = comm.allgather(
                tuple(int(value) for value in self.local_group_ids)
            )
            assigned = [group_id for rank_ids in ownership for group_id in rank_ids]
            if sorted(assigned) != list(range(len(self.groups))):
                raise ValueError(
                    "equivalent-group ownership must be a complete, "
                    "non-overlapping partition"
                )
        self.local_groups = tuple(
            self.groups[group_id] for group_id in self.local_group_ids
        )
        self.comm = comm
        self.bus_voltage_dof = bus_nodes.pop()
        self._bus_model = PartitionedSystem(sys, np.arange(sys.n_conv))
        self.n_continuous_states = 3 * len(self.groups) + 1
        self.n_local_continuous_states = 3 * len(self.local_groups) + 1

    def aggregate_from_global(self, x):
        if not self.local_groups:
            return np.zeros((0, 3))
        return np.stack([
            group.aggregate_from_global(x) for group in self.local_groups
        ])

    def rhs(self, aggregate_state, switch_inputs, v_bus):
        """Return aggregate branch derivatives and the replicated bus derivative."""
        state = np.asarray(aggregate_state, dtype=float)
        expected = (len(self.local_groups), 3)
        if state.shape != expected:
            raise ValueError(f"aggregate_state must have shape {expected}")
        switches = np.asarray(switch_inputs, dtype=float)
        if switches.shape != (self.sys.n_conv,):
            raise ValueError(f"switch_inputs must have shape ({self.sys.n_conv},)")
        if self.local_groups:
            branch_derivatives = np.stack([
                group.rhs(
                    state[group_index],
                    switches[group.converter_ids],
                    v_bus,
                )
                for group_index, group in enumerate(self.local_groups)
            ])
        else:
            branch_derivatives = np.zeros((0, 3))
        local_line_current = float(state[:, 2].sum())
        if self.comm is not None:
            total_line_current = self.comm.allreduce(local_line_current)
        else:
            total_line_current = local_line_current
        bus_derivative = self._bus_model.global_bus_derivative(
            np.zeros((self.sys.n_conv, 3)),
            v_bus,
            total_line_current=total_line_current,
        )
        return branch_derivatives, bus_derivative


def equivalent_rk4_step(system, aggregate_state, switch_inputs, v_bus, h):
    """Advance the equivalent-group model one synchronized RK4 step."""
    if not np.isfinite(h) or h < 0:
        raise ValueError("h must be finite and non-negative")
    state = np.asarray(aggregate_state, dtype=float).copy()
    expected = (len(system.local_groups), 3)
    if state.shape != expected:
        raise ValueError(f"aggregate_state must have shape {expected}")
    switches = np.asarray(switch_inputs, dtype=float)
    if switches.shape != (system.sys.n_conv,):
        raise ValueError(f"switch_inputs must have shape ({system.sys.n_conv},)")
    bus_voltage = float(v_bus)

    k1, b1 = system.rhs(state, switches, bus_voltage)
    k2, b2 = system.rhs(
        state + 0.5 * h * k1, switches, bus_voltage + 0.5 * h * b1
    )
    k3, b3 = system.rhs(
        state + 0.5 * h * k2, switches, bus_voltage + 0.5 * h * b2
    )
    k4, b4 = system.rhs(
        state + h * k3, switches, bus_voltage + h * b3
    )
    next_state = state + (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
    next_bus = bus_voltage + (h / 6.0) * (b1 + 2 * b2 + 2 * b3 + b4)
    return next_state, next_bus
