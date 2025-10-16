"""
This module contains all the code needed to generate the circuits needed
to prepare and measure the stabilizers of the Bacon-Shor code
"""

from enum import auto, Enum
from typing import Dict
import stim


class BaconShorCode:

    def __init__(self, distance: int, rounds: int, noise: float = 0.0):
        self.distance = distance
        self.rounds = rounds
        self.z_gaugeops, self.x_gaugeops = self.get_gaugeops()
        self.logical = self.get_logical()
        self.z_stabs, self.x_stabs = self.get_stabs()
        self.noise = noise

    def get_gaugeops(self) -> tuple[list, list]:
        z_gaugeops = []
        for j in range(self.distance - 1):
            for i in range(self.distance):
                z_gaugeops.append([i * self.distance + j, i * self.distance + j + 1])

        x_gaugeops = []
        for i in range(self.distance - 1):
            for j in range(self.distance):
                x_gaugeops.append([i * self.distance + j, (i + 1) * self.distance + j])

        return z_gaugeops, x_gaugeops

    def get_logical(self) -> list:
        # Z Memory
        logical = []
        for i in range(self.distance):
            logical.append(i * self.distance)
        return logical

    def get_stabs(self) -> tuple[list, list]:
        z_stabs = [
            [*range(self.distance * i, self.distance * i + self.distance)]
            for i in range(self.distance - 1)
        ]
        x_stabs = [
            [
                *range(
                    self.distance * i,
                    self.distance * i + self.distance,
                )
            ]
            for i in range(self.distance - 1)
        ]
        return z_stabs, x_stabs

    def coordinate(self, q: int) -> tuple[int, int]:
        """Returns the coordinates of a qubit in a 2D grid"""
        return (q // self.distance, q % self.distance)

    def measure_stabs_full(self) -> stim.Circuit:
        """Generates a circuit to measure all the Bacon-Shor code stabilizers

        Returns:
            stim.Circuit: desired stim circuit
        """
        circuit = stim.Circuit()

        circuit += self.measure_stabs(Basis.X)
        circuit += self.measure_stabs(Basis.Z)

        return circuit

    def measure_gaugeops_cnots(self, circuit, meas) -> None:
        circuit.append("H", meas[: len(meas) // 2])
        circuit.append("TICK")

        m = meas[0]
        for stab in self.x_stabs:
            for g in stab:
                q1, q2 = self.x_gaugeops[g]
                circuit.append("CNOT", [m, q1])
                circuit.append("TICK")
                circuit.append("CNOT", [m, q2])
                circuit.append("TICK")
                m += 1

        for stab in self.z_stabs:
            for g in stab:
                q1, q2 = self.z_gaugeops[g]
                circuit.append("CNOT", [q1, m])
                circuit.append("TICK")
                circuit.append("CNOT", [q2, m])
                circuit.append("TICK")
                m += 1

        circuit.append("H", meas[: len(meas) // 2])
        circuit.append("TICK")
        circuit.append("MR", meas)

    def measure_gaugeops(self, circuit) -> None:
        for stab in self.x_stabs:
            for g in stab:
                q1, q2 = self.x_gaugeops[g]
                circuit.append(
                    "MPP",
                    stim.target_combined_paulis([stim.target_x(q1), stim.target_x(q2)]),
                )
            circuit.append("TICK")

        for stab in self.z_stabs:
            for g in stab:
                q1, q2 = self.z_gaugeops[g]
                circuit.append(
                    "MPP",
                    stim.target_combined_paulis([stim.target_z(q1), stim.target_z(q2)]),
                )
            circuit.append("TICK")

    def generate_circuit(self) -> stim.Circuit:
        """Generates a circuit to prepare and measure the Bacon-Shor code stabilizers

        Args:
            distance (int): code distance
            rounds (int): number of stabilizer measurement rounds

        Returns:
            stim.Circuit: desired stim circuit
        """

        circuit = stim.Circuit()
        qubits = range(self.distance * self.distance)
        """ meas = range(
            len(qubits),
            len(qubits) + len(self.z_gaugeops) + len(self.x_gaugeops),
        )
        """
        # Add qubit coordinates
        for q in qubits:
            i, j = self.coordinate(q)
            # Append the qubit coordinates to the circuit
            circuit.append_operation("QUBIT_COORDS", [q], [i, j])
        circuit.append("TICK")

        circuit.append_operation("R", qubits)
        # circuit.append_operation("R", meas)
        circuit.append("TICK")

        # Add data qubit noise
        if self.noise > 0:
            circuit.append("DEPOLARIZE1", qubits, self.noise)
            circuit.append("TICK")

        # Measure gauge operators
        self.measure_gaugeops(circuit)

        # Add Z logical detectors
        n_meas_z = len(self.z_gaugeops)
        n_meas = len(self.z_gaugeops) + len(self.x_gaugeops)
        for stab in self.z_stabs:
            circuit.append("DETECTOR", [stim.target_rec(m - n_meas_z) for m in stab])

        round = stim.Circuit()
        # Add data qubit noise
        if self.noise > 0:
            round.append("DEPOLARIZE1", qubits, self.noise)
            round.append("TICK")

        self.measure_gaugeops(round)

        # Add detectors
        for stab in self.z_stabs:
            round.append(
                "DETECTOR",
                [
                    *[stim.target_rec(m - n_meas_z) for m in stab],
                    *[stim.target_rec(m - n_meas_z - n_meas) for m in stab],
                ],
            )

        for stab in self.x_stabs:
            round.append(
                "DETECTOR",
                [
                    *[stim.target_rec(m - n_meas) for m in stab],
                    *[stim.target_rec(m - 2 * n_meas) for m in stab],
                ],
            )

        circuit += round * self.rounds

        # Final round of measurements
        final = stim.Circuit()

        # Add data qubit noise
        if self.noise > 0:
            final.append("DEPOLARIZE1", qubits, self.noise)
            final.append("TICK")

        self.measure_gaugeops(final)

        for q in qubits:
            final.append("M", q)

        final.append("TICK")
        # Add detectors
        n_qubits = len(qubits)
        for stab in self.z_stabs:
            for g in stab:
                q1, q2 = self.z_gaugeops[g]
                final.append(
                    "DETECTOR",
                    [
                        stim.target_rec(g - n_qubits - n_meas_z),
                        stim.target_rec(q1 - n_qubits),
                        stim.target_rec(q2 - n_qubits),
                    ],
                )

        for stab in self.z_stabs:
            final.append(
                "DETECTOR",
                [
                    *[stim.target_rec(m - n_meas_z - n_qubits) for m in stab],
                    *[stim.target_rec(m - n_meas_z - n_meas - n_qubits) for m in stab],
                ],
            )

        for stab in self.x_stabs:
            final.append(
                "DETECTOR",
                [
                    *[stim.target_rec(m - n_meas - n_qubits) for m in stab],
                    *[stim.target_rec(m - 2 * n_meas - n_qubits) for m in stab],
                ],
            )

        final.append(
            "OBSERVABLE_INCLUDE",
            [stim.target_rec(q - n_qubits) for q in self.logical],
            0,
        )

        circuit += final

        return circuit


if __name__ == "__main__":
    pass
