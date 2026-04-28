from __future__ import annotations
from abc import ABC
from dataclasses import dataclass
from typing import Literal, TypeAlias
from field.fr import Fr, r

# type Field = Fr
# Field: TypeAlias = Fr
Field = Fr

class Evaluable(ABC):
    def evaluate(self):
        raise NotImplementedError
    
    def clear(self):
        raise NotImplementedError


@dataclass
class Wire:
    pair_from: WirePair | None = None
    pair_to  : WirePair | None = None

    value: Field | None = None

    def copy(self) -> Wire:
        w = Wire()
        if self.pair_to is not None:
            self.pair_to.attach_wire_to(w)
        return w
    

@dataclass
class WirePair:
    gate: Gate
    type: Literal["a", "b", "c"]

    wire_from: Wire | None = None
    wire_to  : Wire | None = None

    def synchronize(self) -> None:
        if self.wire_from is None and self.wire_to is None:
            raise ValueError("Both wires are None, cannot synchronize")
        if self.wire_from is not None and self.wire_to is not None:
            if self.wire_from.value is not None:
                if self.wire_to.value is not None:
                    assert self.wire_from.value == self.wire_to.value, "Constraint violation: expected {}, got {}".format(self.wire_from.value, self.wire_to.value)
                else:
                    self.wire_to.value = self.wire_from.value
            elif self.wire_to.value is not None:
                self.wire_from.value = self.wire_to.value

    def clear(self):
        if self.wire_from is not None:
            self.wire_from.value = None
        if self.wire_to is not None:
            self.wire_to.value = None
    

    def attach_wire_from(self, w: Wire):
        assert self.wire_from is None, "Pair slot already used"
        assert w.pair_to is None, "Wire already used"

        self.wire_from = w
        w.pair_to = self

    def attach_wire_to(self, w: Wire):
        assert self.wire_to is None, "Pair slot already used"
        assert w.pair_from is None, "Wire already used"

        self.wire_to = w
        w.pair_from = self

    def copy_wire(self) -> Wire:
        w = Wire()
        self.attach_wire_to(w)
        return w
    
    def __hash__(self):
        return id(self)
    
    def __repr__(self):
        return f"WirePair(gate_id={id(self.gate)}, type={self.type})"


@dataclass(init=False)
class Gate(Evaluable):
    """PLONK arithmetic gate: q_l·a + q_r·b + q_o·c + q_m·a·b + q_c = 0"""
    a: WirePair
    b: WirePair
    c: WirePair
    q_l: Field = 0
    q_r: Field = 0
    q_o: Field = 0
    q_m: Field = 0
    q_c: Field = 0

    out: Wire | dict[str, Wire] | None = None

    def __init__(self):
        self.a   = WirePair(gate=self, type="a")
        self.b   = WirePair(gate=self, type="b")
        self.c   = WirePair(gate=self, type="c")
        self.q_l = Field(0)
        self.q_r = Field(0)
        self.q_o = Field(0)
        self.q_m = Field(0)
        self.q_c = Field(0)

    def clear(self):
        self.a.clear()
        self.b.clear()
        self.c.clear()

class SumGate(Gate):
    """c = q_l·a + q_r·b"""

    def __init__(self, a: Wire, b: Wire, q_l: Field = Field(1), q_r: Field = Field(1)):
        super().__init__()
        self.q_l = q_l
        self.q_r = q_r
        self.q_o = Field(-1)
        self.a.attach_wire_from(a)
        self.b.attach_wire_from(b)
        self.out = Wire()
        self.c.attach_wire_to(self.out)

    def evaluate(self):
        self.a.synchronize()
        self.b.synchronize()

        if self.a.wire_from.value is None:
            raise ValueError("Input a is not set")
        if self.b.wire_from.value is None:
            raise ValueError("Input b is not set")
        self.c.wire_to.value = self.q_l * self.a.wire_from.value + self.q_r * self.b.wire_from.value

        self.c.synchronize()


class MulGate(Gate):
    """c = q_m·a·b"""

    def __init__(self, a: Wire, b: Wire, q_m: Field = Field(1)):
        super().__init__()
        self.q_m = q_m
        self.q_o = Field(-1)
        self.a.attach_wire_from(a)
        self.b.attach_wire_from(b)
        self.out = Wire()
        self.c.attach_wire_to(self.out)

    def evaluate(self):
        self.a.synchronize()
        self.b.synchronize()

        if self.a.wire_from.value is None:
            raise ValueError("Input a is not set")
        if self.b.wire_from.value is None:
            raise ValueError("Input b is not set")
        self.c.wire_to.value = self.q_m * self.a.wire_from.value * self.b.wire_from.value

        self.c.synchronize()


class ConstGate(Gate):
    """c = q_c  (constant output)"""

    def __init__(self, q_c: Field = Field(0)):
        super().__init__()
        self.q_c = q_c
        self.q_o = Field(-1)
        self.out = Wire()
        self.c.attach_wire_to(self.out)

    def evaluate(self):
        self.c.wire_to.value = self.q_c
        self.c.synchronize()


class SquareGate(Gate):
    """c = q_m·a²"""

    def __init__(self, a: Wire, q_m: Field = Field(1)):
        super().__init__()
        self.q_m = q_m
        self.q_o = Field(-1)
        self.a.attach_wire_from(a)
        self.b.attach_wire_from(self.a.copy_wire())
        self.out = Wire()
        self.c.attach_wire_to(self.out)
    
    def evaluate(self):
        self.a.synchronize()
        self.b.synchronize()

        if self.a.wire_from.value is None:
            raise ValueError("Input a is not set")
        a_value = self.a.wire_from.value
        self.c.wire_to.value = self.q_m * a_value * a_value

        self.c.synchronize()


class LinearConstraintGate(Gate):
    """q_l·a + q_r·b + q_o·c + q_c = 0"""

    def __init__(self, a: Wire, b: Wire, c: Wire, q_l: Field = Field(0), q_r: Field = Field(0), q_o: Field = Field(0), q_c: Field = Field(0)):
        super().__init__()
        self.q_l = q_l
        self.q_r = q_r
        self.q_o = q_o
        self.q_c = q_c
        self.a.attach_wire_from(a)
        self.b.attach_wire_from(b)
        self.c.attach_wire_from(c)
        out_a = self.a.copy_wire()
        out_b = self.b.copy_wire()
        out_c = self.c.copy_wire()
        self.out = {"a": out_a, "b": out_b, "c": out_c}

    def evaluate(self):
        self.a.synchronize()
        self.b.synchronize()
        self.c.synchronize()

        if self.a.wire_from.value is None:
            raise ValueError("Input a is not set")
        if self.b.wire_from.value is None:
            raise ValueError("Input b is not set")
        if self.c.wire_from.value is None:
            raise ValueError("Input c is not set")
        total = self.q_l * self.a.wire_from.value + self.q_r * self.b.wire_from.value + self.q_o * self.c.wire_from.value + self.q_c
        if total != Field(0):
            raise ValueError(f"Constraint violation: expected 0, got {total}")


class BooleanConstraintGate(Gate):
    """a·(a − 1) = 0"""

    def __init__(self, a: Wire):
        super().__init__()
        self.q_m = Field(1)
        self.q_l = Field(-1)
        self.a.attach_wire_from(a)
        self.b.attach_wire_from(self.a.copy_wire())
        self.out = self.b.copy_wire()

    def evaluate(self):
        self.a.synchronize()
        self.b.synchronize()

        if self.a.wire_from.value is None:
            raise ValueError("Input a is not set")
        a_value = self.a.wire_from.value
        total = a_value * (a_value - Field(1))
        if total != Field(0):
            raise ValueError(f"Constraint violation: expected 0, got {total}")


class AndGate(Gate):
    """c = a·b"""

    def __init__(self, a: Wire, b: Wire):
        super().__init__()
        self.q_m = Field(1)
        self.q_o = Field(-1)
        self.a.attach_wire_from(a)
        self.b.attach_wire_from(b)
        self.out = Wire()
        self.c.attach_wire_to(self.out)

    def evaluate(self):
        self.a.synchronize()
        self.b.synchronize()

        if self.a.wire_from.value is None:
            raise ValueError("Input a is not set")
        if self.b.wire_from.value is None:
            raise ValueError("Input b is not set")
        self.c.wire_to.value = self.a.wire_from.value * self.b.wire_from.value

        self.c.synchronize()


class XorGate(Gate):
    """c = a + b − 2·a·b"""

    def __init__(self, a: Wire, b: Wire):
        super().__init__()
        self.q_l = Field(1)
        self.q_r = Field(1)
        self.q_m = Field(-2)
        self.q_o = Field(-1)
        self.a.attach_wire_from(a)
        self.b.attach_wire_from(b)
        self.out = Wire()
        self.c.attach_wire_to(self.out)

    def evaluate(self):
        self.a.synchronize()
        self.b.synchronize()

        if self.a.wire_from.value is None:
            raise ValueError("Input a is not set")
        if self.b.wire_from.value is None:
            raise ValueError("Input b is not set")
        self.c.wire_to.value = self.a.wire_from.value + self.b.wire_from.value - Field(2) * self.a.wire_from.value * self.b.wire_from.value

        self.c.synchronize()


class OrGate(Gate):
    """c = a + b − a·b"""

    def __init__(self, a: Wire, b: Wire):
        super().__init__()
        self.q_l = Field(1)
        self.q_r = Field(1)
        self.q_m = Field(-1)
        self.q_o = Field(-1)
        self.a.attach_wire_from(a)
        self.b.attach_wire_from(b)
        self.out = Wire()
        self.c.attach_wire_to(self.out)

    def evaluate(self):
        self.a.synchronize()
        self.b.synchronize()

        if self.a.wire_from.value is None:
            raise ValueError("Input a is not set")
        if self.b.wire_from.value is None:
            raise ValueError("Input b is not set")
        self.c.wire_to.value = self.a.wire_from.value + self.b.wire_from.value - Field(1) * self.a.wire_from.value * self.b.wire_from.value

        self.c.synchronize()


@dataclass(init=False)
class Circuit(Evaluable):

    inputs: dict[str, Wire]
    outputs: dict[str, Wire]
    components: list[Gate | Circuit]

    def __init__(self, inputs: dict[str, Wire]):
        self.inputs = inputs
        self.outputs = {}
        self.components = []
        self.is_evaluated = False

    def set_inputs(self, **kwargs: int):
        for name, value in kwargs.items():
            if name not in self.inputs:
                raise ValueError(f"Input {name} not defined")
            self.inputs[name].value = value

    def evaluate(self):
        for component in self.components:
            component.evaluate()
        self.is_evaluated = True

    def add_gate(self, gate: Gate):
        self.components.append(gate)
        if gate.out is None:
            raise ValueError("Gate does not have an output")
        return gate.out
    
    def clear(self):
        for component in self.components:
            component.clear()
        for wire in self.inputs.values():
            wire.value = None
        for wire in self.outputs.values():
            wire.value = None
        self.is_evaluated = False

    def flatten(self) -> list[Gate]:
        flatten_gates = []
        for component in self.components:
            if isinstance(component, Gate):
                flatten_gates.append(component)
            elif isinstance(component, Circuit):
                flatten_gates += component.flatten()
        return flatten_gates
    
    def get_public_inputs(self) -> dict[str, Field]:
        if not self.is_evaluated:
            raise ValueError("Circuit must be evaluated to get public inputs")
        public_inputs = {}
        for name, wire in self.inputs.items():
            if wire.value is None:
                raise ValueError(f"Input {name} is not set")
            public_inputs[name] = wire.value
        for name, wire in self.outputs.items():
            if wire.value is None:
                raise ValueError(f"Output {name} is not set")
            public_inputs[name] = wire.value
        return public_inputs


class PowCircuit(Circuit):
    """Circuit for computing base^exponent"""

    def __init__(self, exponent: int, base: Wire | None = None):
        if base is None:
            base = Wire()
        super().__init__(inputs={"base": base})
        output = self.add_gate(ConstGate(Field(1)))
        for bit in bin(exponent)[3:][::-1]:
            base = self.add_gate(sq := SquareGate(base))
            if bit == "1":
                output = self.add_gate(MulGate(output, sq.b.copy_wire()))
        self.outputs["result"] = self.add_gate(MulGate(output, base))
        
        self.exponent = exponent

    def evaluate(self, fast: bool = True):
        if fast:
            base_value = self.inputs["base"].value
            if base_value is None:
                raise ValueError("Input base is not set")
            result = pow(base_value, self.exponent)
            self.outputs["result"].value = result
            self.is_evaluated = True
        else:
            super().evaluate()


def test_sum_gate():
    gate = SumGate(a:= Wire(), b:= Wire())
    a.value = Field(3)
    b.value = Field(4)
    gate.evaluate()
    assert gate.c.wire_to.value == Field(7), f"Expected 7, got {gate.c.wire_to.value}"

def test_mul_gate():
    gate = MulGate(a:= Wire(), b:= Wire())
    a.value = Field(3)
    b.value = Field(4)
    gate.evaluate()
    assert gate.c.wire_to.value == Field(12), f"Expected 12, got {gate.c.wire_to.value}"

def test_const_gate():
    gate = ConstGate(q_c=Field(42))
    gate.evaluate()
    assert gate.c.wire_to.value == Field(42), f"Expected 42, got {gate.c.wire_to.value}"

def test_square_gate():
    gate = SquareGate(a:= Wire())
    a.value = Field(5)
    gate.evaluate()
    assert gate.c.wire_to.value == Field(25), f"Expected 25, got {gate.c.wire_to.value}"

def test_linear_constraint_gate():
    gate = LinearConstraintGate(a:= Wire(), b:= Wire(), c:= Wire(), q_l=Field(1), q_r=Field(2), q_o=Field(-1), q_c=Field(-6))
    a.value = Field(3)
    b.value = Field(4)
    c.value = Field(5)
    gate.evaluate()

def test_boolean_constraint_gate():
    gate = BooleanConstraintGate(a:= Wire())
    a.value = Field(1)
    gate.evaluate()
    gate.clear()
    a.value = Field(0)
    gate.evaluate()

def test_performance():
    print("Testing performance of PowCircuit with exponent 1337**13")
    import time
    large_circuit = PowCircuit(1337**137, base=Wire())
    start_time = time.time()
    large_circuit.set_inputs(base=Field(5))
    large_circuit.evaluate(False)
    end_time = time.time()
    print(f"Evaluation time: {end_time - start_time} seconds")
    print(f"Result: {large_circuit.outputs['result'].value}")

    start_time = time.time()
    naive_result = pow(5, 1337**137, r)
    end_time = time.time()
    print(f"Naive evaluation time: {end_time - start_time} seconds")
    print(f"Naive result: {naive_result}")

    assert large_circuit.outputs["result"].value == Field(naive_result), "Circuit result does not match naive result"    

if __name__ == "__main__":
    test_sum_gate()
    test_mul_gate()
    test_const_gate()
    test_square_gate()
    test_linear_constraint_gate()
    test_boolean_constraint_gate()
    test_performance()
    print("All tests passed!")
