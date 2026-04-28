from plonk.preprocess import preprocess
from plonk.prover import Prover
from plonk.verifier import Verifier
from circuit.circuit import Circuit, PowCircuit
from pcs.kzg import SRS
from field.fr import Fr

print("Generating SRS...")
srs = SRS()
srs.generate_srs(1 << 5)
print("SRS generated with 256 constraints.")

circuit = PowCircuit(13)
print("Circuit created for computing base^13.")
print("Evaluating circuit...")
circuit.set_inputs(base=Fr(2))
circuit.evaluate()
print("Circuit evaluated. Output:", circuit.outputs["result"].value)
circuit.clear()

flatten_gates = circuit.flatten()
print(f"Circuit has {len(flatten_gates)} gates after flattening.")

print("Preprocessing circuit...")
prover_params, verifier_params = preprocess(circuit, srs)
print("Preprocessing completed.")

circuit.set_inputs(base=Fr(3))
print("Evaluating circuit with new input...")
circuit.evaluate(fast=False)
public_inputs = circuit.get_public_inputs()
print("Public inputs:", public_inputs)

print("Generating proof...")
prover = Prover(circuit, prover_params, srs)
proof = prover.prove()
print("Proof generated.")
print("Proof W:", proof.proof_w)
print("Proof Wz:", proof.proof_wz)

print("Verifying proof...")
verifier = Verifier(public_inputs, verifier_params, srs)
is_valid = verifier.verify(proof)
print("Proof valid:", is_valid)
