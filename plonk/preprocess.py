from __future__ import annotations

from circuit.circuit import Circuit, Gate
from curve.g1 import G1
from pcs.kzg import PlonkKZG, SRS
from plonk.domain import Domain
from field.fr import Fr
from pcs.poly import Poly
from dataclasses import dataclass


def preprocess(circuit: Circuit, srs: SRS, *, debug=False) -> tuple[ProverParams, VerifierParams]:
    
    if debug:
        print("[DEBUG] Flattening circuit and preparing for preprocessing...")

    flatten_gates = circuit.flatten()
    n_gates = len(flatten_gates)
    l =  len(circuit.inputs) + len(circuit.outputs)
    e = 0
    while (1 << e) < n_gates + l:
        e += 1
    n = 1 << e
    if n > srs.number_of_constraints:
        raise ValueError("SRS does not support the number of constraints in the circuit.")
    
    if debug:
        print(f"[DEBUG] Number of gates: {n_gates}")
        print(f"[DEBUG] Number of inputs: {l}")

    domain = Domain(1 << e)
    kzg = PlonkKZG(srs)

    if debug:
        print(f"[DEBUG] Starting to construct permutation and selector polynomials...")

    wire_map = {}
    sig = [None] * 3*n
    ql  = [Fr(0) for _ in range(n)]
    qr  = [Fr(0) for _ in range(n)]
    qm  = [Fr(0) for _ in range(n)]
    qo  = [Fr(0) for _ in range(n)]
    qc  = [Fr(0) for _ in range(n)]

    for i, gate in enumerate(flatten_gates):
        ql[l + i] = gate.q_l
        qr[l + i] = gate.q_r
        qm[l + i] = gate.q_m
        qo[l + i] = gate.q_o
        qc[l + i] = gate.q_c

        wire_map[gate.a] = l + i
        wire_map[gate.b] = l + i + n
        wire_map[gate.c] = l + i + 2*n

        if gate.a.wire_to is not None and gate.a.wire_to.pair_to is not None:
            sig[l + i] = gate.a.wire_to.pair_to
        if gate.b.wire_to is not None and gate.b.wire_to.pair_to is not None:
            sig[l + i + n] = gate.b.wire_to.pair_to
        if gate.c.wire_to is not None and gate.c.wire_to.pair_to is not None:
            sig[l + i + 2*n] = gate.c.wire_to.pair_to

    for i in range(l):
        ql[i] = Fr(-1)

    for i in range(3 * n):
        if sig[i] is not None:
            sig[i] = wire_map[sig[i]]

    for i, w in enumerate(circuit.inputs.values()):
        if w.pair_to is not None:
            sig[i] = wire_map[w.pair_to]

    num_inputs = len(circuit.inputs)
    for i, w in enumerate(circuit.outputs.values()):
        if w.pair_to is not None:
            sig[wire_map[w.pair_from]] = num_inputs + i

    if debug:
        print(f"[DEBUG] Starting filling all entries in the permutation array...")

    rev_sig = [None] * 3*n
    for i in range(3*n):
        if sig[i] is not None:
            rev_sig[sig[i]] = i

    for i in range(3*n):
        if rev_sig[i] is None:
            start = current = i
            while sig[current] is not None:
                current = sig[current]
            sig[current] = start

    if debug:
        print(f"[DEBUG] Starting to compute polynomial commitments...")

    sig_1_eval = [Fr(0)] * n
    for i in range(n):
        j = sig[i] // n
        sig_1_eval[i] = domain[sig[i]] * domain.cosets[j]
    
    sig_2_eval = [Fr(0)] * n
    for i in range(n):
        j = sig[i + n] // n
        sig_2_eval[i] = domain[sig[i + n]] * domain.cosets[j]
    
    sig_3_eval = [Fr(0)] * n
    for i in range(n):
        j = sig[i + 2*n] // n
        sig_3_eval[i] = domain[sig[i + 2*n]] * domain.cosets[j]

    sig_1_poly = domain.intt(sig_1_eval)
    sig_2_poly = domain.intt(sig_2_eval)
    sig_3_poly = domain.intt(sig_3_eval)
    ql_poly    = domain.intt(ql)
    qr_poly    = domain.intt(qr)
    qm_poly    = domain.intt(qm)
    qo_poly    = domain.intt(qo)
    qc_poly    = domain.intt(qc)

    sig_1_commit = kzg.commit(Poly(sig_1_poly))
    sig_2_commit = kzg.commit(Poly(sig_2_poly))
    sig_3_commit = kzg.commit(Poly(sig_3_poly))
    ql_commit    = kzg.commit(Poly(ql_poly))
    qr_commit    = kzg.commit(Poly(qr_poly))
    qm_commit    = kzg.commit(Poly(qm_poly))
    qo_commit    = kzg.commit(Poly(qo_poly))
    qc_commit    = kzg.commit(Poly(qc_poly))

    prover_params = ProverParams(
        sig_1_poly=sig_1_poly,
        sig_2_poly=sig_2_poly,
        sig_3_poly=sig_3_poly,
        ql_poly=ql_poly,
        qr_poly=qr_poly,
        qm_poly=qm_poly,
        qo_poly=qo_poly,
        qc_poly=qc_poly,
        n=n,
        domain=domain
    )

    verifier_params = VerifierParams(
        sig_1_commit=sig_1_commit,
        sig_2_commit=sig_2_commit,
        sig_3_commit=sig_3_commit,
        ql_commit=ql_commit,
        qr_commit=qr_commit,
        qm_commit=qm_commit,
        qo_commit=qo_commit,
        qc_commit=qc_commit,
        n=n,
        domain=domain,
        g1=srs.srs_g1[0]
    )

    if debug:
        print(f"[DEBUG] Preprocessing completed successfully.")
        print(f"[DEBUG] Prover params: {prover_params}")
        print(f"[DEBUG] Verifier params: {verifier_params}")

    return prover_params, verifier_params


@dataclass
class ProverParams:
    sig_1_poly: list[Fr]
    sig_2_poly: list[Fr]
    sig_3_poly: list[Fr]
    ql_poly: list[Fr]
    qr_poly: list[Fr]
    qm_poly: list[Fr]
    qo_poly: list[Fr]
    qc_poly: list[Fr]
    n: int
    domain: Domain


@dataclass
class VerifierParams:
    sig_1_commit: G1
    sig_2_commit: G1
    sig_3_commit: G1
    ql_commit: G1
    qr_commit: G1
    qm_commit: G1
    qo_commit: G1
    qc_commit: G1
    n: int
    domain: Domain
    g1: G1