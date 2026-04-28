from dataclasses import dataclass

from networkx import omega

from curve.g1 import G1
from field.fr import Fr
from pcs.kzg import SRS, PlonkKZG
from pcs.poly import Poly
from plonk.preprocess import ProverParams
from plonk.transcript import Transcript
from circuit.circuit import Circuit, Gate, WirePair

class Prover:
    def __init__(self, Circuit: Circuit, params: ProverParams, srs: SRS):
        self.params = params
        self.transcript = Transcript()
        self.circuit = Circuit
        self.kzg = PlonkKZG(srs)

    def prove(self):
        assert self.circuit.is_evaluated, "Circuit must be evaluated before proving."

        def flatten(circuit: Circuit | Gate):
            if isinstance(circuit, Gate):
                return [circuit]
            flatten_gate = []
            for subcircuit in circuit.components:
                flatten_gate += flatten(subcircuit)
            return flatten_gate
        flatten_gates = flatten(self.circuit)

        public_inputs = self.circuit.get_public_inputs()
        l = len(public_inputs)
        zh = Poly([Fr(-1)] + [Fr(0)] * (self.params.n - 1) + [Fr(1)])  # Z_H(X) = X^n - 1

        ###################################################
        ###                                             ###
        ###   ROUND 1: COMMITMENT TO WIRE POLYNOMIALS   ###
        ###                                             ###
        ###################################################

        a_eval = [Fr(0)] * self.params.n
        b_eval = [Fr(0)] * self.params.n
        c_eval = [Fr(0)] * self.params.n

        for i, input_value in enumerate(public_inputs.values()):
            a_eval[i] = input_value

        def get_value(wire_pair: WirePair | None) -> Fr:
            if wire_pair is None:
                return Fr(0)
            if wire_pair.wire_to is not None and wire_pair.wire_to.value is not None:
                return wire_pair.wire_to.value
            if wire_pair.wire_from is not None and wire_pair.wire_from.value is not None:
                return wire_pair.wire_from.value
            return Fr(0)
        
        for i, gate in enumerate(flatten_gates):
            a_eval[l + i] = get_value(gate.a)
            b_eval[l + i] = get_value(gate.b)
            c_eval[l + i] = get_value(gate.c)

        a_poly = Poly(self.params.domain.intt(a_eval))
        b_poly = Poly(self.params.domain.intt(b_eval))
        c_poly = Poly(self.params.domain.intt(c_eval))

        a_poly = a_poly + zh*Poly([Fr.sample(), Fr.sample()])
        b_poly = b_poly + zh*Poly([Fr.sample(), Fr.sample()])
        c_poly = c_poly + zh*Poly([Fr.sample(), Fr.sample()])

        ca = self.kzg.commit(a_poly)
        cb = self.kzg.commit(b_poly)
        cc = self.kzg.commit(c_poly)

        self.transcript.append("commit_a", ca)
        self.transcript.append("commit_b", cb)
        self.transcript.append("commit_c", cc)

        #####################################################
        ###                                               ###
        ###   ROUND 2: CHALLENGE FOR GRAND PRODUCT POLY   ###
        ###                                               ###
        #####################################################

        beta  = self.transcript.challenge("beta")
        gamma = self.transcript.challenge("gamma")

        z_eval = [Fr(1)]
        s1_eval = self.params.domain.ntt(self.params.sig_1_poly)
        s2_eval = self.params.domain.ntt(self.params.sig_2_poly)
        s3_eval = self.params.domain.ntt(self.params.sig_3_poly)
        for i in range(self.params.n - 1):
            a_val = a_eval[i]
            b_val = b_eval[i]
            c_val = c_eval[i]

            s1_val = s1_eval[i]
            s2_val = s2_eval[i]
            s3_val = s3_eval[i]

            id_1 = self.params.domain[i]
            id_2 = self.params.domain[i] * self.params.domain.cosets[1]
            id_3 = self.params.domain[i] * self.params.domain.cosets[2]

            numerator = (a_val + beta*id_1 + gamma) * (b_val + beta*id_2 + gamma) * (c_val + beta*id_3 + gamma)
            denominator = (a_val + beta*s1_val + gamma) * (b_val + beta*s2_val + gamma) * (c_val + beta*s3_val + gamma)
            z_eval.append(z_eval[-1] * numerator / denominator)
        
        z_poly = Poly(self.params.domain.intt(z_eval))
        z_poly = z_poly + zh*Poly([Fr.sample(), Fr.sample(), Fr.sample()])
        cz = self.kzg.commit(z_poly)
        self.transcript.append("commit_z", cz)

        #####################################################
        ###                                               ###
        ###   ROUND 3: CHALLENGE FOR QUOTIENT POLY        ###
        ###                                               ###
        #####################################################

        alpha = self.transcript.challenge("alpha")

        
        pi_eval = [Fr(0)] * self.params.n
        for i, input_value in enumerate(public_inputs.values()):
            pi_eval[i] = input_value
        pi_poly = Poly(self.params.domain.intt(pi_eval))

        ql_poly = Poly(self.params.ql_poly)
        qr_poly = Poly(self.params.qr_poly)
        qm_poly = Poly(self.params.qm_poly)
        qo_poly = Poly(self.params.qo_poly)
        qc_poly = Poly(self.params.qc_poly)

        gates_poly  = ql_poly * a_poly + qr_poly * b_poly + qm_poly * a_poly * b_poly + qo_poly * c_poly + qc_poly + pi_poly

        id_1_poly = Poly([Fr(0), Fr(1)])                                
        id_2_poly = Poly([Fr(0), self.params.domain.cosets[1]])         
        id_3_poly = Poly([Fr(0), self.params.domain.cosets[2]]) 

        omega = self.params.domain.root_of_unity
        omega_i = Fr(1)
        zw_poly_array = []
        for coeff in z_poly.coefs:
            zw_poly_array.append(coeff * omega_i)
            omega_i *= omega
        zw_poly = Poly(zw_poly_array)

        f_poly = (a_poly + beta*id_1_poly + gamma) * (b_poly + beta*id_2_poly + gamma) * (c_poly + beta*id_3_poly + gamma)
        sig_1_poly = Poly(self.params.sig_1_poly)
        sig_2_poly = Poly(self.params.sig_2_poly)
        sig_3_poly = Poly(self.params.sig_3_poly)
        g_poly = (a_poly + beta*sig_1_poly + gamma) * (b_poly + beta*sig_2_poly + gamma) * (c_poly + beta*sig_3_poly + gamma)
        copy_1_poly = f_poly * z_poly - g_poly * zw_poly

        copy_2_poly = Poly(self.params.domain.intt([Fr(1)])) * (z_poly - Poly([Fr(1)]))

        t_poly = (gates_poly + alpha*copy_1_poly + alpha**2 * copy_2_poly)
        t_poly = t_poly / zh

        t_1_poly = Poly(t_poly.coefs[:self.params.n + 2])
        t_2_poly = Poly(t_poly.coefs[self.params.n + 2:2*self.params.n + 4])
        t_3_poly = Poly(t_poly.coefs[2*self.params.n + 4:])

        ro_01 = Fr.sample()
        ro_11 = Fr.sample()
        t_1_poly = t_1_poly + ro_01*Poly([Fr(0)] * (self.params.n + 2) + [Fr(1)])
        t_2_poly = t_2_poly - ro_01 + ro_11*Poly([Fr(0)] * (self.params.n + 2) + [Fr(1)])
        t_3_poly = t_3_poly - ro_11

        # assert t_poly == t_1_poly + t_2_poly * Poly([Fr(0)] * (self.params.n + 2) + [Fr(1)]) + t_3_poly * Poly([Fr(0)] * (self.params.n + 2 + self.params.n + 2) + [Fr(1)])

        ct_1 = self.kzg.commit(t_1_poly)
        ct_2 = self.kzg.commit(t_2_poly)
        ct_3 = self.kzg.commit(t_3_poly)

        self.transcript.append("commit_t_1", ct_1)
        self.transcript.append("commit_t_2", ct_2)
        self.transcript.append("commit_t_3", ct_3)

        ######################################################
        ###                                                ###
        ###   ROUND 4: CHALLENGE FOR EVALUATION POINT      ###
        ###                                                ###
        ######################################################

        zeta = self.transcript.challenge("zeta")
        zeta_omega = zeta * self.params.domain.root_of_unity

        a = a_poly(zeta)
        b = b_poly(zeta)
        c = c_poly(zeta)
        s1 = sig_1_poly(zeta)
        s2 = sig_2_poly(zeta)
        zw = z_poly(zeta_omega)

        self.transcript.append("a", a)
        self.transcript.append("b", b)
        self.transcript.append("c", c)
        self.transcript.append("s1", s1)
        self.transcript.append("s2", s2)
        self.transcript.append("z", zw)

        ######################################################
        ###                                                ###
        ###   ROUND 5: PROOF OF EVALUATIONS                ###
        ###                                                ###
        ######################################################

        v = self.transcript.challenge("v")

        l_gates_poly  = ql_poly * a + qr_poly * b + qm_poly * a * b + qo_poly * c + qc_poly + pi_poly(zeta)
        l_copy_1_poly = f_poly(zeta) * z_poly - zw * (a + beta*sig_1_poly(zeta) + gamma) * (b + beta*sig_2_poly(zeta) + gamma) * (c + beta*sig_3_poly + gamma)
        l_copy_2_poly = Poly(self.params.domain.intt([Fr(1)]))(zeta) * (z_poly - Fr(1))
        l_division    = zh(zeta) * (t_1_poly + t_2_poly * zeta**(self.params.n + 2) + t_3_poly * zeta**(2*self.params.n + 4))

        l_poly = l_gates_poly + alpha*l_copy_1_poly + alpha**2 * l_copy_2_poly - l_division

        proof = self.kzg.open(
            zeta, 
            zeta_omega, 
            [l_poly, a_poly, b_poly, c_poly, sig_1_poly, sig_2_poly], 
            [Fr(0), a, b, c, s1, s2], 
            z_poly, 
            zw, 
            v
        )

        return Proof(
            commit_a=ca,
            commit_b=cb,
            commit_c=cc,
            commit_z=cz,
            commit_t_1=ct_1,
            commit_t_2=ct_2,
            commit_t_3=ct_3,
            eval_a=a,
            eval_b=b,
            eval_c=c,
            eval_s1=s1,
            eval_s2=s2,
            eval_z=zw,
            proof_w=proof[0],
            proof_wz=proof[1]
        )


@dataclass
class Proof:
    commit_a: G1
    commit_b: G1
    commit_c: G1
    commit_z: G1
    commit_t_1: G1
    commit_t_2: G1
    commit_t_3: G1
    eval_a: Fr
    eval_b: Fr
    eval_c: Fr
    eval_s1: Fr
    eval_s2: Fr
    eval_z: Fr
    proof_w: G1
    proof_wz: G1