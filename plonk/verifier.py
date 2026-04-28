from field.fr import Fr
from pcs.kzg import SRS, PlonkKZG
from pcs.poly import Poly
from plonk.preprocess import VerifierParams
from plonk.prover import Proof
from plonk.transcript import Transcript
from circuit.circuit import Circuit, Gate, WirePair

class Verifier:
    def __init__(self, public_inputs: dict[str, Fr], params: VerifierParams, srs: SRS):
        self.params = params
        self.transcript = Transcript()
        self.public_inputs = public_inputs
        self.kzg = PlonkKZG(srs)

    def verify(self, proof: Proof):
        assert proof.commit_a.on_curve(), "Proof commitment A is not on the curve."
        assert proof.commit_b.on_curve(), "Proof commitment B is not on the curve."
        assert proof.commit_c.on_curve(), "Proof commitment C is not on the curve."
        assert proof.commit_z.on_curve(), "Proof commitment Z is not on the curve."
        assert proof.commit_t_1.on_curve(), "Proof commitment T_1 is not on the curve."
        assert proof.commit_t_2.on_curve(), "Proof commitment T_2 is not on the curve."
        assert proof.commit_t_3.on_curve(), "Proof commitment T_3 is not on the curve."
        assert proof.proof_w.on_curve(), "Proof W is not on the curve."
        assert proof.proof_wz.on_curve(), "Proof Wz is not on the curve."

        l = len(self.public_inputs)

        self.transcript.append("commit_a", proof.commit_a)
        self.transcript.append("commit_b", proof.commit_b)
        self.transcript.append("commit_c", proof.commit_c)
        beta  = self.transcript.challenge("beta")
        gamma = self.transcript.challenge("gamma")

        self.transcript.append("commit_z", proof.commit_z)
        alpha = self.transcript.challenge("alpha")

        self.transcript.append("commit_t_1", proof.commit_t_1)
        self.transcript.append("commit_t_2", proof.commit_t_2)
        self.transcript.append("commit_t_3", proof.commit_t_3)
        zeta = self.transcript.challenge("zeta")

        self.transcript.append("a", proof.eval_a)
        self.transcript.append("b", proof.eval_b)
        self.transcript.append("c", proof.eval_c)
        self.transcript.append("s1", proof.eval_s1)
        self.transcript.append("s2", proof.eval_s2)
        self.transcript.append("z", proof.eval_z)
        v = self.transcript.challenge("v")

        pi_eval = [Fr(0)] * self.params.n
        for i, w in enumerate(self.public_inputs.values()):
            pi_eval[i] = Fr(w.value)
        pi = Poly(self.params.domain.intt(pi_eval))(zeta)
        zh = zeta**self.params.n - Fr(1)
        l1 = zh / (Fr(self.params.n) * (zeta - Fr(1)))
        
        c_l_gates = self.params.ql_commit * proof.eval_a + self.params.qr_commit * proof.eval_b + self.params.qm_commit * proof.eval_a * proof.eval_b + self.params.qo_commit * proof.eval_c + self.params.qc_commit + pi * self.params.g1
        c_l_copy_1 = proof.commit_z * (proof.eval_a + beta*zeta + gamma) * (proof.eval_b + beta*zeta*self.params.domain.cosets[1] + gamma) * (proof.eval_c + beta*zeta*self.params.domain.cosets[2] + gamma) \
            - proof.eval_z*(proof.eval_a + beta*proof.eval_s1 + gamma) * (proof.eval_b + beta*proof.eval_s2 + gamma) * ((proof.eval_c + gamma) * self.params.g1 + beta*self.params.sig_3_commit)
        c_l_copy_2 = l1 * (proof.commit_z - self.params.g1)
        c_l_division = zh * (proof.commit_t_1 + proof.commit_t_2 * zeta ** (self.params.n + 2) + proof.commit_t_3 * zeta ** (2*self.params.n + 4))

        c_l = c_l_gates + alpha * c_l_copy_1 + alpha**2 * c_l_copy_2 - c_l_division

        u = self.transcript.challenge("u")
        
        return self.kzg.verify(
            zeta,
            zeta * self.params.domain.root_of_unity,
            [c_l, proof.commit_a, proof.commit_b, proof.commit_c, self.params.sig_1_commit, self.params.sig_2_commit],
            proof.commit_z,
            [Fr(0), proof.eval_a, proof.eval_b, proof.eval_c, proof.eval_s1, proof.eval_s2],
            proof.eval_z,
            proof.proof_w,
            proof.proof_wz,
            v,
            u
        )