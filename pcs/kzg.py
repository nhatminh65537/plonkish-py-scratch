from field.fr import Fr
from curve.g1 import G1, g1
from curve.g2 import G2, g2
from pcs.poly import Poly
from field.fp import Fp
from pairing.pairing import ate_pairing


class SRS:
    def __init__(self):
        self.srs_g1 = []
        self.srs_g2 = []
        self.number_of_constraints = -1

    def generate_srs(self, number_of_constraints: int):
        tau = Fr.sample()
        self.srs_g1 = [g1]
        for i in range(1, number_of_constraints + 2):
            self.srs_g1.append(self.srs_g1[-1] * tau)

        self.srs_g2 = [g2]
        for i in range(1, 2):
            self.srs_g2.append(self.srs_g2[-1] * tau)
        self.number_of_constraints = number_of_constraints

    def write_srs_to_file(self, filename: str):
        if self.number_of_constraints == -1:
            raise ValueError("SRS not initialized. Call generate_srs first.")
        with open(filename, 'w') as f:            
            f.write(str(self.srs_g1) + '\n')
            f.write(str(self.srs_g2) + '\n')
    
    def read_srs_from_file(self, filename: str):
        from curve.g1 import G1
        from curve.g2 import G2
        from field.fp import Fp
        from field.fp2 import Fp2

        with open(filename, 'r') as f:
            self.srs_g1 = eval(f.readline())
            self.srs_g2 = eval(f.readline())
        self.number_of_constraints = len(self.srs_g1) - 2


class PlonkKZG:
    def __init__(self, srs: SRS):
        self.srs = srs

    def _mix_challenge(self, objects: list[Poly] | list[G1] | list[Fr], challenge: Fr):
        if isinstance(objects[0], Poly):
            result = Poly()
        elif isinstance(objects[0], G1):
            result = G1.infinity()
        elif isinstance(objects[0], Fr):
            result = Fr(0)
        else:
            raise ValueError("Unsupported object type for mixing challenge.")
        
        for i, obj in enumerate(objects):
            result += obj * (challenge ** i)
        return result

    def _eval_srs_g1(self, poly: Poly) -> G1:
        result = G1.infinity()
        for i, coeff in enumerate(poly.coefs):
            result += self.srs.srs_g1[i] * coeff
        return result

    def commit(self, poly: Poly) -> G1:
        if len(poly.coefs) > self.srs.number_of_constraints + 2:
            raise ValueError("Polynomial degree exceeds the maximum supported by the SRS.")
        return self._eval_srs_g1(poly)
    
    def open(self, 
             z: Fr, 
             zw: Fr, 
             polys_z: list[Poly], 
             evals_z: list[Fr], 
             poly_zw: Poly, 
             eval_zw: Fr, 
             v_challenge: Fr
             ) -> tuple[G1, G1]:
        
        qz = self._mix_challenge([polys_z[i] - evals_z[i] for i in range(len(polys_z))], v_challenge) 
        qz = qz / (Poly([-z, Fr(1)]))
        qzw = (poly_zw - Poly([eval_zw])) / (Poly([-zw, Fr(1)]))

        proof_w  = self._eval_srs_g1(qz)
        proof_wz = self._eval_srs_g1(qzw)
        return proof_w, proof_wz
    
    def verify(self, 
               z: Fr, 
               zw: Fr,
               commits_z: list[G1],
               commit_zw: G1,
               evals_z: list[Fr], 
               eval_zw: Fr, 
               proof_w: G1, 
               proof_wz: G1,
               v_challenge: Fr,
               u_challenge: Fr
               ) -> bool:
        F = self._mix_challenge(commits_z, v_challenge) - self._mix_challenge(evals_z, v_challenge) * self.srs.srs_g1[0] + u_challenge * (commit_zw - eval_zw * self.srs.srs_g1[0])

        lhs = ate_pairing(self.srs.srs_g2[1], proof_w + u_challenge * proof_wz)
        rhs = ate_pairing(self.srs.srs_g2[0], z*proof_w + u_challenge*zw*proof_wz + F)

        return lhs == rhs


if __name__ == "__main__":
    # import time
    # start_time = time.time()
    # number_of_constraints = 2**12
    # srs = SRS()
    # srs.generate_srs(number_of_constraints)
    # srs.write_srs_to_file("srs.txt")
    # print(f"SRS generation and writing to file took {time.time() - start_time:.2f} seconds")

    # Test the KZG commitment scheme
    srs = SRS()
    srs.read_srs_from_file('4096.srs')
    kzg = PlonkKZG(srs)
    z = Fr(123456789)
    zw = Fr(987654321)
    polys_z = [Poly([Fr(1), Fr(2)]), Poly([Fr(3), Fr(4)])]
    evals_z = [poly(z) for poly in polys_z]
    poly_zw = Poly([Fr(5), Fr(6)])
    eval_zw = poly_zw(zw)
    v_challenge = Fr(111111111)
    u_challenge = Fr(222222222)
    proof_w, proof_wz = kzg.open(z, zw, polys_z, evals_z, poly_zw, eval_zw, v_challenge)
    print("Proof: ", proof_w, proof_wz)
    assert kzg.verify(z, zw, [kzg.commit(poly) for poly in polys_z], kzg.commit(poly_zw), evals_z, eval_zw, proof_w, proof_wz, v_challenge, u_challenge)
    print("KZG commitment scheme test passed!")
