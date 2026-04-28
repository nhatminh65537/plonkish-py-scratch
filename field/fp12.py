from field.fp6 import Fp6, gamma
from field.fp2 import Fp2
from field.fp import Fp

class Fp12:
    def __init__(self, g=Fp6(), h=Fp6()):
        # g + h * w, where w^2 = v, v^3 = ksi
        self.g : Fp6 = g
        self.h : Fp6 = h

    def __add__(self, other):
        return Fp12(self.g + other.g, self.h + other.h)
    
    def __sub__(self, other):
        return Fp12(self.g - other.g, self.h - other.h)
    
    def __mul__(self, other):
        gg = self.g * other.g
        hh = self.h * other.h

        gh = (self.g + self.h) * (other.g + other.h) - gg - hh

        return Fp12(gg + hh.mul_by_v(), gh)
    
    def inv(self):
        Ninv = (self.g * self.g - (self.h * self.h).mul_by_v()).inv()
        return Fp12(self.g * Ninv, - self.h * Ninv)
    
    def __eq__(self, other):
        return self.g == other.g and self.h == other.h
    
    def conjugate(self):
        return Fp12(self.g, - self.h)
    
    def __pow__(self, exponent):
        if exponent < 0:
            return self.inv() ** (- exponent)
        result = Fp12.from_int(Fp6(Fp2(Fp(1), Fp(0)), Fp2(Fp(0), Fp(0)), Fp2(Fp(0), Fp(0))), Fp6(Fp2(Fp(0), Fp(0)), Fp2(Fp(0), Fp(0)), Fp2(Fp(0), Fp(0))))
        base = self
        while exponent > 0:
            if exponent & 1:
                result *= base
            base *= base
            exponent >>= 1

        return result
    
    def frobenius(self, e=1):
        return Fp12(self.g.frobenius(e), self.h.frobenius(e) * Fp6(gamma(e, 1), Fp2(Fp(0), Fp(0)), Fp2(Fp(0), Fp(0))))
    
    def __repr__(self):
        return f"Fp12({self.g}, {self.h})"
    
    def transform_to_w_basis(self):
        # [1, u, v, uv, v^2, uv^2, w, uw, vw, uvw, v^2w, uv^2w]
        # [1, w, w^2, w^3, w^4, w^5, w^6, w^7, w^8, w^9, w^10, w^11]
        coord = [self.g.a.a, self.g.a.b, self.g.b.a, self.g.b.b, self.g.c.a, self.g.c.b, self.h.a.a, self.h.a.b, self.h.b.a, self.h.b.b, self.h.c.a, self.h.c.b]
        M = [
            [1, -9,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  # w^0
            [0,  0,  0,  0,  0,  0,  1, -9,  0,  0,  0,  0],  # w^1
            [0,  0,  1, -9,  0,  0,  0,  0,  0,  0,  0,  0],  # w^2
            [0,  0,  0,  0,  0,  0,  0,  0,  1, -9,  0,  0],  # w^3
            [0,  0,  0,  0,  1, -9,  0,  0,  0,  0,  0,  0],  # w^4
            [0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1, -9],  # w^5
            [0,  1,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0],  # w^6
            [0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0],  # w^7
            [0,  0,  0,  1,  0,  0,  0,  0,  0,  0,  0,  0],  # w^8
            [0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0],  # w^9
            [0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  0],  # w^10
            [0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1],  # w^11
        ]
        M = [[Fp(M[i][j]) for j in range(12)] for i in range(12)]
        new_coord = [sum([M[i][j] * coord[j] for j in range(12)], Fp(0)) for i in range(12)]
        return new_coord
    
    @classmethod
    def transform_to_tower_basis(cls, coord):
        Minv = [
            [1,  0,  0,  0,  0,  0,  9,  0,  0,  0,  0,  0],  # 1
            [0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0],  # u
            [0,  0,  1,  0,  0,  0,  0,  0,  9,  0,  0,  0],  # v
            [0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0],  # uv
            [0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  9,  0],  # v²
            [0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0],  # uv²
            [0,  1,  0,  0,  0,  0,  0,  9,  0,  0,  0,  0],  # w
            [0,  0,  0,  0,  0,  0,  0,  1,  0,  0,  0,  0],  # uw
            [0,  0,  0,  1,  0,  0,  0,  0,  0,  9,  0,  0],  # vw
            [0,  0,  0,  0,  0,  0,  0,  0,  0,  1,  0,  0],  # uvw
            [0,  0,  0,  0,  0,  1,  0,  0,  0,  0,  0,  9],  # v²w
            [0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  1],  # uv²w
        ]
        Minv = [[Fp(Minv[i][j]) for j in range(12)] for i in range(12)]
        new_coord = [sum([Minv[i][j] * coord[j] for j in range(12)], Fp(0)) for i in range(12)]
        g = cls(
                Fp6(
                    Fp2(new_coord[0], new_coord[1]),
                    Fp2(new_coord[2], new_coord[3]),
                    Fp2(new_coord[4], new_coord[5]),
                ),
                Fp6(
                    Fp2(new_coord[6], new_coord[7]),
                    Fp2(new_coord[8], new_coord[9]),
                    Fp2(new_coord[10], new_coord[11]),
                )
        )
        return g

    @classmethod
    def from_int(cls, *args):
        assert len(args) == 12
        return cls(
            Fp6(
                Fp2(Fp(args[0]), Fp(args[1])),
                Fp2(Fp(args[2]), Fp(args[3])),
                Fp2(Fp(args[4]), Fp(args[5])),
            ),
            Fp6(
                Fp2(Fp(args[6]), Fp(args[7])),
                Fp2(Fp(args[8]), Fp(args[9])),
                Fp2(Fp(args[10]), Fp(args[11])),
            )
        )
    

if __name__ == "__main__":
    a = Fp12.from_int(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12)
    b = Fp12.from_int(13, 14, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24)
    print("a * b =", (a * b).transform_to_w_basis())
    print("a^-1 =", a.inv().transform_to_w_basis())

    from py_ecc.fields import optimized_bn128_FQ12 as py_ecc_FQ12
    flat_a = a.transform_to_w_basis()
    flat_b = b.transform_to_w_basis()
    a_py_ecc = py_ecc_FQ12([x.value for x in flat_a])
    b_py_ecc = py_ecc_FQ12([x.value for x in flat_b])
    print("py_ecc a * b =", a_py_ecc * b_py_ecc)
    print("py_ecc a^-1 =", a_py_ecc.inv())


    x = [1337] * 12
    tower_x  = Fp12.transform_to_tower_basis([Fp(xi) for xi in x])**-3
    py_ecc_x = py_ecc_FQ12(x).inv()**3
    print("tower_x =", tower_x.transform_to_w_basis())
    print("py_ecc_x =", py_ecc_x)
    
    from field.fp import p
    assert a.frobenius(1) == a ** p
    assert a.frobenius(2) == a ** p ** 2
    assert a.frobenius(3) == a ** p ** 3