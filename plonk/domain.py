from field.fr import Fr, r


class Domain:
    def __init__(self, size: int):
        assert  (r - 1) % size == 0, "Size must divide r-1 for a primitive root of unity to exist."
        self.size = size
        self.root_of_unity = Fr(5) ** ((r - 1) // size)
        current = Fr(1)
        self.elements = [current]
        for _ in range(1, size):
            current *= self.root_of_unity
            self.elements.append(current)
        self.cosets = [Fr(1), Fr(5)**2, Fr(5)**3]

    def __getitem__(self, index):
        return self.elements[index % self.size]
    
    def _exponent_of_two(self, n):
        if n == 0:
            return 0
        exp = 0
        while n % 2 == 0:
            n //= 2
            exp += 1
        if n != 1:
            raise ValueError("n must be a power of 2.")
        return exp
    
    def ntt(self, poly_coefs: list[Fr]) -> list[Fr]:
        n = self.size
        if len(poly_coefs) > n:
            raise ValueError("Polynomial degree exceeds the size of the domain.")
        poly_coefs += [Fr(0)] * (n - len(poly_coefs))
        
        e = self._exponent_of_two(n)
        re_index = [0] * n
        for i in range(n):
            rev = 0
            for j in range(e):
                if (i >> j) & 1:
                    rev |= 1 << (e - 1 - j)
            re_index[i] = rev

        ntt_coefs = [poly_coefs[re_index[i]] for i in range(n)]
        for s in range(1, e + 1):
            m = 1 << s
            for k in range(0, n, m):
                for j in range(m // 2):
                    t = ntt_coefs[k + j + m // 2] * self.elements[j * (n // m)]
                    u = ntt_coefs[k + j]
                    ntt_coefs[k + j] = u + t
                    ntt_coefs[k + j + m // 2] = u - t
        return ntt_coefs
    
    def intt(self, eval_coefs: list[Fr]) -> list[Fr]:
        n = self.size
        if len(eval_coefs) > n:
            raise ValueError("Polynomial degree exceeds the size of the domain.")
        eval_coefs += [Fr(0)] * (n - len(eval_coefs))
        e = self._exponent_of_two(n)
        re_index = [0] * n
        for i in range(n):
            rev = 0
            for j in range(e):
                if (i >> j) & 1:
                    rev |= 1 << (e - 1 - j)
            re_index[i] = rev

        intt_coefs = [eval_coefs[re_index[i]] for i in range(n)]
        for s in range(1, e + 1):
            m = 1 << s
            for k in range(0, n, m):
                for j in range(m // 2):
                    t = intt_coefs[k + j + m // 2] * self.elements[- j * (n // m)]
                    u = intt_coefs[k + j]
                    intt_coefs[k + j] = u + t
                    intt_coefs[k + j + m // 2] = u - t
        
        inv_n = Fr(n) ** -1
        return [coef * inv_n for coef in intt_coefs]
        

if __name__ == "__main__":
    domain = Domain(8)
    poly_coefs = [Fr(1), Fr(2), Fr(3), Fr(4), Fr(5), Fr(6), Fr(7), Fr(8)]
    ntt_coefs = domain.ntt(poly_coefs)
    print("NTT Coefficients:", ntt_coefs)
    intt_coefs = domain.intt(ntt_coefs)
    print("INTT Coefficients:", intt_coefs)
    ntt_coefs_2 = domain.ntt(ntt_coefs)
    print("Double NTT Coefficients:", ntt_coefs_2)