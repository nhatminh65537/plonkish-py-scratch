r = 21888242871839275222246405745257275088548364400416034343698204186575808495617

class Fr:
    def __init__(self, value=0):
        self.value = value % r

    def __add__(self, other):
        if not isinstance(other, Fr):
            return NotImplemented
        return Fr(self.value + other.value)
    
    def __sub__(self, other):
        return Fr(self.value - other.value)
    
    def __mul__(self, other):
        if not isinstance(other, Fr):
            return NotImplemented
        return Fr(self.value * other.value)
    
    def __pow__(self, exponent):
        return Fr(pow(self.value, exponent, r))
    
    def __truediv__(self, other):
        return self * other ** -1
    
    def __neg__(self):
        return Fr(- self.value)
    
    def __eq__(self, other):
        return self.value == other.value
        
    def __repr__(self):
        return f"Fr({self.value})"
    
    @classmethod
    def nth_root_of_unity(cls, n):
        assert  (r - 1) % n == 0, "n must divide r-1 for a primitive nth root of unity to exist."
        return cls(5) ** ((r - 1) // n)
    
    @classmethod
    def sample(cls):
        from os import urandom
        MASK = 2**254 - 1
        while True:
            v = int.from_bytes(urandom(32), 'big') & MASK
            if v != 0 and v < r:
                return cls(v)
