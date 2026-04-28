from field.fr import Fr

class Poly:
    def __init__(self, coefficients: list[Fr] = []):
        self.coefs = coefficients

    def __add__(self, other):
        if isinstance(other, Fr):
            return self + Poly([other])
        max_len = max(len(self.coefs), len(other.coefs))
        new_coefs = [Fr(0)] * max_len
        for i in range(max_len):
            coeff1 = self.coefs[i] if i < len(self.coefs) else Fr(0)
            coeff2 = other.coefs[i] if i < len(other.coefs) else Fr(0)
            new_coefs[i] = coeff1 + coeff2
        return Poly(new_coefs)
    
    def __radd__(self, other):
        return self + other
    
    def __sub__(self, other):
        if isinstance(other, Fr):
            return self - Poly([other])
        max_len = max(len(self.coefs), len(other.coefs))
        new_coefs = [Fr(0)] * max_len
        for i in range(max_len):
            coeff1 = self.coefs[i] if i < len(self.coefs) else Fr(0)
            coeff2 = other.coefs[i] if i < len(other.coefs) else Fr(0)
            new_coefs[i] = coeff1 - coeff2
        return Poly(new_coefs)
    
    def __mul__(self, other):
        if isinstance(other, Fr):
            return Poly([coeff * other for coeff in self.coefs])
        
        new_coefs = [Fr(0)] * (len(self.coefs) + len(other.coefs) - 1)
        for i in range(len(self.coefs)):
            for j in range(len(other.coefs)):
                new_coefs[i + j] += self.coefs[i] * other.coefs[j]
        return Poly(new_coefs)

    def __rmul__(self, other):
        return self * other
    
    def __divmod__(self, other):
        if len(other.coefs) == 0:
            raise ZeroDivisionError("Polynomial division by zero")
        
        quotient_coefs = [Fr(0)] * (len(self.coefs) - len(other.coefs) + 1)
        remainder_coefs = self.coefs[:]
        
        while len(remainder_coefs) >= len(other.coefs):
            leading_coeff_ratio = remainder_coefs[-1] / other.coefs[-1]
            degree_diff = len(remainder_coefs) - len(other.coefs)
            quotient_coefs[degree_diff] = leading_coeff_ratio
            
            for i in range(len(other.coefs)):
                remainder_coefs[degree_diff + i] -= leading_coeff_ratio * other.coefs[i]
            
            while len(remainder_coefs) > 0 and remainder_coefs[-1] == Fr(0):
                remainder_coefs.pop()
        
        return Poly(quotient_coefs), Poly(remainder_coefs)
    
    def __truediv__(self, other):
        if isinstance(other, Fr):
            return Poly([coeff / other for coeff in self.coefs])
        quotient, remainder = divmod(self, other)
        if remainder != Poly():
            raise ValueError("Polynomial division is not exact")
        return quotient
    
    def __mod__(self, other):
        _, remainder = divmod(self, other)
        return remainder
    
    def __neg__(self):
        return Poly([- coeff for coeff in self.coefs])
    
    def __eq__(self, other):
        return self.coefs == other.coefs

    def __repr__(self):
        return f"Poly({self.coefs})"
    
    def __call__(self, x):
        result = Fr(0)
        power_of_x = Fr(1)
        for coeff in self.coefs:
            result += coeff * power_of_x
            power_of_x *= x
        return result


def lagrange_basis_polynomial(i, x_values):
    numerator = Poly([Fr(1)])
    denominator = Fr(1)
    x_i = x_values[i]
    for j, x_j in enumerate(x_values):
        if j != i:
            numerator *= Poly([- x_j, Fr(1)])
            denominator *= x_i - x_j
    return numerator / Poly([denominator])

def lagrange_interpolation(x_values, y_values):
    assert len(x_values) == len(y_values)
    n = len(x_values)
    result = Poly([Fr(0)])
    for i in range(n):
        basis_poly = lagrange_basis_polynomial(i, x_values)
        result += basis_poly * y_values[i]
    return result
    
if __name__ == "__main__":
    p1 = Poly([Fr(1), Fr(2), Fr(3)])
    p2 = Poly([Fr(4), Fr(5)])
    print(f"{p1 = }")
    print(f"{p2 = }")
    print(f"{p1 + p2 = }")
    print(f"{p1 * p2 = }")
    q = p1 / p2
    r = p1 % p2
    print(f"{q = }")
    print(f"{r = }")
    print(f"{q * p2 + r = }")

    x_values = [Fr(1), Fr(2), Fr(3)]
    y_values = [Fr(4), Fr(5), Fr(6)]
    interpolating_poly = lagrange_interpolation(x_values, y_values)
    print(f"{interpolating_poly = }")
    for x, y in zip(x_values, y_values):
        print(f"P({x}) = {interpolating_poly(x)} (should be {y})")