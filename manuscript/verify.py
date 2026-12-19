from functools import cache

from sympy import Poly, Rational, Symbol, ZZ
from sympy.polys.matrices import DomainMatrix


root = Symbol('t')
ratio = Symbol('w')
ring = ZZ.poly_ring(root)
polynomial_ring = ZZ.poly_ring(ratio)
root_value, = ring.gens
ratio_value, = polynomial_ring.gens


@cache
def junction_coefficients(index):
    variable = Symbol('x')
    polynomial = Poly((variable - root)**(index + 1) *
                      (variable - (1 - root))**(index - 1), variable)
    return tuple(ring.from_sympy(coefficient) for coefficient in polynomial.all_coeffs())


def toeplitz_determinant(coefficients, index, size, domain):
    entries = [[coefficients[index + column - row]
                if 0 <= index + column - row < len(coefficients) else domain.zero
                for column in range(size)] for row in range(size)]
    return DomainMatrix(entries, (size, size), domain).det()


def normalized_determinant(exponent, index):
    size = exponent - index
    determinant = toeplitz_determinant(junction_coefficients(index), index, size, ring)
    quotient = determinant.exquo(root_value**size)
    coefficients = quotient.to_dense()
    constant, linear = polynomial_ring.zero, polynomial_ring.zero
    for coefficient in coefficients:
        constant, linear = coefficient + ratio_value * linear, constant + linear
    if linear:
        raise ArithmeticError(f'Nonzero linear remainder for {(exponent, index)}')
    if not constant:
        raise ArithmeticError(f'Zero determinant polynomial for {(exponent, index)}')
    return Poly(polynomial_ring.to_sympy(constant), ratio, domain=ZZ)


def ordinary_determinants(exponent, first_coefficient, second_coefficient):
    variable = Symbol('x')
    characteristic = Poly(variable**2 - first_coefficient * variable - second_coefficient, variable, domain=ZZ)
    return [toeplitz_determinant((characteristic**index).rep.to_list(), index, exponent - index, ZZ)
            if index < exponent else 1 for index in range(exponent + 1)]


def main():
    zeros = []
    for exponent in range(2, 21):
        for index in range(1, exponent):
            normalized = normalized_determinant(exponent, index)
            if exponent <= 5:
                print(f'N_({exponent},{index})(w) = {normalized.as_expr()}', flush=True)
            for value in sorted(normalized.ground_roots()):
                if value != 0 and 1 + 4 * value > 0:
                    zeros.append((exponent, index, value))
    if zeros != [(4, 3, Rational(1)), (5, 4, Rational(1, 3))]:
        raise ArithmeticError(f'Unexpected admissible rational roots: {zeros}')
    print('Admissible rational roots (k,i,w):', zeros)
    expected_determinants = {(4, 1, 1): [1, -3, 5, 5, 1],
                             (5, 3, 3): [1, 171, 1296, 1701, -189, 1],
                             (6, 3, 3): [1, -648, 20412, 0, 35721, 567, 1]}
    for (exponent, first_coefficient, second_coefficient), expected in expected_determinants.items():
        values = ordinary_determinants(exponent, first_coefficient, second_coefficient)
        if values != expected:
            raise ArithmeticError(f'Unexpected ordinary determinants: {values}')
        print(f'Delta_({exponent},i) at ({first_coefficient},{second_coefficient}):', values)


if __name__ == '__main__':
    main()
