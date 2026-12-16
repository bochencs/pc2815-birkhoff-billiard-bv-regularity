"""Local identities and numerical stationary polygons for PC-2815."""

import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.linalg import solve_banded
from scipy.optimize import brentq, minimize_scalar


def check(label, actual, expected):
    if sp.simplify(actual - expected) != 0:
        raise ArithmeticError((label, actual, expected))
    print(f"PASS  {label}: {expected}")


def symbolic_checks():
    left, right, point, slope = sp.symbols('left right point slope', real=True)
    angle = sp.symbols('angle')
    rat = sp.Rational

    def triangle(expr):
        return sp.integrate(expr, (left, 0, right), (right, 0, 1))

    endpoints = sp.integrate((point - left)**2, (left, 0, point))
    endpoints += sp.integrate((right - point)**2, (right, point, 1))
    interior = sp.integrate(right - left, (left, 0, point), (right, point, 1))
    base = triangle((right - left)**2)
    kernel = point**2 * (1 - point)**2 / 16
    check('first variation', (endpoints - interior - base) / 2, kernel.diff(point, 2))
    for order in (0, 1):
        for edge in (0, 1):
            check(f'kernel jet {order} at {edge}', kernel.diff(point, order).subs(point, edge), 0)
    check('mean kernel', sp.integrate(kernel, (point, 0, 1)), rat(1, 480))
    check('half phase', kernel.subs(point, rat(1, 2)), rat(1, 256))
    check('nonzero force', kernel.diff(point).subs(point, rat(1, 4)), rat(3, 256))

    speed = 1 + slope * point
    turn = sp.series(speed**(-rat(1, 2)), slope, 0, 3).removeO()
    delta = sp.integrate(turn, (point, left, right))
    numerator = sp.expand(speed.subs(point, left) * speed.subs(point, right) * delta**2)
    coeffs = [triangle(numerator.coeff(slope, index)) for index in range(3)]
    leading = sum(value * slope**index for index, value in enumerate(coeffs)) / (2 + slope)
    check('affine speed expansion', sp.series(leading, slope, 0, 3).removeO(),
          rat(1, 24) - slope**2 / 320)
    check('constant speed chord', sp.series(angle - 2 * sp.sin(angle / 2), angle, 0, 7).removeO(),
          angle**3 / 24 - angle**5 / 1920)
    step, mesh = sp.symbols('step mesh')
    check('mesh coercivity', step**3 - mesh**3 - 3 * mesh**2 * (step - mesh),
          (step - mesh)**2 * (step + 2 * mesh))
    print('Exact symbolic assertions: 11/11')


def kink_check():
    left, right, phase = sp.symbols('left right phase')
    span = right - left
    crossing = span**2 * (right - phase) - span * (right - phase)**2 / 2
    after = span**2 * (left + right - 2 * phase) / 2
    moment = sp.integrate(crossing, (left, 0, phase), (right, phase, 1))
    moment += sp.integrate(after, (left, phase, right), (right, phase, 1))
    response = sp.factor((moment - (1 - phase)**2 / 24) / 2)
    if sp.simplify(response - phase**2 * (1 - phase)**2 / 16) != 0:
        raise ArithmeticError('incorrect hinge response')
    print('Independent exact hinge integral: PASS')


period = 2 * np.pi
harmonic = 4 / (3 * np.pi)


def experiment(strength, count):
    def radius(angle):
        return 1 + strength * (np.sin(angle / 2) + harmonic * np.cos(angle))

    def point(angle):
        def primitive(freq):
            return np.expm1(1j * freq * angle) / (1j * freq)

        return primitive(1) + strength * ((primitive(1.5) - primitive(.5)) / (2j)
                                          + harmonic * (primitive(2) + angle) / 2)

    def coordinate(angle):
        return quad(lambda arg: radius(arg)**(1 / 3), 0, angle, epsabs=1e-13)[0]

    total = coordinate(period)
    atom = 2 * strength * total / (3 * radius(0)**(4 / 3))
    target = total**3 * abs(atom) / 256
    if abs(point(period)) >= 1e-13:
        raise ArithmeticError('curve did not close')

    def perimeter(phase):
        pin = brentq(lambda arg: coordinate(arg) - phase * total / count, 0, period)
        angles = pin + period * np.arange(count) / count
        for iteration in range(15):
            wrapped = angles % period
            positions = point(wrapped)
            edges = np.roll(positions, -1) - positions
            lengths = abs(edges)
            direction = edges / lengths
            tangent = np.exp(1j * wrapped)
            departing = direction * tangent.conj()
            arriving = np.roll(direction, 1) * tangent.conj()
            residual = (arriving - departing).real[1:]
            if np.max(abs(residual)) < 2e-14:
                if not np.all(np.diff(np.r_[angles, pin + period]) > 0):
                    raise ArithmeticError('unordered polygon')
                return np.sum(lengths, dtype=np.longdouble)
            diagonal = (arriving.imag**2 / np.roll(lengths, 1) + departing.imag**2 / lengths
                        + (arriving.imag - departing.imag) / radius(wrapped))
            mixed = -departing.imag * np.roll(arriving.imag, -1) / lengths
            bands = np.array([np.r_[0, mixed[1:-1]], diagonal[1:], np.r_[mixed[1:-1], 0]])
            angles[1:] -= solve_banded((1, 1), bands, residual) / radius(wrapped[1:])
        raise ArithmeticError('Newton did not converge')

    phases = np.arange(32) / 32
    values = np.array([perimeter(phase) for phase in phases])
    center = phases[values.argmax()]
    refined = minimize_scalar(lambda phase: float(values.max() - perimeter(phase % 1)),
                              bounds=(center - 1/32, center + 1/32), method='bounded')
    if not refined.success:
        raise ArithmeticError('phase refinement failed')
    best = values.max() - min(0, refined.fun)
    gap = count**4 * (best - values[16 if strength > 0 else 0])
    error = abs(gap / target - 1)
    print(f'{strength:+.1f} {count:3d}  {center:.3f}  {gap:.9f}  {target:.6f}  {error:.3e}')
    return target, error


def numerical_checks():
    print('Numerical stationary candidates, not certified global maxima')
    print(' eps   q   grid   scaled gap   limit     relative error')
    for strength, prediction in ((.3, 1.309974), (-.3, 1.100334)):
        previous = np.inf
        for count in (5, 10, 20, 40, 80):
            target, error = experiment(strength, count)
            if round(target, 6) != prediction or not error < previous:
                raise ArithmeticError('unexpected limit or nondecreasing error')
            if count >= 40 and error >= .001:
                raise ArithmeticError('large finite-period discrepancy')
            previous = error
    print('Finite-period convergence checks: 10/10')


if __name__ == '__main__':
    symbolic_checks()
    kink_check()
    numerical_checks()
