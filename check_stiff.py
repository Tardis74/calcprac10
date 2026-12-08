#!/usr/bin/env python3
"""Сверка решений жёсткой системы с scipy solve_ivp"""
import numpy as np
from scipy.integrate import solve_ivp
import sys


def f(t, y):
    return [
        -0.05 * y[0] + 1.0e4 * y[1] * y[2],
         0.05 * y[0] - 1.0e4 * y[1] * y[2] - 1.0e7 * y[1],
         1.0e7 * y[1],
    ]


def main():
    rosen  = np.loadtxt('rosen.dat')
    precor = np.loadtxt('precor.dat')

    t_vals = rosen[:, 0]
    n = len(t_vals)

    sol = solve_ivp(f, [t_vals[0], t_vals[-1]], [1.0, 0.0, 0.0],
                    method='Radau', rtol=1e-10, atol=1e-12, t_eval=t_vals)
    if not sol.success:
        print('Radau не сошёлся:', sol.message)
        sys.exit(1)
    X_ref = sol.y.T

    print(f'Точек: {n}, t = [0, {t_vals[-1]}]')
    print(f'{"":<10}{"max|x-Ref|":>15}{"max|x1+x2+x3-1|":>22}')
    print('-' * 50)

    for name, data in [('rosen.dat', rosen), ('precor.dat', precor)]:
        X = data[:, 1:]
        err = np.max(np.abs(X - X_ref))
        cons = np.max(np.abs(X.sum(axis=1) - 1.0))
        print(f'{name:<10}{err:>15.3e}{cons:>22.3e}')

    # Значения в конечной точке
    print()
    print(f'{"":<10}{"x1(100)":>15}{"x2(100)":>15}{"x3(100)":>15}')
    print(f'{"ref":<10}{X_ref[-1,0]:>15.5e}{X_ref[-1,1]:>15.5e}{X_ref[-1,2]:>15.5e}')
    for name, data in [('rosen', rosen), ('precor', precor)]:
        xf = data[-1, 1:]
        print(f'{name:<10}{xf[0]:>15.5e}{xf[1]:>15.5e}{xf[2]:>15.5e}')

    ok = True
    for name, data in [('rosen.dat', rosen), ('precor.dat', precor)]:
        X = data[:, 1:]
        err = np.max(np.abs(X - X_ref))
        if err > 1e-3:
            ok = False
    print()
    print('OK' if ok else 'FAIL')
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
