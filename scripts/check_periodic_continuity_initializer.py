#!/usr/bin/env python3
"""Check a periodic incompressible pressure/continuity initialization formula."""
import argparse
import hashlib
import json
import math
import resource
import time
from pathlib import Path

import numpy as np

L = 0.004
RHO = 1060.0
NU = 0.004 / RHO
A = 0.005
PLAN = Path('docs/periodic-continuity-initializer-plan.md')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


class Periodic:
    def __init__(self, n):
        self.n = n
        self.k = 2 * np.pi * np.fft.fftfreq(n, d=L / n)
        # Array order is z, y, x; vector component order is x, y, z.
        kz, ky, kx = np.meshgrid(self.k, self.k, self.k, indexing='ij')
        self.ks = (kx, ky, kz)
        self.k2 = kx*kx + ky*ky + kz*kz

    def derivative(self, v, axis):
        return np.fft.ifftn(1j * self.ks[axis] * np.fft.fftn(v)).real

    def laplacian(self, v):
        return np.fft.ifftn(-self.k2 * np.fft.fftn(v)).real

    def poisson(self, source):
        hat = np.fft.fftn(source)
        out = np.zeros_like(hat)
        np.divide(-hat, self.k2, out=out, where=self.k2 != 0)
        return np.fft.ifftn(out).real

    def gradient(self, v):
        return np.stack([self.derivative(v, i) for i in range(3)], axis=-1)

    def divergence(self, v):
        return sum(self.derivative(v[..., i], i) for i in range(3))

    def jacobian(self, v):
        # jac[...,i,j] = partial_j(v_i)
        return np.stack([self.gradient(v[..., i]) for i in range(3)], axis=-2)

    def pressure(self, velocity):
        jac = self.jacobian(velocity)
        source = -RHO * np.einsum('...ij,...ji->...', jac, jac)
        return self.poisson(source), source


def norm(v):
    return float(np.linalg.norm(v.ravel()))


def ratio(numerator, denominator):
    value = norm(denominator)
    if value < 1e-30:
        raise ValueError('indeterminate relative error: zero denominator')
    return norm(numerator) / value


def fields(n, kind):
    q = (np.arange(n) + 0.5) * (2*np.pi/n)
    z, y, x = np.meshgrid(q, q, q, indexing='ij')
    if kind == 'beltrami':
        return A*np.stack((np.sin(z)+np.cos(y), np.sin(x)+np.cos(z),
                           np.sin(y)+np.cos(x)), axis=-1)
    if kind == 'taylor_green':
        return A*np.stack((np.sin(x)*np.cos(y), -np.cos(x)*np.sin(y),
                           np.zeros_like(x)), axis=-1)
    if kind == 'mixed':
        return A*np.stack((np.sin(z)+0.3*np.cos(2*y), 0.7*np.sin(x)+0.2*np.cos(z),
                           0.4*np.sin(y)+0.1*np.cos(2*x)), axis=-1)
    raise ValueError(kind)


def calculate(n, kind):
    grid = Periodic(n)
    u = fields(n, kind)
    jac = grid.jacobian(u)
    p, source = grid.pressure(u)
    a = (-np.einsum('...j,...ij->...i', u, jac) - grid.gradient(p)/RHO
         + NU*np.stack([grid.laplacian(u[..., i]) for i in range(3)], axis=-1))
    jac_a = grid.jacobian(a)
    source_t = -2*RHO*np.einsum('...ij,...ji->...', jac, jac_a)
    pt = grid.poisson(source_t)
    h = L/n
    steps = math.ceil(0.05*NU/(h*h/30))
    dt = 0.05/steps
    cs2 = (h/dt)**2/3
    r = 1 + p/(RHO*cs2)
    r_t = pt/(RHO*cs2)
    adv = grid.divergence(r[..., None]*u)
    forcing = -r_t-adv
    phi = grid.poisson(forcing)
    delta = grid.gradient(phi)/r[..., None]
    continuity = r_t + grid.divergence(r[..., None]*(u+delta))
    eps = 1e-5
    pp, _ = grid.pressure(u+eps*a)
    pm, _ = grid.pressure(u-eps*a)
    pt_finite = (pp-pm)/(2*eps)
    q = (np.arange(n)+0.5)*2*np.pi/n
    z, y, x = np.meshgrid(q, q, q, indexing='ij')
    k = 2*np.pi/L
    analytic = None
    if kind == 'beltrami':
        exact_p = -RHO/2*(np.sum(u*u, axis=-1)-3*A*A)
        analytic = (exact_p, -2*NU*k*k*exact_p)
    elif kind == 'taylor_green':
        exact_p = RHO*A*A/4*(np.cos(2*x)+np.cos(2*y))
        analytic = (exact_p, -4*NU*k*k*exact_p)
    rms_source = norm(forcing)/math.sqrt(n**3)
    if rms_source < 1e-30:
        raise ValueError('indeterminate compatibility: zero source')
    checks = {
        'finite_positive_density': bool(np.isfinite(r).all() and np.min(r)>0 and np.isfinite(delta).all()),
        'divergence': norm(grid.divergence(u))/math.sqrt(n**3)/(A*k) <= 1e-10,
        'pressure_poisson': ratio(grid.laplacian(p)-source, source) <= 1e-10,
        'pressure_derivative_poisson': ratio(grid.laplacian(pt)-source_t, source_t) <= 1e-10,
        'compatibility': abs(float(np.mean(forcing)))/rms_source <= 1e-10,
        'continuity': norm(continuity)/(norm(r_t)+norm(adv)) <= 1e-10,
        'correction_size': float(np.max(np.linalg.norm(delta, axis=-1)))/A <= 0.05,
        'finite_difference_pressure_derivative': ratio(pt_finite-pt, pt) <= 1e-8,
    }
    metrics = {
        'initial_divergence_normalized': norm(grid.divergence(u))/math.sqrt(n**3)/(A*k),
        'pressure_poisson_relative_residual': ratio(grid.laplacian(p)-source, source),
        'pressure_derivative_poisson_relative_residual': ratio(grid.laplacian(pt)-source_t, source_t),
        'mean_source_relative_to_rms': abs(float(np.mean(forcing)))/rms_source,
        'continuity_relative_residual': norm(continuity)/(norm(r_t)+norm(adv)),
        'maximum_correction_fraction': float(np.max(np.linalg.norm(delta, axis=-1)))/A,
        'minimum_relative_density': float(np.min(r)),
        'finite_difference_pt_relative_error': ratio(pt_finite-pt, pt),
    }
    if analytic is not None:
        metrics['analytic_p_relative_error'] = ratio(p-analytic[0], analytic[0])
        metrics['analytic_pt_relative_error'] = ratio(pt-analytic[1], analytic[1])
        checks['analytic_pressure'] = metrics['analytic_p_relative_error'] <= 1e-10
        checks['analytic_pressure_derivative'] = metrics['analytic_pt_relative_error'] <= 1e-10
    return {'field': kind, 'n': n, 'steps': steps, 'dt_s': dt,
            'metrics': metrics, 'checks': checks, 'passed': all(checks.values())}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    start = time.monotonic()
    cases = [calculate(n, kind) for n in (16, 32)
             for kind in ('beltrami', 'taylor_green', 'mixed')]
    elapsed = time.monotonic()-start
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    result = {'schema': 'periodic-continuity-formulation-v1',
              'plan_sha256': sha(PLAN), 'script_sha256': sha(Path(__file__)),
              'cases': cases, 'elapsed_s': elapsed, 'peak_rss_kib': rss,
              'passed': all(c['passed'] for c in cases) and elapsed <= 120 and rss <= 2*1024*1024,
              'original_beltrami_benchmark_passed': False,
              'solver_acceptance': False, 'clinical_acceptance': False}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('x') as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write('\n')
    for c in cases:
        print(json.dumps({'n': c['n'], 'field': c['field'], 'passed': c['passed'],
                          'failed_checks': [k for k, v in c['checks'].items() if not v]}), flush=True)
    raise SystemExit(0 if result['passed'] else 2)


if __name__ == '__main__':
    main()
