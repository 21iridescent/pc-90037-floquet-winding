#!/usr/bin/env python3
"""
Independent NumPy numerical ODE + 3D winding + covering-net cross-check for PC-90037.
Independently integrates i dU/dt = H(k,t) U via RK4 (never calling closed-form matrix exponentials),
verifies exact agreement with verify_proof.py, computes exact oriented-triangle texture degrees
and 3D lattice Rudner winding W[V], and verifies covering radius on finite delta-nets.
"""
import math
import numpy as np
import verify_proof as vp

SX = np.array([[0, 1], [1, 0]], dtype=complex)
SY = np.array([[0, -1j], [1j, 0]], dtype=complex)
SZ = np.array([[1, 0], [0, -1]], dtype=complex)
I2 = np.eye(2, dtype=complex)


def H_matrix(pair, x, y, t, which):
    n = vp.disk_texture(x, y, pair.ell, which)
    ndot = n[0] * SX + n[1] * SY + n[2] * SZ
    for (ts, te, h0, om) in pair.segments:
        if ts - 1e-15 <= t <= te + 1e-15:
            return h0 * I2 + om * ndot
    raise ValueError(f"t={t} outside [0, {pair.T}]")


def integrate_rk4(pair, x, y, t_end, which, n_per_seg=600):
    U = I2.copy()
    for (ts, te, h0, om) in pair.segments:
        if t_end <= ts + 1e-15:
            break
        t1 = min(t_end, te)
        if t1 <= ts + 1e-15:
            continue
        H = H_matrix(pair, x, y, 0.5 * (ts + t1), which)
        dt = (t1 - ts) / n_per_seg
        for _ in range(n_per_seg):
            k1 = -1j * (H @ U)
            k2 = -1j * (H @ (U + 0.5 * dt * k1))
            k3 = -1j * (H @ (U + 0.5 * dt * k2))
            k4 = -1j * (H @ (U + dt * k3))
            U = U + (dt / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
    return U


def spherical_triangle_area(a, b, c):
    """Exact oriented solid angle of spherical triangle (a, b, c) via van Oosterom-Strackee."""
    num = float(np.dot(a, np.cross(b, c)))
    den = 1.0 + float(np.dot(a, b) + np.dot(b, c) + np.dot(c, a))
    return 2.0 * math.atan2(num, den)


def exact_texture_degree(ell, which, N=120):
    # Support of non-constant texture lies strictly inside r <= 2*R = pi/ell <= pi
    Lbox = min(math.pi, math.pi / ell + 1e-6)
    xs = np.linspace(-Lbox, Lbox, N, endpoint=True)
    grid = np.zeros((N, N, 3))
    for i, x in enumerate(xs):
        for j, y in enumerate(xs):
            grid[i, j] = vp.disk_texture(x, y, ell, which)
    tot = 0.0
    for i in range(N - 1):
        for j in range(N - 1):
            a, b, c, d = grid[i, j], grid[i + 1, j], grid[i + 1, j + 1], grid[i, j + 1]
            tot += spherical_triangle_area(a, b, c) + spherical_triangle_area(a, c, d)
    return tot / (4.0 * math.pi)


def mat_log_unitary(M):
    vals, vecs = np.linalg.eig(M)
    return (vecs * np.log(vals)) @ vecs.conj().T


def direct_3d_winding(pair, which, Nk=30, Nt=28):
    # Integrate over [-Lbox, Lbox]^2 x [0, T] where Lbox = min(pi, pi/ell + 0.05),
    # since V(k, t) is k-independent (constant on boundary) for r >= pi/ell!
    Lbox = min(math.pi, math.pi / pair.ell + 0.05)
    xs = np.linspace(-Lbox, Lbox, Nk, endpoint=True)
    ts = np.linspace(0.0, pair.T, Nt, endpoint=False)
    V = np.zeros((Nk, Nk, Nt, 2, 2), dtype=complex)
    for ix, x in enumerate(xs):
        for iy, y in enumerate(xs):
            U_T = integrate_rk4(pair, x, y, pair.T, which, n_per_seg=16)
            vals, vecs = np.linalg.eig(U_T)
            angs = np.angle(vals)
            for it, t in enumerate(ts):
                U_t = integrate_rk4(pair, x, y, t, which, n_per_seg=16)
                exp_itK = (vecs * np.exp(-1j * (t / pair.T) * angs)) @ vecs.conj().T
                V[ix, iy, it] = U_t @ exp_itK
    total = 0.0
    for ix in range(Nk - 1):
        for iy in range(Nk - 1):
            for it in range(Nt):
                itp = (it + 1) % Nt
                V0h = V[ix, iy, it].conj().T
                Ax = mat_log_unitary(V0h @ V[ix + 1, iy, it])
                Ay = mat_log_unitary(V0h @ V[ix, iy + 1, it])
                At = mat_log_unitary(V0h @ V[ix, iy, itp])
                total += np.trace(At @ (Ax @ Ay - Ay @ Ax)).real
    return total / (8.0 * math.pi ** 2)


def main():
    print("=" * 78)
    print("PC-90037 INDEPENDENT RK4 ODE + 3D WINDING + COVERING-NET CROSS-CHECK")
    print("=" * 78)

    benchmarks = [
        vp.build_family2_pulsed("C1_sharp_time_noise_small_gamma", 4.0, 1.0, 4.0, math.pi/6.0, 1e-3, math.cos(math.pi/3.0)*math.cos(1e-3), 0.25*math.pi, 1.0),
        vp.build_family2_pulsed("C2_zero_noise_time_blind", 5.0, 1.0, 5.0, math.pi/5.0, 1e-4, 0.0, math.pi/3.0, 1.0),
        vp.build_family2_pulsed("C3_finite_delta_pulsed_3pi4", 6.0, 1.0, 6.0, 0.4, 0.1, math.cos(1.2)*math.cos(0.1), 0.75*math.pi, 1.0),
        vp.build_family3_concentrated_flatband("C4_sub_Omega_L_family3", 6.0, 1.0, 4.0, 0.4, 0.2, max(math.sin(0.75*math.pi), math.cos(0.8))*math.cos(0.2), 0.75*math.pi, 1.0),
        vp.build_family2_pulsed("C5_exact_corner_OmT_and_OmD", 1.5*math.pi, 1.0, 1.5*math.pi, 2.0/3.0, 1e-4, 0.0, 0.5*math.pi, 1.0),
        vp.build_family2_pulsed("C6_finite_delta_mom_blind", 10.0, 1.0, 20.0, 0.05, 0.4, 0.0, 0.5*math.pi, math.pi/(2.0*0.4)),
    ]

    print("\n[1] Direct RK4 ODE Integration vs Closed-Form Propagator:")
    max_ode_diff = 0.0
    for b in benchmarks:
        for (kx, ky) in [(0.0, 0.0), (0.3, -0.4), (0.9, 0.5), (-1.2, 2.0)]:
            for tj in b.schedule:
                U1_cf, U2_cf = vp.eval_propagator_pair(b, kx, ky, tj)
                U1_cf_np = np.array([[U1_cf[0], U1_cf[1]], [U1_cf[2], U1_cf[3]]])
                U2_cf_np = np.array([[U2_cf[0], U2_cf[1]], [U2_cf[2], U2_cf[3]]])
                U1_rk = integrate_rk4(b, kx, ky, tj, 1)
                U2_rk = integrate_rk4(b, kx, ky, tj, 2)
                max_ode_diff = max(
                    max_ode_diff,
                    float(np.linalg.norm(U1_cf_np - U1_rk, 2)),
                    float(np.linalg.norm(U2_cf_np - U2_rk, 2)),
                )
    assert max_ode_diff < 1e-10, f"RK4 mismatch: {max_ode_diff}"
    print(f"  PASS max ||U_RK4 - U_exact||_op across all 6 benchmarks = {max_ode_diff:.3e}")

    print("\n[2] Exact Spherical-Triangle Degree & Direct 3D Rudner Winding W[V]:")
    for idx in (0, 2, 3, 5):
        b = benchmarks[idx]
        d1 = exact_texture_degree(b.ell, 1, N=100)
        d2 = exact_texture_degree(b.ell, 2, N=100)
        w1 = direct_3d_winding(b, 1, Nk=28, Nt=24)
        w2 = direct_3d_winding(b, 2, Nk=28, Nt=24)
        assert abs(d1 - 0.0) < 1e-12 and abs(d2 - (-1.0)) < 1e-12
        assert abs(w1 - 0.0) < 0.03 and abs(w2 - 1.0) < 0.04
        print(f"  PASS {b.name:31s}: deg(n1)={d1:+.12f}, deg(n2)={d2:+.12f} | W_3D(V1)={w1:+.4f}, W_3D(V2)={w2:+.4f}")

    print("\n[3] Direct Covering-Radius Audit on Explicit Finite Nets G:")
    for b in (benchmarks[3], benchmarks[5]):
        G = np.array(vp.build_covering_net(b.delta, b.ell))
        xs = np.linspace(-math.pi, math.pi, 180, endpoint=False)
        X, Y = np.meshgrid(xs, xs, indexing="ij")
        pts = np.stack([X.ravel(), Y.ravel()], axis=1)
        max_min_d = 0.0
        for s in range(0, len(pts), 4000):
            p = pts[s:s+4000]
            dx = (p[:, None, 0] - G[None, :, 0] + math.pi) % (2*math.pi) - math.pi
            dy = (p[:, None, 1] - G[None, :, 1] + math.pi) % (2*math.pi) - math.pi
            dmin = np.sqrt(np.min(dx*dx + dy*dy, axis=1))
            max_min_d = max(max_min_d, float(dmin.max()))
        assert max_min_d <= b.delta + 1e-9, f"Covering violated: {max_min_d} > {b.delta}"
        print(f"  PASS {b.name:31s}: |G|={len(G):4d}, max_k dist(k, G) = {max_min_d:.6f} <= delta={b.delta:.6f}")

    print("\nALL INDEPENDENT CROSS-CHECKS PASSED!")


if __name__ == "__main__":
    main()
