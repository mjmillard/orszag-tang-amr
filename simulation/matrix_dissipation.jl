# SPDX-License-Identifier: GPL-3.0-or-later
# Port of FLUXO src/equation/mhd/riemann.f90, subroutine
# EntropyStableDerigsFlux_VolFluxAndDissipMatrices:
# https://github.com/project-fluxo/fluxo/blob/c7e0cc9b7fd4569dcab67bbb6e5a25c0a84859f1/src/equation/mhd/riemann.f90#L1287-L1622
# (riemann.f90 is unchanged since FLUXO commit 344e6a1, 2021-11-03; the hybrid blend is line 1569.)
# Copyright (c) 2016-2017 Gregor Gassner, 2016-2021 Florian Hindenlang, 2016-2017 Andrew Winters,
# 2020-2021 Andrés Rueda; GPL-3.0-or-later. Modifications Copyright (c) 2026 Michael Millard.
# See NOTICE.md.
#
# Entropy-stable 9-wave matrix dissipation for 2D GLM-MHD (Trixi.jl 0.18.3 has
# `DissipationMatrixWintersEtal` only for Euler): -1/2 R |Lambda| T R^T [[w]], with R from
# Derigs et al. (2018) eqs. 4.63-4.69, T from Winters et al. (2017) eq. 4.15, and w Trixi's
# `cons2entropy` (same scaling as FLUXO, w5 = -rho/p). T > 0 and |lambda_k| >= 0 give
# [[w]] . D <= 0 for any pair of states.
#
# Deviations from FLUXO, both found by checking A R = R Lambda and R T R^T = du/dw numerically:
# the Alfven columns carry sgn(B_n), and alpha_f^2 + alpha_s^2 = 1 is kept at the triple umbilic
# point (see the inline comments).
#
# `hybrid = true` (FLUXO's default): |lambda_k| -> (1 - phi) |lambda_k| + phi lambda_max with
# phi = sqrt(|1 - r| / (1 + r)), r = p_R rho_R / (p_L rho_L), lambda_max = |v_n| + c_f of the mean
# state. lambda_max ignores c_h, so where c_h > c_f the GLM waves get less than |v_n +- c_h|;
# the blend is close to, but not exactly, local Lax-Friedrichs.
#
# References:
# - A. R. Winters, D. Derigs, G. J. Gassner, S. Walch, A uniquely defined entropy stable matrix
#   dissipation operator for high Mach number ideal MHD and compressible Euler simulations,
#   J. Comput. Phys. 332 (2017) 274-289. https://doi.org/10.1016/j.jcp.2016.12.006
# - D. Derigs, A. R. Winters, G. J. Gassner, S. Walch, M. Bohm, Ideal GLM-MHD: about the entropy
#   consistent nine-wave magnetic field divergence diminishing ideal magnetohydrodynamics
#   equations, J. Comput. Phys. 364 (2018) 420-467. https://doi.org/10.1016/j.jcp.2018.03.002

using LinearAlgebra: dot, norm
using Trixi: ln_mean, rotate_to_x, rotate_from_x, SMatrix

"""
    DissipationMatrixGLM(; hybrid = true)

Matrix dissipation for `IdealGlmMhdEquations2D`, used as
`FluxPlusDissipation(flux_derigs_etal, DissipationMatrixGLM())`. `hybrid = false` is the pure
9-wave operator (commented out in FLUXO).
"""
struct DissipationMatrixGLM
    hybrid::Bool
end
DissipationMatrixGLM(; hybrid = true) = DissipationMatrixGLM(hybrid)

Base.show(io::IO, d::DissipationMatrixGLM) = print(io, "DissipationMatrixGLM(hybrid = ", d.hybrid, ")")

@inline function (d::DissipationMatrixGLM)(u_ll, u_rr, orientation::Integer,
                                           equations::IdealGlmMhdEquations2D)
    n = orientation == 1 ? SVector(1.0, 0.0) : SVector(0.0, 1.0)
    return d(u_ll, u_rr, n, equations)
end

@inline function (d::DissipationMatrixGLM)(u_ll, u_rr, normal_direction::AbstractVector,
                                           equations::IdealGlmMhdEquations2D)
    norm_ = norm(normal_direction)
    n = normal_direction / norm_
    ul = rotate_to_x(u_ll, n, equations)
    ur = rotate_to_x(u_rr, n, equations)
    R, D = glm_eigensystem(ul, ur, d.hybrid, equations)
    dw = cons2entropy(ur, equations) - cons2entropy(ul, equations)
    diss_x = -0.5 * (R * (D .* (R' * dw)))
    return rotate_from_x(diss_x, n, equations) * norm_
end

"""
Scaled right eigenvectors `R` (columns: +f, +a, +s, +GLM, entropy, -GLM, -s, -a, -f) and the
diagonal `|Lambda| T` of the x-direction 9-wave GLM-MHD system at the mean state of `u_ll`, `u_rr`.
"""
@inline function glm_eigensystem(u_ll, u_rr, hybrid::Bool, equations::IdealGlmMhdEquations2D)
    (; gamma, c_h) = equations
    rho_ll, v1_ll, v2_ll, v3_ll, p_ll, B1_ll, B2_ll, B3_ll, psi_ll = cons2prim(u_ll, equations)
    rho_rr, v1_rr, v2_rr, v3_rr, p_rr, B1_rr, B2_rr, B3_rr, psi_rr = cons2prim(u_rr, equations)
    beta_ll = 0.5 * rho_ll / p_ll
    beta_rr = 0.5 * rho_rr / p_rr

    rho_ln = ln_mean(rho_ll, rho_rr)
    beta_ln = ln_mean(beta_ll, beta_rr)
    rho_avg = 0.5 * (rho_ll + rho_rr)
    beta_avg = 0.5 * (beta_ll + beta_rr)
    p_avg = rho_avg / (2 * beta_avg)
    p_ln = 0.5 * rho_ln / beta_ln
    v1 = 0.5 * (v1_ll + v1_rr)
    v2 = 0.5 * (v2_ll + v2_rr)
    v3 = 0.5 * (v3_ll + v3_rr)
    B1 = 0.5 * (B1_ll + B1_rr)
    B2 = 0.5 * (B2_ll + B2_rr)
    B3 = 0.5 * (B3_ll + B3_rr)
    psi = 0.5 * (psi_ll + psi_rr)
    v2_bar = v1_ll * v1_rr + v2_ll * v2_rr + v3_ll * v3_rr

    sqrt_rho_ln = sqrt(rho_ln)
    a = sqrt(gamma * p_avg / rho_ln)
    a_ln = sqrt(gamma * p_ln / rho_ln)
    a_beta = sqrt(0.5 * gamma / beta_avg)
    b1 = B1 / sqrt_rho_ln
    b2 = B2 / sqrt_rho_ln
    b3 = B3 / sqrt_rho_ln
    aabb = a^2 + b1^2 + b2^2 + b3^2

    ca = abs(b1)
    disc = sqrt(max(aabb^2 - 4 * a^2 * b1^2, 0.0))
    cf = sqrt(0.5 * (aabb + disc))
    cs = sqrt(0.5 * max(aabb - disc, 0.0))

    b_perp = sqrt(b2^2 + b3^2)
    if b_perp > 1e-14
        beta2 = b2 / b_perp
        beta3 = b3 / b_perp
    else
        b_perp = 0.0
        beta2 = beta3 = 1 / sqrt(2.0)
    end
    # R T R' = du/dw needs alpha_f^2 + alpha_s^2 = 1. At the triple umbilic point (c_f = c_s) the
    # ratio is 0/0; FLUXO sets both to 0, losing the identity, so take the a > |b1| limit instead.
    df = cf^2 - cs^2
    if df > 1e-12 * cf^2
        alpha_f2 = clamp((a^2 - cs^2) / df, 0.0, 1.0)
    else
        alpha_f2 = 1.0
    end
    alpha_f = sqrt(alpha_f2)
    alpha_s = sqrt(1 - alpha_f2)
    sgn_b1 = b1 >= 0 ? 1.0 : -1.0       # Fortran sign(1., x): +1 for x = 0

    vt = sgn_b1 * (v2 * beta2 + v3 * beta3)
    common_s = 0.5 * alpha_s * rho_ln * v2_bar - a_beta * alpha_f * rho_ln * b_perp +
               alpha_s * rho_ln * a_ln^2 / (gamma - 1)
    common_f = 0.5 * alpha_f * rho_ln * v2_bar + a_beta * alpha_s * rho_ln * b_perp +
               alpha_f * rho_ln * a_ln^2 / (gamma - 1)
    psi_s_plus = common_s + alpha_s * cs * rho_ln * v1 + alpha_f * cf * rho_ln * vt
    psi_s_minus = common_s - alpha_s * cs * rho_ln * v1 - alpha_f * cf * rho_ln * vt
    psi_f_plus = common_f + alpha_f * cf * rho_ln * v1 - alpha_s * cs * rho_ln * vt
    psi_f_minus = common_f - alpha_f * cf * rho_ln * v1 + alpha_s * cs * rho_ln * vt

    # Velocity/energy rows of the Alfven columns carry sgn(b1); without it (FLUXO) the +a and -a
    # eigenvectors swap for B_n < 0. Both share one T entry, so R T R' is unaffected.
    sr = sgn_b1 * sqrt(rho_avg)
    alfven_e = rho_ln * sr * (beta2 * v3 - beta3 * v2)
    z = 0.0
    # columns, written as rows of the transpose
    R = SMatrix{9, 9}(
        # + fast
        alpha_f * rho_ln, alpha_f * rho_ln * (v1 + cf),
        rho_ln * (alpha_f * v2 - alpha_s * cs * beta2 * sgn_b1),
        rho_ln * (alpha_f * v3 - alpha_s * cs * beta3 * sgn_b1),
        psi_f_plus, z, alpha_s * a_beta * beta2 * sqrt_rho_ln, alpha_s * a_beta * beta3 * sqrt_rho_ln, z,
        # + Alfven
        z, z, rho_ln * sr * beta3, -rho_ln * sr * beta2, -alfven_e, z, -rho_ln * beta3, rho_ln * beta2, z,
        # + slow
        alpha_s * rho_ln, alpha_s * rho_ln * (v1 + cs),
        rho_ln * (alpha_s * v2 + alpha_f * cf * beta2 * sgn_b1),
        rho_ln * (alpha_s * v3 + alpha_f * cf * beta3 * sgn_b1),
        psi_s_plus, z, -alpha_f * a_beta * beta2 * sqrt_rho_ln, -alpha_f * a_beta * beta3 * sqrt_rho_ln, z,
        # + GLM
        z, z, z, z, B1 + psi, 1.0, z, z, 1.0,
        # entropy
        1.0, v1, v2, v3, 0.5 * v2_bar, z, z, z, z,
        # - GLM
        z, z, z, z, B1 - psi, 1.0, z, z, -1.0,
        # - slow
        alpha_s * rho_ln, alpha_s * rho_ln * (v1 - cs),
        rho_ln * (alpha_s * v2 - alpha_f * cf * beta2 * sgn_b1),
        rho_ln * (alpha_s * v3 - alpha_f * cf * beta3 * sgn_b1),
        psi_s_minus, z, -alpha_f * a_beta * beta2 * sqrt_rho_ln, -alpha_f * a_beta * beta3 * sqrt_rho_ln, z,
        # - Alfven
        z, z, -rho_ln * sr * beta3, rho_ln * sr * beta2, alfven_e, z, -rho_ln * beta3, rho_ln * beta2, z,
        # - fast
        alpha_f * rho_ln, alpha_f * rho_ln * (v1 - cf),
        rho_ln * (alpha_f * v2 + alpha_s * cs * beta2 * sgn_b1),
        rho_ln * (alpha_f * v3 + alpha_s * cs * beta3 * sgn_b1),
        psi_f_minus, z, alpha_s * a_beta * beta2 * sqrt_rho_ln, alpha_s * a_beta * beta3 * sqrt_rho_ln, z)

    lam = SVector(v1 + cf, v1 + ca, v1 + cs, v1 + c_h, v1, v1 - c_h, v1 - cs, v1 - ca, v1 - cf)
    if hybrid
        r = p_rr * rho_rr / (p_ll * rho_ll)
        phi = sqrt(abs(1 - r) / (1 + r))
        lam_max = max(abs(v1 + cf), abs(v1 - cf))   # as FLUXO: no c_h
        abs_lam = (1 - phi) .* abs.(lam) .+ phi * lam_max
    else
        abs_lam = abs.(lam)
    end
    tf = 0.5 / (gamma * rho_ln)
    ta = 0.25 / (beta_avg * rho_ln^2)
    tg = 0.25 / beta_avg
    te = rho_ln * (gamma - 1) / gamma
    T = SVector(tf, ta, tf, tg, te, tg, tf, ta, tf)
    return R, abs_lam .* T
end
