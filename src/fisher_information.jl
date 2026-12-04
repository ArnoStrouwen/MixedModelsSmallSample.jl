using LinearAlgebra
using MixedModels

function _vcov_varpar(
    vd::VarianceDecomposition, m::MixedModel; fim::AbstractFIM=ObservedFIM()
)
    return inv(_compute_fim(fim, vd, m))
end

function _compute_fim(::ObservedFIM, vd, m)
    Φ = m.vcov
    X = m.X
    dVs = vd.dVs
    d2Vs = vd.d2Vs
    Vinv = vd.Vinv
    nparams = length(vd.θs)

    # REML vs ML differs in the information for θ.
    # Let P = V⁻¹ - V⁻¹X(X'V⁻¹X)⁻¹X'V⁻¹.
    # - REML: trace terms use P
    # - ML:   trace terms use V⁻¹ (no log|X'V⁻¹X| term)
    # The quadratic form part uses P in both cases (β is estimated by GLS).
    # Neither V⁻¹ nor P is formed: we only ever multiply by them.
    VinvX = Vinv * X
    Pmul(B) = Vinv * B - VinvX * (Φ * (VinvX' * B))
    Ptrace_mul(B) = m.optsum.REML ? Pmul(B) : Vinv * B

    # Trace terms: tr(Ptrace dVᵢ Ptrace dVⱼ) = tr(Tᵢ Tⱼ) with Tᵢ = Ptrace dVᵢ,
    # evaluated in O(n²) as tr(AB) = dot(Aᵀ, B)
    T = [Ptrace_mul(dV) for dV in dVs]
    Tt = [permutedims(Ti) for Ti in T]

    # Quadratic terms: r'V⁻¹ dVᵢ P dVⱼ V⁻¹r = aᵢ' P aⱼ with aᵢ = dVᵢ V⁻¹r
    r = m.y - X * m.β
    u = Vinv * r
    a = [dV * u for dV in dVs]
    Pa = [Pmul(ai) for ai in a]

    # All terms are symmetric in (i, j), so only the upper triangle is computed.
    FIM = Matrix{Float64}(undef, nparams, nparams)
    for j in 1:nparams, i in 1:j
        val = -1/2 * dot(Tt[i], T[j]) + dot(a[i], Pa[j])

        # Add second derivative terms for Observed FIM if available
        # Correction: + 1/2 tr(P_trace d2V) - 1/2 r' Vinv d2V Vinv r
        d2V = d2Vs[i, j]
        if !iszero(d2V)
            val += 1/2 * tr(Ptrace_mul(d2V)) - 1/2 * dot(u, d2V, u)
        end
        FIM[i, j] = FIM[j, i] = val
    end
    return FIM
end

function _compute_fim(::ExpectedFIM, vd, m)
    Φ = m.vcov
    dVs = vd.dVs
    Vinv = vd.Vinv
    P = vd.P
    Q = vd.Q
    nparams = length(vd.θs)

    m.optsum.REML || error(
        "ExpectedFIM is currently only supported for REML fits. " *
        "If you need ExpectedFIM for ML fits, please open an issue on GitHub.",
    )

    # tr(V⁻¹ dVᵢ V⁻¹ dVⱼ) = tr(Sᵢ Sⱼ) = dot(Sᵢᵀ, Sⱼ) with Sᵢ = V⁻¹ dVᵢ
    S = [Vinv * dV for dV in dVs]
    St = [permutedims(Si) for Si in S]

    FIM = Matrix{Float64}(undef, nparams, nparams)
    for j in 1:nparams, i in 1:j
        val =
            1/2 * dot(St[i], S[j]) - tr(Φ * Q[i, j]) +
            1/2 * tr(Φ * P[i] * Φ * P[j])
        FIM[i, j] = FIM[j, i] = val
    end

    return FIM
end

"""
    vcov_varpar(m::MixedModel; fim=ObservedFIM(), parameterization=Unstructured())

Compute `W = I(θ)^{-1}`, the asymptotic covariance of the fitted variance parameters.

The Fisher information `I(θ)` is computed using either [`ObservedFIM`](@ref) or [`ExpectedFIM`](@ref).
"""
function vcov_varpar(
    m::MixedModel;
    fim::AbstractFIM=ObservedFIM(),
    parameterization::AbstractParameterization=Unstructured(),
)
    isempty(m.sqrtwts) || error("Cannot compute for weighted models")
    # Always compute d2V for ObservedFIM to ensure correct Hessian
    include_d2V = fim isa ObservedFIM
    vd = VarianceDecomposition(m, m.X, parameterization; include_d2V)
    return _vcov_varpar(vd, m; fim)
end
