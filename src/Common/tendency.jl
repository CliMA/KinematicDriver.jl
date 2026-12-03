"""
   Different components of the ODE `rhs!` function,
   depending on the moisture and precipitation types.
"""
# some aliases to improve readability
const Lf = TD.latent_heat_fusion
const q_vap = TD.vapor_specific_humidity

# Helper function to compute the limit of the tendency in the traingle limiter.
# The limit is defined as the available amount / n times model time step.
function limit(q, dt, n::Int = 1)
    FT = eltype(q)
    return max(FT(0), q) / float(dt) / n
end

# helper function to safely get q from state ρq
function q_(ρq::FT, ρ::FT) where {FT}
    return max(FT(0), ρq / ρ)
end

# helper function to evaluate a 1-moment process of CloudMicrophysics, which reads the state
# from named tuples, with the process option passed as a type so that it can be broadcast
@inline function process_1M(process, ::Type{O}, mp, tps, q_tot, q_liq, q_ice, q_rai, q_sno, ρ, T) where {O}
    micro = (; q_tot, q_lcl = q_liq, q_icl = q_ice, q_rai, q_sno)
    # KinematicDriver evaluates the processes without a dependence on vertical velocity
    thermo = (; ρ, T, w = zero(T))
    return process(O(), mp, tps, micro, thermo)
end

"""
    Zero out previous timestep tendencies
"""
@inline function zero_tendencies!(dY)
    @. dY = zero(dY)
end

"""
     Precompute the auxiliary values
"""
@inline function precompute_aux_thermo!(ms::AbstractMoistureStyle, ps::AbstractPrecipitationStyle, Y, aux)
    error("precompute_aux not implemented for the given $(typeof(ms).name.name) and $(typeof(ps).name.name)")
end
@inline function precompute_aux_thermo!(::EquilibriumMoisture, ::Union{NoPrecipitation, Precipitation0M}, Y, aux)

    (; thermo_params) = aux
    (; ρ, ρ_dry, p, T, θ_dry, θ_liq_ice) = aux.thermo_variables
    (; q_tot, q_liq, q_ice) = aux.microph_variables

    @. ρ = ρ_dry + Y.ρq_tot
    @. q_tot = q_(Y.ρq_tot, ρ)
    @. p = TD.air_pressure(thermo_params, T, ρ, q_tot)

    @. q_liq = first(TD.condensate_partition(thermo_params, T, ρ, q_tot))
    @. q_ice = last(TD.condensate_partition(thermo_params, T, ρ, q_tot))

    @. θ_dry = TD.potential_temperature(thermo_params, T, ρ_dry)
    @. θ_liq_ice = TD.liquid_ice_pottemp(
        thermo_params, T, ρ, q_tot,
        first(TD.condensate_partition(thermo_params, T, ρ, q_tot)),
        last(TD.condensate_partition(thermo_params, T, ρ, q_tot)),
    )
end
@inline function precompute_aux_thermo!(::EquilibriumMoisture, ::Union{Precipitation1M, Precipitation2M}, Y, aux)

    (; thermo_params) = aux
    (; ρ, ρ_dry, p, T, θ_dry, θ_liq_ice) = aux.thermo_variables
    (; q_tot, q_liq, q_ice) = aux.microph_variables

    @. ρ = ρ_dry + Y.ρq_tot
    @. q_tot = q_(Y.ρq_tot, ρ)
    @. p = TD.air_pressure(thermo_params, T, ρ, q_tot)

    @. q_liq = first(TD.condensate_partition(thermo_params, T, ρ, q_tot)) - q_(Y.ρq_rai, ρ)
    @. q_ice = last(TD.condensate_partition(thermo_params, T, ρ, q_tot)) - q_(Y.ρq_sno, ρ)

    @. θ_dry = TD.potential_temperature(thermo_params, T, ρ_dry)
    @. θ_liq_ice = TD.liquid_ice_pottemp(
        thermo_params, T, ρ, q_tot,
        first(TD.condensate_partition(thermo_params, T, ρ, q_tot)),
        last(TD.condensate_partition(thermo_params, T, ρ, q_tot)),
    )
end
@inline function precompute_aux_thermo!(::MoistureP3, ::PrecipitationP3, Y, aux)

    FT = eltype(Y.ρq_liq)

    (; thermo_params) = aux
    (; ρ, ρ_dry, p, T, θ_dry, θ_liq_ice) = aux.thermo_variables
    (; ρq_liq, ρq_ice, ρq_rim, ρq_liqonice, ρq_vap, ρq_rai, q_tot, q_liq, q_ice, q_rim, q_liqonice, q_vap, q_rai) =
        aux.microph_variables

    @. ρ = ρ_dry + Y.ρq_tot
    @. ρq_rim = Y.ρq_rim
    @. ρq_ice = Y.ρq_ice
    @. ρq_liqonice = Y.ρq_liqonice
    @. ρq_liq = Y.ρq_liq
    @. ρq_rai = Y.ρq_rai
    @. ρq_vap = Y.ρq_vap

    @. q_liq = q_(Y.ρq_liq, ρ)
    @. q_ice = q_(Y.ρq_ice, ρ)
    @. q_rim = q_(Y.ρq_rim, ρ)
    @. q_liqonice = q_(Y.ρq_liqonice, ρ)
    @. q_vap = q_(Y.ρq_vap, ρ)
    @. q_rai = q_(Y.ρq_rai, ρ)
    @. q_tot = q_liq + q_ice + q_rai + q_vap

    @. p = TD.air_pressure(thermo_params, T, ρ, q_tot, q_liq + q_rai, q_ice)
    @. θ_dry = TD.potential_temperature(thermo_params, T, ρ_dry)
    @. θ_liq_ice = TD.liquid_ice_pottemp(thermo_params, T, ρ, q_tot, q_liq + q_rai, q_ice)

end
@inline function precompute_aux_thermo!(::NonEquilibriumMoisture, ::Union{NoPrecipitation, Precipitation0M}, Y, aux)

    (; thermo_params) = aux
    (; ρ, ρ_dry, p, T, θ_dry, θ_liq_ice) = aux.thermo_variables
    (; q_tot, q_liq, q_ice) = aux.microph_variables

    @. ρ = ρ_dry + Y.ρq_tot

    @. q_tot = q_(Y.ρq_tot, ρ)
    @. q_liq = q_(Y.ρq_liq, ρ)
    @. q_ice = q_(Y.ρq_ice, ρ)

    @. p = TD.air_pressure(thermo_params, T, ρ, q_tot, q_liq, q_ice)
    @. θ_dry = TD.potential_temperature(thermo_params, T, ρ_dry)
    @. θ_liq_ice = TD.liquid_ice_pottemp(thermo_params, T, ρ, q_tot, q_liq, q_ice)
end
@inline function precompute_aux_thermo!(::NonEquilibriumMoisture, ::Union{Precipitation1M, Precipitation2M}, Y, aux)

    (; thermo_params) = aux
    (; ρ, ρ_dry, p, T, θ_dry, θ_liq_ice) = aux.thermo_variables
    (; q_tot, q_liq, q_ice) = aux.microph_variables

    @. ρ = ρ_dry + Y.ρq_tot

    @. q_tot = q_(Y.ρq_tot, ρ)
    @. q_liq = q_(Y.ρq_liq, ρ)
    @. q_ice = q_(Y.ρq_ice, ρ)

    @. p = TD.air_pressure(thermo_params, T, ρ, q_tot, q_liq + q_(Y.ρq_rai, ρ), q_ice + q_(Y.ρq_sno, ρ))
    @. θ_dry = TD.potential_temperature(thermo_params, T, ρ_dry)
    @. θ_liq_ice = TD.liquid_ice_pottemp(thermo_params, T, ρ, q_tot, q_liq + q_(Y.ρq_rai, ρ), q_ice + q_(Y.ρq_sno, ρ))
end
function separate_liq_rai(FT, moments, pdists, cloudy_params, ρd)
    tmp = CL.ParticleDistributions.get_standard_N_q(pdists, cloudy_params.size_threshold / cloudy_params.norms[2])
    moments_like = ntuple(length(moments)) do k
        if k == 1
            max(tmp.N_liq * cloudy_params.mom_norms[1], FT(0))
        elseif k == 2
            max(tmp.N_rai * cloudy_params.mom_norms[1], FT(0))
        elseif k == 3
            max(tmp.M_liq / ρd * cloudy_params.mom_norms[2], FT(0))
        elseif k == 4
            max(tmp.M_rai / ρd * cloudy_params.mom_norms[2], FT(0))
        else
            FT(0)
        end
    end
    return moments_like
end
@inline function precompute_aux_thermo!(::CloudyMoisture, ::CloudyPrecip, Y, aux)

    FT = eltype(Y.ρq_vap)

    (; thermo_params, cloudy_params) = aux
    (; ρ, ρ_dry, p, T, θ_dry, θ_liq_ice) = aux.thermo_variables
    (; moments, pdists, q_rai, N_rai, N_liq, q_tot, q_liq, q_ice) = aux.microph_variables
    (; tmp_cloudy) = aux.scratch

    @. moments = Y.moments
    @. pdists = get_updated_pdists(moments, pdists, cloudy_params)

    @. tmp_cloudy = separate_liq_rai(FT, Y.moments, pdists, cloudy_params, ρ_dry)
    @. ρ = ρ_dry * (1 + tmp_cloudy.:3 + tmp_cloudy.:4) + Y.ρq_vap
    @. N_liq = tmp_cloudy.:1
    @. N_rai = tmp_cloudy.:2
    @. q_liq = tmp_cloudy.:3 * ρ_dry / ρ
    @. q_rai = tmp_cloudy.:4 * ρ_dry / ρ
    @. q_ice = FT(0)
    @. q_tot = q_(Y.ρq_vap, ρ) + q_liq + q_rai + q_ice

    @. p = TD.air_pressure(thermo_params, T, ρ, q_tot, q_liq + q_rai, q_ice)
    @. θ_liq_ice = TD.liquid_ice_pottemp(thermo_params, T, ρ, q_tot, q_liq + q_rai, q_ice)
    @. θ_dry = TD.potential_temperature(thermo_params, T, ρ_dry)
end

@inline function precompute_aux_precip!(::Union{NoPrecipitation, Precipitation0M}, Y, aux) end
@inline function precompute_aux_precip!(ps::Precipitation1M, Y, aux)

    FT = eltype(Y.ρq_rai)

    (; ρ) = aux.thermo_variables
    (; q_rai, q_sno) = aux.microph_variables
    (; term_vel_rai, term_vel_sno) = aux.velocities

    @. q_rai = q_(Y.ρq_rai, ρ)
    @. q_sno = q_(Y.ρq_sno, ρ)

    @. term_vel_rai = CM1.terminal_velocity(ps.mp.precip.rain, ps.sedimentation.rain, ρ, q_rai)
    @. term_vel_sno = CM1.terminal_velocity(ps.mp.precip.snow, ps.sedimentation.snow, ρ, q_sno)
end
@inline function precompute_aux_precip!(ps::Precipitation2M, Y, aux)

    FT = eltype(Y.ρq_rai)
    sb2006 = ps.rain_formation
    vel_scheme = ps.sedimentation
    (; ρ) = aux.thermo_variables
    (; q_rai, q_sno, N_rai, N_liq) = aux.microph_variables
    (; term_vel_rai, term_vel_N_rai) = aux.velocities

    @. q_rai = q_(Y.ρq_rai, ρ)
    @. q_sno = q_(Y.ρq_sno, ρ)
    @. N_rai = max(FT(0), Y.N_rai)
    @. N_liq = max(FT(0), Y.N_liq)

    @. term_vel_N_rai = getindex(CM2.rain_terminal_velocity(sb2006, vel_scheme, q_rai, ρ, N_rai), 1)
    @. term_vel_rai = getindex(CM2.rain_terminal_velocity(sb2006, vel_scheme, q_rai, ρ, N_rai), 2)
end
@inline function precompute_aux_precip!(ps::PrecipitationP3, Y, aux)

    # update state variables
    FT = eltype(Y.ρq_rai)
    (; ρ, ρ_dry) = aux.thermo_variables
    (; ρq_ice, ρq_rim, N_ice, ρq_liqonice, B_rim) = aux.microph_variables
    @. ρq_ice = Y.ρq_ice
    @. ρq_rim = Y.ρq_rim
    @. ρq_liqonice = Y.ρq_liqonice
    @. N_ice = max(FT(0), Y.N_ice)
    @. B_rim = max(FT(0), Y.B_rim)

    # compute predicted quantities
    ρ_r = aux.scratch.tmp
    F_rim = aux.scratch.tmp2
    F_liq = aux.scratch.tmp3
    # prohibit ρ_r < 0
    @. ρ_r = ifelse(B_rim < eps(FT), eps(FT), max(FT(0), ρq_rim / B_rim))
    # keep F_r in range [0, 1)
    @. F_rim =
        ifelse((ρq_ice - ρq_liqonice) < eps(FT), FT(0), min(max(FT(0), ρq_rim / (ρq_ice - ρq_liqonice)), 1 - eps(FT)))
    # prohibit F_liq < 0
    @. F_liq = ifelse(Y.ρq_ice < eps(FT), FT(0), Y.ρq_liqonice / Y.ρq_ice)

    p3 = ps.p3_params
    Chen2022 = ps.Chen2022

    (; term_vel_ice, term_vel_N_ice, term_vel_rai, term_vel_N_rai) = aux.velocities
    use_aspect_ratio = true
    @. term_vel_N_ice =
        getindex(CMP3.ice_terminal_velocity(p3, Chen2022, ρq_ice, N_ice, ρ_r, F_rim, F_liq, ρ_dry, use_aspect_ratio), 1)
    @. term_vel_ice =
        getindex(CMP3.ice_terminal_velocity(p3, Chen2022, ρq_ice, N_ice, ρ_r, F_rim, F_liq, ρ_dry, use_aspect_ratio), 2)

    # adding 2M rain below:

    sb2006 = ps.sb2006

    (; q_rai, q_liq, N_rai, N_liq) = aux.microph_variables
    (; term_vel_rai, term_vel_N_rai) = aux.velocities

    @. q_rai = q_(Y.ρq_rai, ρ)
    @. q_liq = q_(Y.ρq_liq, ρ)
    @. N_rai = max(FT(0), Y.N_rai)
    @. N_liq = max(FT(0), Y.N_liq)

    @. term_vel_N_rai = getindex(CM2.rain_terminal_velocity(sb2006, Chen2022.rain, q_rai, ρ, N_rai), 1)
    @. term_vel_rai = getindex(CM2.rain_terminal_velocity(sb2006, Chen2022.rain, q_rai, ρ, N_rai), 2)

end
function get_dists_moments(moments, NProgMoms::NTuple{ND, Int}) where {ND}
    FT = eltype(moments)
    return ntuple(ND) do i
        ntuple(3) do j
            ind = i == 1 ? 0 : sum(NProgMoms[1:(i - 1)])
            if j <= NProgMoms[i]
                moments[ind + j]
            else
                FT(0)
            end
        end
    end
end
@inline function get_updated_pdists(moments, old_pdists, cloudy_params)
    mom_normed = moments ./ cloudy_params.mom_norms
    mom_i = get_dists_moments(mom_normed, cloudy_params.NProgMoms)
    ntuple(length(old_pdists)) do i
        if old_pdists[i] isa CL.ParticleDistributions.GammaPrimitiveParticleDistribution
            CL.ParticleDistributions.update_dist_from_moments(
                old_pdists[i],
                mom_i[i],
                param_range = (; :k => (1.0, 10.0)),
            )
        elseif old_pdists[i] isa CL.ParticleDistributions.LognormalPrimitiveParticleDistribution
            CL.ParticleDistributions.update_dist_from_moments(old_pdists[i], mom_i[i])
        else # Exponential or monodisperse
            CL.ParticleDistributions.update_dist_from_moments(old_pdists[i], mom_i[i][1:2])
        end
    end
end
@inline function get_weighted_vt(moments, pdists, cloudy_params)
    FT = eltype(pdists[1])
    sed_flux = CL.Sedimentation.get_sedimentation_flux(pdists, cloudy_params.vel)
    weighted_vt = ntuple(length(moments)) do i
        ifelse(moments[i] > FT(0), -1 * sed_flux[i] * cloudy_params.mom_norms[i] / moments[i], FT(0))
    end
    return weighted_vt
end
@inline function precompute_aux_precip!(ps::CloudyPrecip, Y, aux)
    (; weighted_vt) = aux.velocities
    (; cloudy_params) = aux
    (; moments, pdists) = aux.microph_variables

    @. weighted_vt = get_weighted_vt(moments, pdists, cloudy_params)
end

@inline function precompute_aux_moisture_sources!(ms::AbstractMoistureStyle, ps::AbstractPrecipitationStyle, aux)
    error("precompute_aux not implemented for the given $(typeof(ms).name.name) and $(typeof(ps).name.name)")
end
@inline function precompute_aux_moisture_sources!(
    ne::NonEquilibriumMoisture,
    ::Union{NoPrecipitation, Precipitation0M},
    aux,
)

    (; thermo_params) = aux
    (; ρ, T) = aux.thermo_variables
    (; q_tot, q_liq, q_ice) = aux.microph_variables

    S_q_liq = aux.scratch.tmp
    S_q_ice = aux.scratch.tmp2

    # helper type and wrapper to populate the tuple with sources
    S_eltype = eltype(aux.cloud_sources)
    to_sources(args...) = S_eltype(tuple(args...))

    @. S_q_liq = (first(TD.condensate_partition(thermo_params, T, ρ, q_tot)) - q_liq) / ne.τ_relax_liq
    @. S_q_ice = (last(TD.condensate_partition(thermo_params, T, ρ, q_tot)) - q_ice) / ne.τ_relax_ice

    @. aux.cloud_sources = to_sources(S_q_liq, S_q_ice)
end
@inline function precompute_aux_moisture_sources!(
    ne::NonEquilibriumMoisture,
    ps::Union{Precipitation1M, Precipitation2M},
    aux,
)

    (; thermo_params) = aux
    (; ρ, T) = aux.thermo_variables
    (; q_tot, q_liq, q_ice, q_rai, q_sno) = aux.microph_variables

    S_q_liq = aux.scratch.tmp
    S_q_ice = aux.scratch.tmp2

    # helper type and wrapper to populate the tuple with sources
    S_eltype = eltype(aux.cloud_sources)
    to_sources(args...) = S_eltype(tuple(args...))

    @. S_q_liq = (first(TD.condensate_partition(thermo_params, T, ρ, q_tot)) - q_rai - q_liq) / ne.τ_relax_liq
    if ps isa Precipitation2M
        # Only allow mass production if there is sufficient number of liquid particles
        (; N_liq, N_aer) = aux.microph_variables
        FT = eltype(N_liq)
        ratio_threshold = FT(1e-6)  # TODO: arbitrary threshold, revisit later
        @. S_q_liq = ifelse(N_liq / N_aer > ratio_threshold, S_q_liq, FT(0))
    end
    @. S_q_ice = (last(TD.condensate_partition(thermo_params, T, ρ, q_tot)) - q_sno - q_ice) / ne.τ_relax_ice

    @. aux.cloud_sources = to_sources(S_q_liq, S_q_ice)
end

@inline function precompute_aux_precip_sources!(ps::AbstractPrecipitationStyle, aux)
    error("precompute_aux not implemented for a given $ps")
end
@inline function precompute_aux_precip_sources!(::NoPrecipitation, aux) end
@inline function precompute_aux_precip_sources!(ps::Precipitation0M, aux)

    (; thermo_params) = aux
    (; dt) = aux.TS
    (; T, ρ) = aux.thermo_variables
    (; q_tot, q_liq, q_ice) = aux.microph_variables

    S_qt = aux.scratch.tmp
    λ = aux.scratch.tmp2

    @. λ = TD.liquid_fraction(thermo_params, T, q_liq, q_ice)

    @. S_qt =
        -triangle_inequality_limiter(
            -CM0.remove_precipitation(ps.params, q_liq, q_ice, TD.q_vap_saturation(thermo_params, T, ρ)),
            limit(q_liq + q_ice, dt),
        )

    S_eltype = eltype(aux.precip_sources)
    to_sources(args...) = S_eltype(tuple(args...))

    @. aux.precip_sources = to_sources(S_qt, S_qt * λ, S_qt * (1 - λ))
end
@inline function precompute_aux_precip_sources!(ps::Precipitation1M, aux)

    (; dt) = aux.TS
    (; thermo_params, common_params) = aux
    FT = eltype(thermo_params)
    (; ρ, T) = aux.thermo_variables
    (; q_tot, q_liq, q_ice, q_rai, q_sno) = aux.microph_variables
    (; mp) = ps
    state = (q_tot, q_liq, q_ice, q_rai, q_sno, ρ, T)

    S = aux.scratch.tmp
    α = aux.scratch.tmp2

    T_fr::FT = TD.Parameters.T_freeze(thermo_params)
    c_vl::FT = TD.Parameters.cv_l(thermo_params)

    # helper type and wrapper to populate the tuple with sources
    S_eltype = eltype(aux.precip_sources)
    to_sources(args...) = S_eltype(tuple(args...))

    # zero out the aux sources
    @. aux.precip_sources = to_sources(0, 0, 0, 0, 0)
    #TODO - figure out a better way to split between equil and non-equil sources
    if Bool(common_params.precip_sources)
        rf = ps.rain_formation
        # autoconversion of liquid to rain
        if rf isa CMP.Kessler1M
            @. S =
                -triangle_inequality_limiter(
                    process_1M(CM1.conv_q_lcl_to_q_rai, CMP.Kessler1M, mp, thermo_params, state...),
                    limit(q_liq, dt),
                )
        elseif rf isa CMP.VarTimescaleAcnv
            # variable timescale autoconversion of Azimi et al. (2023) with the prescribed droplet number
            τ_acnv = rf.τ * (common_params.prescribed_Nd / 1e8)^rf.α
            @. S = -triangle_inequality_limiter(max(0, q_liq) / τ_acnv, limit(q_liq, dt))
        elseif rf isa Union{CMP.LD2004, CMP.KK2000, CMP.B1994, CMP.TC1980}
            @. S =
                -triangle_inequality_limiter(
                    CM2.conv_q_lcl_to_q_rai(rf, q_liq, ρ, common_params.prescribed_Nd),
                    limit(q_liq, dt),
                )
        else
            error("Unrecognized rain formation scheme")
        end
        @. aux.precip_sources += to_sources(0, S, 0, -S, 0)

        # autoconversion of ice to snow
        @. S =
            -triangle_inequality_limiter(
                process_1M(CM1.conv_q_icl_to_q_sno, CMP.WithSupersaturation, mp, thermo_params, state...),
                limit(q_ice, dt),
            )
        @. aux.precip_sources += to_sources(0, 0, S, 0, -S)

        # accretion cloud water + rain
        if rf isa Union{CMP.Kessler1M, CMP.LD2004, CMP.VarTimescaleAcnv}
            @. S = triangle_inequality_limiter(
                process_1M(CM1.accretion, CMP.CloudLiquidRainAccretion, mp, thermo_params, state...),
                limit(q_liq, dt),
            )
        elseif rf isa Union{CMP.KK2000, CMP.B1994}
            @. S = triangle_inequality_limiter(CM2.accretion(rf, q_liq, q_rai, ρ), limit(q_liq, dt))
        elseif rf isa CMP.TC1980
            @. S = triangle_inequality_limiter(CM2.accretion(rf, q_liq, q_rai), limit(q_liq, dt))
        else
            error("Unrecognized rain formation scheme")
        end
        @. aux.precip_sources += to_sources(0, -S, 0, S, 0)

        # accretion cloud ice + snow
        @. S = triangle_inequality_limiter(
            process_1M(CM1.accretion, CMP.CloudIceSnowAccretion, mp, thermo_params, state...),
            limit(q_ice, dt),
        )
        @. aux.precip_sources += to_sources(0, 0, -S, 0, S)

        # sink of cloud water via accretion cloud water + snow
        @. S =
            -triangle_inequality_limiter(
                process_1M(CM1.accretion, CMP.CloudLiquidSnowAccretion, mp, thermo_params, state...).S_accr,
                limit(q_liq, dt),
            )
        @. α = c_vl / Lf(thermo_params, T) * (T - T_fr)
        @. aux.precip_sources += ifelse(T < T_fr, to_sources(0, S, 0, 0, -S), to_sources(0, S, 0, -S * (1 + α), S * α))

        # sink of cloud ice via accretion cloud ice - rain
        @. S =
            -triangle_inequality_limiter(
                process_1M(CM1.accretion, CMP.CloudIceRainAccretion, mp, thermo_params, state...),
                limit(q_ice, dt),
            )
        @. aux.precip_sources += to_sources(0, 0, S, 0, -S)

        # sink of rain via accretion cloud ice - rain
        @. S =
            -triangle_inequality_limiter(
                process_1M(CM1.accretion_rain_sink, CMP.CloudIceRainAccretion, mp, thermo_params, state...),
                limit(q_rai, dt),
            )
        @. aux.precip_sources += to_sources(0, 0, 0, S, -S)

        # accretion rain - snow, collected by snow below freezing and by rain above freezing
        (; rain, snow) = mp.precip
        vel = mp.terminal_velocity
        (; e, coeff_disp) = mp.process_params.rain_snow_accretion
        @. S = ifelse(
            T < T_fr,
            triangle_inequality_limiter(
                CM1.accretion_snow_rain(snow, rain, vel.snow, vel.rain, e, coeff_disp, q_sno, q_rai, ρ),
                limit(q_rai, dt),
            ),
            -triangle_inequality_limiter(
                CM1.accretion_snow_rain(rain, snow, vel.rain, vel.snow, e, coeff_disp, q_rai, q_sno, ρ),
                limit(q_sno, dt),
            ),
        )
        @. aux.precip_sources += to_sources(0, 0, 0, -S, S)
    end

    if Bool(common_params.precip_sinks)
        # evaporation
        @. S =
            -triangle_inequality_limiter(
                -process_1M(CM1.conv_q_rai_to_q_vap, CMP.RainEvaporation, mp, thermo_params, state...),
                limit(q_rai, dt),
            )
        @. aux.precip_sources += to_sources(0, 0, 0, S, 0)

        # melting
        @. S =
            -triangle_inequality_limiter(
                process_1M(CM1.conv_q_sno_to_q_rai, CMP.SnowMelt, mp, thermo_params, state...),
                limit(q_sno, dt),
            )
        @. aux.precip_sources += to_sources(0, 0, 0, -S, S)

        # deposition, sublimation
        @. S = process_1M(CM1.conv_q_sno_to_q_vap, CMP.DepositionAndSublimation, mp, thermo_params, state...)
        @. S = ifelse(
            S > 0,
            triangle_inequality_limiter(S, limit(q_vap(q_tot, q_liq, q_ice), dt)),
            -triangle_inequality_limiter(-S, limit(q_sno, dt)),
        )
        @. aux.precip_sources += to_sources(0, 0, 0, 0, S)
    end
end
@inline function precompute_aux_precip_sources!(ps::Precipitation2M, aux)

    sb2006 = ps.rain_formation
    (; dt) = aux.TS
    (; thermo_params, common_params, air_params) = aux
    (; ρ, T) = aux.thermo_variables
    (; q_tot, q_liq, q_ice, q_rai, q_sno, N_liq, N_rai, N_aer) = aux.microph_variables
    (; acnv, pdf_c, pdf_r, self, brek, numadj) = sb2006
    S₁ = aux.scratch.tmp
    S₂ = aux.scratch.tmp2
    S₃ = aux.scratch.tmp3

    # helper function to limit the tendency to the limit of the variable over the time step
    triangle(S_x, x) = triangle_inequality_limiter(S_x, limit(x, dt))

    # zero out the aux sources
    @. aux.precip_sources = CC.RecursiveApply.rzero(aux.precip_sources)
    #tot, liq, rai, Na, Nl, Nr
    if Bool(common_params.precip_sources)
        # autoconversion liquid to rain (mass)
        @. S₁ = triangle(CM2.autoconversion(acnv, pdf_c, q_liq, q_rai, ρ, N_liq).dq_rai_dt, q_liq)
        @. aux.precip_sources.q_liq += -S₁
        @. aux.precip_sources.q_rai += S₁

        # autoconversion liquid to rain (number)
        @. S₂ = triangle(CM2.autoconversion(acnv, pdf_c, q_liq, q_rai, ρ, N_liq).dN_rai_dt, N_liq / 2)
        @. aux.precip_sources.N_liq += -2S₂
        @. aux.precip_sources.N_rai += S₂

        # liquid self_collection
        @. S₁ = -triangle(-CM2.cloud_liquid_self_collection(acnv, pdf_c, q_liq, ρ, -2S₂), N_liq)
        @. aux.precip_sources.N_liq += S₁
        # rain self_collection
        @. S₁ = -triangle(-CM2.rain_self_collection(pdf_r, self, q_rai, ρ, N_rai), N_rai)
        @. aux.precip_sources.N_rai += S₁

        # rain breakup
        @. S₁ = triangle(CM2.rain_breakup(pdf_r, brek, q_rai, ρ, N_rai, S₁), N_rai)
        @. aux.precip_sources.N_rai += S₁

        # accretion cloud water + rain
        @. S₁ = triangle(CM2.accretion(sb2006, q_liq, q_rai, ρ, N_liq).dq_rai_dt, q_liq)
        @. S₂ = -triangle(-CM2.accretion(sb2006, q_liq, q_rai, ρ, N_liq).dN_lcl_dt, N_liq)
        @. aux.precip_sources.q_liq += -S₁
        @. aux.precip_sources.q_rai += S₁
        @. aux.precip_sources.N_liq += S₂

        # cloud liquid number adjustment for mass limits (number increase S₁ and decrease S₂)
        liq_mass_limits = Ref((; x_min = pdf_c.xc_min, x_max = pdf_c.xc_max, numadj.τ))
        @. S₃ = ρ * CM2.number_tendency_from_mass_limits(liq_mass_limits, q_liq, N_liq / ρ)
        @. S₁ = triangle(max(S₃, 0), N_aer)
        @. S₂ = -triangle(-min(S₃, 0), N_liq)
        @. aux.precip_sources.N_aer += -1 * !common_params.open_system_activation * (S₁ + S₂)
        @. aux.precip_sources.N_liq += S₁ + S₂

        # rain number adjustment for mass limits (number increase S₁ and decrease S₂)
        rai_mass_limits = Ref((; x_min = pdf_r.xr_min, x_max = pdf_r.xr_max, numadj.τ))
        @. S₃ = ρ * CM2.number_tendency_from_mass_limits(rai_mass_limits, q_rai, N_rai / ρ)
        @. S₁ = triangle(max(S₃, 0), N_aer)
        @. S₂ = -triangle(-min(S₃, 0), N_rai)
        @. aux.precip_sources.N_aer += -1 * !common_params.open_system_activation * (S₁ + S₂)
        @. aux.precip_sources.N_rai += S₁ + S₂
    end

    if Bool(common_params.precip_sinks)
        # evaporation
        args = (sb2006, air_params, thermo_params, q_tot, q_liq, q_ice, q_rai, q_sno, ρ, N_rai, T)
        @. S₁ = -triangle(-CM2.rain_evaporation(args...).∂ₜρn_rai, N_rai)
        @. S₂ = -triangle(-CM2.rain_evaporation(args...).∂ₜq_rai, q_rai)
        @. aux.precip_sources.q_rai += S₂
        @. aux.precip_sources.N_rai += S₁
    end
end

@inline function precompute_aux_precip_sources!(ps::PrecipitationP3, aux)
    # TODO [P3]
    return nothing
end

# helper function for precomputing aux sources for cloudy
@inline function get_coal_sources(cloudy_params, moments, pdists, dt)

    dY_coal_tmp = CL.Coalescence.get_coal_ints(CL.EquationTypes.AnalyticalCoalStyle(), pdists, cloudy_params.coal_data)
    S_coal = ntuple(length(moments)) do j
        ifelse(
            dY_coal_tmp[j] >= 0,
            dY_coal_tmp[j] * cloudy_params.mom_norms[j],
            max(dY_coal_tmp[j] * cloudy_params.mom_norms[j], -moments[j] / dt),
        )
    end

    return S_coal
end
@inline function get_cond_evap_sources(
    thermo_params,
    air_params,
    cloudy_params,
    q_tot,
    q_liq,
    moments,
    pdists,
    T,
    ρ,
    dt,
)
    FT = eltype(pdists[1])

    ξ = CM.Common.G_func_liquid(air_params, thermo_params, T)
    ξ_normed = ξ / cloudy_params.norms[2]^(2 / 3)
    s = TD.supersaturation(thermo_params, q_tot - q_liq, ρ, T, TD.Liquid())
    dY_ce_tmp = CL.Condensation.get_cond_evap(pdists, s, ξ_normed) .* cloudy_params.mom_norms
    S_cond_evap = ntuple(length(moments)) do j
        if (j == cloudy_params.NProgMoms[1] + 1 && moments[j + 1] / moments[j] < 1e-11) ||
           (j == 1 && moments[j + 1] / moments[j] < 1e-14)
            -moments[j] / dt / 4
        else
            ifelse(dY_ce_tmp[j] >= 0, dY_ce_tmp[j], max(dY_ce_tmp[j], -moments[j] / dt))
        end
    end

    return S_cond_evap
end
@inline function precompute_aux_precip_sources!(ps::CloudyPrecip, aux)

    (; common_params, thermo_params, air_params, cloudy_params) = aux
    (; q_tot, q_liq, moments, pdists) = aux.microph_variables
    (; T, ρ) = aux.thermo_variables
    (; dt) = aux.TS
    (; tmp_cloudy) = aux.scratch

    FT = eltype(thermo_params)
    @. aux.precip_sources.moments *= FT(0)

    # coalescence
    if Bool(common_params.precip_sources)
        @. aux.precip_sources.moments += get_coal_sources(cloudy_params, moments, pdists, dt)
    end

    # condensation or evaporations
    if Bool(common_params.precip_sinks)
        @. tmp_cloudy =
            get_cond_evap_sources(thermo_params, air_params, cloudy_params, q_tot, q_liq, moments, pdists, T, ρ, dt)
        @. aux.precip_sources.moments += tmp_cloudy

        @. aux.precip_sources.ρq_vap *= FT(0)
        mass_ind = 2
        for j in 1:length(cloudy_params.NProgMoms)
            @. aux.precip_sources.ρq_vap -= tmp_cloudy.:($$mass_ind)
            mass_ind += cloudy_params.NProgMoms[j]
        end
    end

end

"""
   Additional source terms
"""
@inline function cloud_sources_tendency!(ms::AbstractMoistureStyle, ps::AbstractPrecipitationStyle, dY, Y, aux, t)
    error("sources_tendency not implemented for the given $ms and $ps")
end
@inline function cloud_sources_tendency!(::EquilibriumMoisture, ::AbstractPrecipitationStyle, dY, Y, aux, t) end
@inline function cloud_sources_tendency!(ms::NonEquilibriumMoisture, ps::AbstractPrecipitationStyle, dY, Y, aux, t)

    precompute_aux_moisture_sources!(ms, ps, aux)

    @. dY.ρq_liq += aux.thermo_variables.ρ * aux.cloud_sources.q_liq
    @. dY.ρq_ice += aux.thermo_variables.ρ * aux.cloud_sources.q_ice
    return dY
end
@inline function cloud_sources_tendency!(::MoistureP3, ::PrecipitationP3, dY, Y, aux, t) end
@inline function cloud_sources_tendency!(::CloudyMoisture, ::CloudyPrecip, dY, Y, aux, t)
    @. dY.ρq_vap += aux.precip_sources.ρq_vap
    @. dY.ρq_vap += aux.activation_sources.ρq_vap
    return dY
end


@inline function precip_sources_tendency!(ms::AbstractMoistureStyle, ps::AbstractPrecipitationStyle, dY, Y, aux, t)
    error(
        "precip_sources_tendency! not implemented for the given pair $(typeof(ms).name.name) and $(typeof(ps).name.name)",
    )
end
@inline function precip_sources_tendency!(ms::AbstractMoistureStyle, ::NoPrecipitation, dY, Y, aux, t) end

@inline function precip_sources_tendency!(ms::AbstractMoistureStyle, ps::Precipitation0M, dY, Y, aux, t)

    precompute_aux_precip_sources!(ps, aux)

    @. dY.ρq_tot += aux.thermo_variables.ρ * aux.precip_sources.q_tot

    if ms isa NonEquilibriumMoisture
        @. dY.ρq_liq += aux.thermo_variables.ρ * aux.precip_sources.q_liq
        @. dY.ρq_ice += aux.thermo_variables.ρ * aux.precip_sources.q_ice
    end
end

@inline function precip_sources_tendency!(ms::AbstractMoistureStyle, ps::Precipitation1M, dY, Y, aux, t)

    precompute_aux_precip_sources!(ps, aux)

    @. dY.ρq_tot += aux.thermo_variables.ρ * aux.precip_sources.q_tot
    @. dY.ρq_rai += aux.thermo_variables.ρ * aux.precip_sources.q_rai
    @. dY.ρq_sno += aux.thermo_variables.ρ * aux.precip_sources.q_sno

    if ms isa NonEquilibriumMoisture
        @. dY.ρq_liq += aux.thermo_variables.ρ * aux.precip_sources.q_liq
        @. dY.ρq_ice += aux.thermo_variables.ρ * aux.precip_sources.q_ice
    end

    return dY
end
@inline function precip_sources_tendency!(ms::AbstractMoistureStyle, ps::Precipitation2M, dY, Y, aux, t)

    precompute_aux_precip_sources!(ps, aux)

    @. dY.ρq_tot += aux.thermo_variables.ρ * aux.precip_sources.q_tot
    @. dY.ρq_rai += aux.thermo_variables.ρ * aux.precip_sources.q_rai
    @. dY.N_aer += aux.precip_sources.N_aer
    @. dY.N_liq += aux.precip_sources.N_liq
    @. dY.N_rai += aux.precip_sources.N_rai

    if ms isa NonEquilibriumMoisture
        @. dY.ρq_liq += aux.thermo_variables.ρ * aux.precip_sources.q_liq
    end

    @. dY.N_liq += aux.activation_sources.N_liq
    @. dY.N_aer += aux.activation_sources.N_aer

    return dY
end
@inline function precip_sources_tendency!(ms::MoistureP3, ps::PrecipitationP3, dY, Y, aux, t)
    return dY
end
@inline function precip_sources_tendency!(ms::CloudyMoisture, ps::CloudyPrecip, dY, Y, aux, t)

    precompute_aux_precip_sources!(ps, aux)

    @. dY.moments += aux.precip_sources.moments
    @. dY.moments += aux.activation_sources.activation
    @. dY.N_aer += aux.activation_sources.N_aer
    return dY
end
