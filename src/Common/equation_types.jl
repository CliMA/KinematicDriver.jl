"""
Types for dispatching on different equation sets for KiD
"""

export AbstractStyle
export AbstractMoistureStyle
export AbstractPrecipitationStyle

# TODO - add support for a dry case
#export NoMoisture
export EquilibriumMoisture
export NonEquilibriumMoisture
export MoistureP3
export CloudyMoisture

export NoPrecipitation
export Precipitation0M
export Precipitation1M
export Precipitation2M
export PrecipitationP3
export CloudyPrecip

abstract type AbstractStyle end
Base.broadcastable(x::AbstractStyle) = Ref(x)

abstract type AbstractMoistureStyle <: AbstractStyle end
abstract type AbstractPrecipitationStyle <: AbstractStyle end

#struct NoMoisture <: AbstractMoistureStyle end
struct CloudyMoisture <: AbstractMoistureStyle end
struct EquilibriumMoisture <: AbstractMoistureStyle end
struct NonEquilibriumMoisture{FT} <: AbstractMoistureStyle
    "Relaxation timescale of cloud liquid condensation and evaporation [s]"
    τ_relax_liq::FT
    "Relaxation timescale of cloud ice deposition and sublimation [s]"
    τ_relax_ice::FT
end
function NonEquilibriumMoisture(toml_dict::CP.ParamDict)
    name_map = (;
        :condensation_evaporation_timescale => :τ_relax_liq,
        :sublimation_deposition_timescale => :τ_relax_ice,
    )
    (; τ_relax_liq, τ_relax_ice) = CP.get_parameter_values(toml_dict, name_map, "Common")
    return NonEquilibriumMoisture(τ_relax_liq, τ_relax_ice)
end
struct MoistureP3 <: AbstractMoistureStyle end

struct NoPrecipitation <: AbstractPrecipitationStyle end
struct Precipitation0M{P0M} <: AbstractPrecipitationStyle
    params::P0M
end
struct Precipitation1M{MP, PT, ST} <: AbstractPrecipitationStyle
    "1-moment microphysics parameters of CloudMicrophysics"
    mp::MP
    rain_formation::PT
    sedimentation::ST
end
struct Precipitation2M{PT, ST} <: AbstractPrecipitationStyle
    rain_formation::PT
    sedimentation::ST
end
struct PrecipitationP3{P3, CH, PT, B} <: AbstractPrecipitationStyle
    p3_params::P3
    Chen2022::CH
    sb2006::PT
    p3_boundary_condition::B
end
struct CloudyPrecip <: AbstractPrecipitationStyle end
