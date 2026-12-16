module Research

include("WavePacketTools/WavePacketTools.jl")

using MPI
using HDF5
using .WavePacketTools
using ..Macros
using ..Types
using ..Integration
using ..PinCFlow

include("boussinesq_periodic.jl")
include("wkb_boussinesq_periodic.jl")
include("linear_tracer.jl")
include("wkb_linear_tracer.jl")

export boussinesq_periodic,
    wkb_boussinesq_periodic, linear_tracer, wkb_linear_tracer

end
