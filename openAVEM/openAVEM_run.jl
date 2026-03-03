using TASOPT
include(TASOPT.__TASOPTindices__)

"""
    analyze_mission(
        aircraft_file::String,
        range_m::Float64;
        use_wind::Bool=false,
        wind_file::Union{Nothing,String}=nothing,
        origin::NTuple{2,Float64},
        destination::NTuple{2,Float64},
        itermax::Int=35,
        initializes_engine::Bool=true,
    )

Load a saved TASOPT aircraft, run mission 2 with the openAVEM solver, and
return per-segment mission data suitable for emissions post-processing.

Arguments:
- `aircraft_file`: Path to a `quicksave_aircraft` file.
- `range_m`: Off-design mission range in meters (written to mission 2).
- `use_wind`: If `true`, enable wind-aware trajectory integration.
- `wind_file`: Path to NetCDF wind data (required when `use_wind=true`).
- `origin`: `(lat, lon)` in degrees for mission start.
- `destination`: `(lat, lon)` in degrees for mission end.
- `itermax`: Maximum outer mission-weight iterations.
- `initializes_engine`: Initialize off-design engine states from design mission.

Returns:
- `segments::Vector{NamedTuple}` where each entry represents one mission leg
  between adjacent mission points (`ip` to `ip+1`) and includes:
  - `lat_s`, `lon_s`, `h_s`: start position/altitude
  - `lat_e`, `lon_e`, `h_e`: end position/altitude
  - `fuelburn`: segment fuel burn [kg]
  - `distance`: segment distance [m]
  - `t_s`, `t_e`: segment start/end time [s]
  - `thrust_fraction_s`, `thrust_fraction_e`: normalized thrust proxy
  - `phase`: `"CLIMB"`, `"CRUISE"`, or `"DESCENT"`
  - `range`: cumulative range at segment end [m]

Notes:
- The routine always evaluates `imission = 2`.
- It calls `fly_mission_openAVEM!` and mutates the loaded aircraft in memory.
"""
function analyze_mission(
    aircraft_file::String,
    range_m::Float64;
    use_wind::Bool = false,
    wind_file::Union{Nothing,String} = nothing,
    origin::NTuple{2,Float64},
    destination::NTuple{2,Float64},
    itermax::Int = 35,
    initializes_engine::Bool = true,
)

    if use_wind && isnothing(wind_file)
        error("`wind_file` must be provided when `use_wind=true`.")
    end

    # Load the aircraft model
    ac = quickload_aircraft(aircraft_file)
    
    # Always flt mission 2
    imission = 2

    # Change off-design mission range
    ac.parm[imRange, imission] = range_m

    # Fly the off-design mission
    fly_mission_openAVEM!(
        ac, 
        imission,
        itermax=itermax,
        initializes_engine=initializes_engine,
        use_wind=use_wind,
        wind_file=wind_file,
        origin_lat=origin[1], origin_lon=origin[2],
        dest_lat=destination[1], dest_lon=destination[2],
    )
    
    WMTO = ac.parg[igWMTO]
    F_ref = ac.pare[ieFe, ipstatic, imission]
    if F_ref <= 0.0
        F_ref = maximum(ac.pare[ieFe, ipclimb1:ipdescentn, imission])
    end
    segments = NamedTuple[]

    # Use mission-airborne points so segment distances are consistent
    # with TASOPT mission range accounting.
    for ip in ipclimb1:ipdescentn-1
        ip_next = ip + 1
        _, phase = segment_phase(ip)

        lat_s = ac.para[ialat, ip, imission]
        lon_s = ac.para[ialon, ip, imission]
        h_s = ac.para[iaalt, ip, imission]
        lat_e = ac.para[ialat, ip_next, imission]
        lon_e = ac.para[ialon, ip_next, imission]
        h_e = ac.para[iaalt, ip_next, imission]
        t_s = ac.para[iatime, ip, imission]
        t_e = ac.para[iatime, ip_next, imission]
        range_s = ac.para[iaRange, ip, imission]
        range_e = ac.para[iaRange, ip_next, imission]
        fracW_s = ac.para[iafracW, ip, imission]
        fracW_e = ac.para[iafracW, ip_next, imission]
        Fe_s = ac.pare[ieFe, ip, imission]
        Fe_e = ac.pare[ieFe, ip_next, imission]

        segment_fuel_burn_kg = (fracW_s - fracW_e) * WMTO / gee
        segment_distance_m = range_e - range_s
        thrust_fraction_s = F_ref > 0.0 ? Fe_s / F_ref : NaN
        thrust_fraction_e = F_ref > 0.0 ? Fe_e / F_ref : NaN

        push!(
            segments,
            (
                lat_s = lat_s,
                lon_s = lon_s,
                h_s = h_s,
                lat_e = lat_e,
                lon_e = lon_e,
                h_e = h_e,
                fuelburn = segment_fuel_burn_kg,
                distance = segment_distance_m,
                t_s = t_s,
                t_e = t_e,
                thrust_fraction_s = thrust_fraction_s,
                thrust_fraction_e = thrust_fraction_e,
                phase = phase,
                range = range_e,
            ),
        )
    end
    return segments
end

"""
    segment_phase(ip::Int) -> Tuple{Int,String}

Map a TASOPT mission point index to openAVEM phase metadata.

Arguments:
- `ip`: Mission point index.

Returns:
- `(phase_id, phase_name)` where:
  - `2, "CLIMB"` if `ip < ipcruise1`
  - `3, "CRUISE"` if `ipcruise1 <= ip < ipdescent1`
  - `4, "DESCENT"` otherwise
"""
function segment_phase(ip::Int)
    if ip < ipcruise1
        return 2, "CLIMB"
    elseif ip < ipdescent1
        return 3, "CRUISE"
    else
        return 4, "DESCENT"
    end
end
