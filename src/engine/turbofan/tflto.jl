"""
    output_LTO_perf(ac)

Computes ICAO LTO operating points and stores T3/P3/FAR into dedicated `pare`
indices (`ieTO_*`, `ieCO_*`, `ieApp_*`, `ieIdle_*`).
"""
function output_LTO_perf(ac)

    LTOpoints = [1.0, 0.85, 0.3, 0.07]
    
    # Get Foo based on static thrust
    Foo = ac.pared[ieFe, ipstatic]

    ip = iptest

    ac.pared[:, ip] = ac.pared[:, ipstatic]
    ac.parad[:, ip] = ac.parad[:, ipstatic]

    ltopts = size(LTOpoints)[1]
    thrusts = zeros(ltopts)
    mfs = zeros(ltopts)
    T3s = zeros(ltopts)
    P3s = zeros(ltopts)
    FARs = zeros(ltopts)

    opt_calc_call = "oper_fixedFe"
    opt_cooling = "fixed_coolingflowratio"    
    ifuel = ac.options.ifuel
    initeng = false

    # Preserve test-point state, then evaluate all LTO operating points.
    pared_iptest = copy(ac.pared[:, ip])
    parad_iptest = copy(ac.parad[:, ip])

    try
        TASOPT.tfcalc!(ac.wing, ac.engine, ac.parg, view(ac.parad, :, ip), 
                                view(ac.pared, :, ip), ip, ifuel, opt_calc_call, opt_cooling, initeng)

        for (i, TS) in enumerate(LTOpoints)
            ac.pared[ieFe, ip] = Foo * TS
            TASOPT.tfcalc!(ac.wing, ac.engine, ac.parg, view(ac.parad, :, ip), 
                                    view(ac.pared, :, ip), ip, ifuel, opt_calc_call, opt_cooling, initeng)

            thrusts[i] = ac.pared[ieFe, ip]
            mdot_core = ac.pared[iemcore, ip]
            mdot_fuel = ac.pared[iemfuel, ip]
            if !isfinite(mdot_fuel) || mdot_fuel == 0.0
                mdot_fuel = ac.pared[ieff, ip] * mdot_core
            end
            mfs[i] = mdot_fuel
            T3s[i] = ac.pared[ieTt3, ip]
            P3s[i] = ac.pared[iept3, ip]
            FARs[i] = mdot_core > 0.0 ? mdot_fuel / mdot_core : NaN
        end
    finally
        ac.pared[:, ip] = pared_iptest
        ac.parad[:, ip] = parad_iptest
    end

    # Save results into dedicated LTO indices (for both iptest and ipstatic access).
    for jp in (iptest, ipstatic)
        ac.pared[ieTO_T3, jp] = T3s[1]
        ac.pared[ieTO_P3, jp] = P3s[1]
        ac.pared[ieTO_FAR, jp] = FARs[1]

        ac.pared[ieCO_T3, jp] = T3s[2]
        ac.pared[ieCO_P3, jp] = P3s[2]
        ac.pared[ieCO_FAR, jp] = FARs[2]

        ac.pared[ieApp_T3, jp] = T3s[3]
        ac.pared[ieApp_P3, jp] = P3s[3]
        ac.pared[ieApp_FAR, jp] = FARs[3]

        ac.pared[ieIdle_T3, jp] = T3s[4]
        ac.pared[ieIdle_P3, jp] = P3s[4]
        ac.pared[ieIdle_FAR, jp] = FARs[4]
    end

    return thrusts, mfs
end
