"""
    _mission_iteration_openAVEM!(
        ac,
        imission,
        Ldebug;
        calculate_cruise=false,
        use_wind::Bool=false,
        wind_file::Union{Nothing,String}=nothing,
        origin_lat::Float64=51.4706,
        origin_lon::Float64=-0.461941,
        dest_lat::Float64=37.9364013672,
        dest_lon::Float64=23.9444999695,
        constant_altitiude_cruise::Bool=true,
    )

Run one off-design mission evaluation using the openAVEM-style trajectory loop,
updating aerodynamic, propulsion, fuel-burn, and mission-state arrays in `ac`
for mission `imission`.

Inputs:
- `ac`: TASOPT aircraft object (mutated in place).
- `imission`: Mission index to evaluate.
- `Ldebug`: Debug/verbosity flag for internal routines.
- `calculate_cruise`: Enables cruise-condition updates inside the iteration.
- `use_wind`: Enables wind-aware ground-speed integration.
- `wind_file`: Path to a wind NetCDF file (required when `use_wind=true`).
- `origin_lat`, `origin_lon`: Mission origin coordinates in degrees.
- `dest_lat`, `dest_lon`: Mission destination coordinates in degrees.
- `constant_altitiude_cruise`: Cruise handling switch (kept for compatibility).

Behavior:
- Initializes mission-point atmosphere, speed, and trim states.
- Marches climb, cruise, and descent points while updating engine and drag states.
- Computes mission fuel burn, vented-fuel contribution, and `imPFEI`.
- Writes results to `ac.parm`, `ac.para`, and `ac.pare`.

Returns:
- In-place mutator; primary outputs are written into `ac`.
"""
function _mission_iteration_openAVEM!(
    ac, imission, Ldebug;
    calculate_cruise = false,
    use_wind::Bool = false,
    wind_file::Union{Nothing,String} = nothing,
    origin_lat::Float64 = 51.4706,
    origin_lon::Float64 = -0.461941,
    dest_lat::Float64 = 37.9364013672,
    dest_lon::Float64 = 23.9444999695,
    constant_altitiude_cruise::Bool = true,
    start_non_lto_alt_m::Union{Nothing,Float64} = nothing,
    end_descent_alt_m::Union{Nothing,Float64} = nothing,
    WfLTO::Float64 = 0.0,
)
      #Unpack aircraft
      parg, parm, para, pare, options, fuse, fuse_tank, wing, htail, vtail, eng, landing_gear = unpack_ac(ac, imission) 

      ifirst = true

      # HACK TODO add the para back
      # iairf
      initializes_engine = true

      # Mission range
      Rangetot = parm[imRange]
      para[iaRange, ipdescentn] = Rangetot

      # Wind parameters
      met = nothing
      met_lats = met_lons = h_edge = nothing

      if use_wind
            isnothing(wind_file) && error("`wind_file` must be provided when `use_wind=true`.")
            met = NCDataset(wind_file)
            met_lats = met["lat"][:]
            met_lons = met["lon"][:]
            h_edge = met["h_edge"][:]
      end

      # Start and end latitudes and longitudes
      geod_sphere = GeodesicLine(GeographicLib.WGS84, origin_lon, origin_lat; lon2=dest_lon, lat2=dest_lat) 

      # MTOW
      WMTO = parg[igWMTO]

      # Payload fraction for this mission
      rpay = parm[imWpay] / parg[igWpay]
      ξpay = 0.0

      # Zero-fuel weight for this mission
      Wzero = WMTO - parg[igWfuel] - parg[igWpay] + parm[imWpay]

      # mission TO weight
      WTO = parm[imWTO]

      # mission TO fuel weight
      WfTO = WTO - Wzero

      # Re-apply optional altitude overrides inside each mission iteration.
      if !isnothing(start_non_lto_alt_m)
            para[iaalt, iptakeoff] = start_non_lto_alt_m
            para[iaalt, ipcutback] = start_non_lto_alt_m
            para[iaalt, ipclimb1] = start_non_lto_alt_m
      end
      if !isnothing(end_descent_alt_m)
            para[iaalt, ipdescentn] = end_descent_alt_m
      end

      # set known operating conditions

      # takeoff altitude conditions
      ΔTatmos = parm[imDeltaTatm]
      ip = ipstatic
      altkm = para[iaalt, ip] / 1000.0
      T0, p0, ρ0, a0, μ0 = atmos(altkm, ΔTatmos)

      pare[iep0, ip] = p0
      pare[ieT0, ip] = T0
      pare[iea0, ip] = a0
      pare[ierho0, ip] = ρ0
      pare[iemu0, ip] = μ0
      pare[ieM0, ip] = 0.0
      pare[ieu0, ip] = 0.0

      para[iaMach, ip] = 0.0
      para[iaCL, ip] = 0.0
      para[iaReunit, ip] = 0.0
      para[iaWbuoy, ip] = 0.0

      # Points from rotation to first climb point can have explicit non-LTO
      # altitude overrides, so compute ambient conditions pointwise.
      @inbounds for ip = iprotate:ipclimb1
            altkm = para[iaalt, ip] / 1000.0
            T0, p0, rho0, a0, mu0 = atmos(altkm, ΔTatmos)
            pare[iep0, ip] = p0
            pare[ieT0, ip] = T0
            pare[iea0, ip] = a0
            pare[ierho0, ip] = rho0
            pare[iemu0, ip] = mu0
      end
      para[iaWbuoy, iprotate:ipclimb1] .= 0.0


      # Start-of-cruise altitude conditions
      ip = ipcruise1
      Mach = para[iaMach, ip]
      altkm = para[iaalt, ip] / 1000.0

      T0, p0, rho0, a0, mu0 = atmos(altkm, ΔTatmos)
      pare[iep0, ip] = p0
      pare[ieT0, ip] = T0
      pare[iea0, ip] = a0
      pare[ierho0, ip] = rho0
      pare[iemu0, ip] = mu0
      pare[ieM0, ip] = Mach
      pare[ieu0, ip] = Mach * a0
      para[iaReunit, ip] = Mach * a0 * rho0 / mu0

      # End-of-descent altitude conditions
      ip = ipdescentn
      altkm = para[iaalt, ip] / 1000.0
      T0, p0, rho0, a0, mu0 = atmos(altkm, ΔTatmos)

      pare[iep0, ip] = p0
      pare[ieT0, ip] = T0
      pare[iea0, ip] = a0
      pare[ierho0, ip] = rho0
      pare[iemu0, ip] = mu0
      para[iaWbuoy, ip] = 0.0

      # interpolate CL over climb points, 
      #  between specified ipclimb1+1, ipclimbn values
      CLa = para[iaCL, ipclimb1+1]
      CLb = para[iaCL, ipcruise1]

      @inbounds for ip = ipclimb1+1:ipclimbn
            frac = float(ip - (ipclimb1 + 1)) /
                   float(ipclimbn - (ipclimb1 + 1))
            para[iaCL, ip] = CLa * (1.0 - frac^2) +
                             CLb * frac^2
      end

      #---- interpolate CL over descent points, 
      #-     between specified ipdescent1, ipdescentn-1 values
      #      CLd = para[iaCL,ipcruisen]
      #      CLe = para[iaCL,ipcruisen]
      CLd = para[iaCL, ipcruisen] * 1.00
      CLe = para[iaCL, ipcruisen] * 1.00

      @inbounds for ip = ipdescent1:ipdescentn-1
            frac = float(ip - ipdescent1) /
                   float((ipdescentn - 1) - ipdescent1)
            fb = 1.0 - frac
            para[iaCL, ip] = CLd * fb^2 +
                             CLe * (1.0 - fb^2)
      end


      #---- estimate takeoff speed and set V,Re over climb and descent
      cosL = cosd(wing.layout.sweep)
      CLTO = para[iaclpmax, iptakeoff] * cosL^2
      # [prash] I think the assumption here is that Wcruise/WTO~1 and
      # just scaling it with rho and CL to get an initial estimate for V
      VTO = pare[ieu0, ipcruise1] *
            sqrt(pare[ierho0, ipcruise1] / pare[ierho0, iptakeoff]) *
            sqrt(para[iaCL, ipcruise1] / CLTO)
      ReTO = VTO * pare[ierho0, iptakeoff] / pare[iemu0, iptakeoff]
      pare[ieu0, iprotate:ipclimb1] .= VTO
      para[iaReunit, iprotate:ipclimb1] .= ReTO
      @inbounds for ip = ipclimb1+1:ipclimbn
            frac = float(ip - ipclimb1) / float(ipclimbn - ipclimb1)
            V = VTO * (1.0 - frac) + pare[ieu0, ipcruise1] * frac
            Re = ReTO * (1.0 - frac) + para[iaReunit, ipcruise1] * frac
            pare[ieu0, ip] = V
            para[iaReunit, ip] = Re
      end
      @inbounds for ip = ipdescent1:ipdescentn
            frac = float(ip - ipdescent1) / float(ipdescentn - ipdescent1)
            V = VTO * frac + pare[ieu0, ipcruisen] * (1.0 - frac)
            Re = ReTO * frac + para[iaReunit, ipcruisen] * (1.0 - frac)
            pare[ieu0, ip] = V
            para[iaReunit, ip] = Re
      end



      #---- takeoff CLmax via section clmax and sweep correction
      ip = iprotate
      clpmax = para[iaclpmax, ip]
      sweep = wing.layout.sweep
      cosL = cosd(sweep)
      CLmax = clpmax * cosL^2

      #---- Vs stall speed (takeoff condition)
      rho0 = pare[ierho0, ip]
      a0 = pare[iea0, ip]
      S = wing.layout.S
      Vstall = sqrt(2.0 * WTO / (rho0 * S * CLmax))
      Mstall = Vstall / a0
      pare[ieu0, ip] = Vstall
      pare[ieM0, ip] = Mstall
      para[iaMach, ip] = Mstall
      para[iaReunit, ip] = Vstall * pare[ierho0, ip] / pare[iemu0, ip]

      #---- V2 speed per FAR-25  (takeoff,cutback,climb1 condition)
      V2 = Vstall * 1.2
      M2 = Mstall * 1.2
      CL2 = CLmax / 1.2^2

      ip = iptakeoff
      pare[ieu0, ip] = V2
      pare[ieM0, ip] = M2
      para[iaMach, ip] = M2
      para[iaReunit, ip] = V2 * pare[ierho0, ip] / pare[iemu0, ip]
      para[iaCL, ip] = CL2

      #---- set pitch trim by adjusting CLh
      Wf = WTO - Wzero
      rfuel = Wf / parg[igWfuel]
      opt_trim_var = "CL_htail"
      balance_aircraft!(ac, imission, ip, rfuel, rpay, ξpay, opt_trim_var; 
                        Ldebug = Ldebug)

      CLh2 = para[iaCLh, ip]
      xCG2 = para[iaxCG, ip]
      xCP2 = para[iaxCP, ip]
      xNP2 = para[iaxNP, ip]

      para[iaxCG, 1:iprotate] .= xCG2
      para[iaxCP, 1:iprotate] .= xCP2
      para[iaxNP, 1:iprotate] .= xNP2
      para[iaCLh, 1:iprotate] .= 0.0

      #---- initial guesses for climb points
      ip = ipcutback
      pare[ieu0, ip] = V2
      pare[ieM0, ip] = M2
      para[iaMach, ip] = M2
      para[iaReunit, ip] = V2 * pare[ierho0, ip] / pare[iemu0, ip]
      para[iaCL, ip] = CL2
      para[iaxCG, ip] = xCG2
      para[iaxCP, ip] = xCP2
      para[iaxNP, ip] = xNP2
      para[iaCLh, ip] = CLh2

      ip = ipclimb1
      pare[ieu0, ip] = V2
      pare[ieM0, ip] = M2
      para[iaMach, ip] = M2
      para[iaReunit, ip] = V2 * pare[ierho0, ip] / pare[iemu0, ip]
      para[iaCL, ip] = CL2
      para[iaxCG, ip] = xCG2
      para[iaxCP, ip] = xCP2
      para[iaxNP, ip] = xNP2
      para[iaCLh, ip] = CLh2

      #---- also use V2 speed for end-of-descent condition, with weight correction
      ip = ipdescentn
      Vrat = sqrt(para[iafracW, ip] / para[iafracW, ipclimb1])
      pare[ieu0, ip] = V2 * Vrat
      pare[ieM0, ip] = M2 * Vrat
      para[iaMach, ip] = M2 * Vrat
      para[iaReunit, ip] = V2 * Vrat * pare[ierho0, ip] / pare[iemu0, ip]
      para[iaCL, ip] = CL2
      #
      # ============================================================================
      #---- set up climb points at equal altitude intervals, from altb to altc
      #-    (takeoff ground temperature is neglected here -- std atmosphere is used)
      altb = para[iaalt, iptakeoff]
      altc = para[iaalt, ipcruise1]
      @inbounds for ip = ipclimb1+1:ipclimbn
            frac = float(ip - ipclimb1) / float(ipclimbn - ipclimb1)
            para[iaalt, ip] = altb * (1.0 - frac) + altc * frac

            altkm = para[iaalt, ip] / 1000.0

            T0, p0, rho0, a0, mu0 = atmos(altkm, ΔTatmos)
            pare[iep0, ip] = p0
            pare[ieT0, ip] = T0
            pare[iea0, ip] = a0
            pare[ierho0, ip] = rho0
            pare[iemu0, ip] = mu0

            rhocab = max(parg[igpcabin], p0) / (RSL * Tref)
            para[iaWbuoy, ip] = (rhocab - rho0) * gee * parg[igcabVol]
      end

      #---- set climb Tt4's from fractions
      fT1 = parg[igfTt4CL1]
      fTn = parg[igfTt4CLn]
      Tt4TO = pare[ieTt4, iptakeoff]
      Tt4CR = pare[ieTt4, ipcruise1]
      @inbounds for ip = ipclimb1:ipclimbn
            frac = float(ip - ipclimb1) /
                   float(ipclimbn - ipclimb1)
            Tfrac = fT1 * (1.0 - frac) + fTn * frac
            pare[ieTt4, ip] = Tt4TO * (1.0 - Tfrac) + Tt4CR * Tfrac
      end
      #- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
      #---- initial values for range, time, weight fraction
      para[iaRange, iprotate:ipclimb1] .= 0.0
      para[iatime, iprotate:ipclimb1] .= 0.0
      para[iafracW, iprotate:ipclimb1] .= WTO / WMTO
      para[iaWbuoy, iprotate:ipclimb1] .= 0.0
      para[ialat, iprotate:ipclimb1] .= origin_lat
      para[ialon, iprotate:ipclimb1] .= origin_lon

      # Initialize climb integrands
      FoW = zeros(Float64, iptotal)
      FFC = zeros(Float64, iptotal)
      Vgi = zeros(Float64, iptotal)

      # integrate trajectory over climb
      @inbounds for ip = ipclimb1:ipclimbn
            if (Ldebug)
                  printstyled("Climb angle integration - ip = ", ip - ipclimb1 + 1, "\n"; color=:light_green)
            end

            # velocity calculation from CL, Weight, altitude
            W = para[iafracW, ip] * WMTO
            CL = para[iaCL, ip]
            ρ = pare[ierho0, ip]
            μ = pare[iemu0, ip]
            Vsound = pare[iea0, ip]
            cosg = cos(para[iagamV, ip])
            BW = W + para[iaWbuoy, ip]
            Wpay = parg[igWpay]
            neng = parg[igneng]

            V = sqrt(2.0 * BW * cosg / (ρ * S * CL))
            Mach = V / Vsound

            para[iaMach, ip] = Mach
            para[iaReunit, ip] = V * ρ / μ

            pare[ieu0, ip] = V
            pare[ieM0, ip] = Mach

                  # Set pitch trim by adjusting CLh
                  Wf = W - Wzero
                  rfuel = Wf / parg[igWfuel]
                  opt_trim_var = "CL_htail"
                  balance_aircraft!(ac, imission, ip, rfuel, rpay, ξpay, opt_trim_var; 
                        Ldebug = Ldebug)

                  if (ip == ipclimb1)
                        computes_wing_direct = false #use explicitly specified wing cdf, cdp
                  else
                        computes_wing_direct = true #use airfoil database
                  end
                  aircraft_drag!(ac, imission, ip, computes_wing_direct)

                  eng.enginecalc!(ac, "off_design", imission, ip, initializes_engine)

            Ftotal = pare[ieFe, ip] * parg[igneng]
            TSFC = pare[ieTSFC, ip]
            DoL = para[iaCD, ip] / para[iaCL, ip]

            # Calculate improved flight angle
            ϕ = Ftotal / BW
            sing = (ϕ - DoL * sqrt(1.0 - ϕ^2 + DoL^2)) / (1.0 + DoL^2)
            gamV = asin(sing)
            cosg = sqrt(1.0 - sing^2)
            # gamV = atan(sing, cosg)

            
            # Calculate wind components relative to desired ground azi
            tas_hor = V * cos(gamV)
            lat_s = para[ialat, ip]
            lon_s = para[ialon, ip]
            h = para[iaalt, ip]

            gs = get_gs(tas_hor, lat_s, lon_s, h, dest_lon, dest_lat, use_wind, met, met_lats, met_lons, h_edge)


            para[iagamV, ip] = gamV
            para[iaROC, ip] = sing * V * 60 / ft_to_m #ft per min

            # Store integrands for range and weight integration using a predictor-corrector scheme
            FoW[ip] = Ftotal / (BW * cosg) - DoL

            mfuel = pare[iemfuel, ip]
            FFC[ip] = mfuel * gee / (W * gs)

            Vgi[ip] = 1.0 / (gs)

            Mach = para[iaMach, ip]
            CL = para[iaCL, ip]
            CD = para[iaCD, ip]
            gamV = para[iagamV, ip]

            if (ip > ipclimb1)
                  # Corrector step
                  dh = para[iaalt, ip] - para[iaalt, ip-1]
                  dVsq = pare[ieu0, ip]^2 - pare[ieu0, ip-1]^2

                  FoWavg = 0.5 * (FoW[ip] + FoW[ip-1])
                  FFCavg = 0.5 * (FFC[ip] + FFC[ip-1])
                  Vgiavg = 0.5 * (Vgi[ip] + Vgi[ip-1])

                  dR = (dh + 0.5 * dVsq / gee) / FoWavg
                  dt = dR * Vgiavg
                  rW = exp(-dR * FFCavg)    #Ratio of weights Wᵢ₊₁/Wᵢ

                  para[iaRange, ip] = para[iaRange, ip-1] + dR
                  para[iatime, ip] = para[iatime, ip-1] + dt
                  para[iafracW, ip] = para[iafracW, ip-1] * rW

                  ifirst = false

            end
            if (ip < ipclimbn)
                  # Predictor integration step, forward Euler
                  if (para[iagamV, ip+1] ≤ 0.0)
                        # if gamV guess is not passed in, use previous point as the guess
                        para[iagamV, ip+1] = para[iagamV, ip]
                  end

                  W = para[iafracW, ip+1] * WMTO   # Initial weight fractions have been set in _size_aircraft!
                  CL = para[iaCL, ip+1]
                  ρ = pare[ierho0, ip+1]
                  cosg = cos(para[iagamV, ip+1])

                  BW = W + para[iaWbuoy, ip+1]

                  V = sqrt(2 * BW * cosg / (ρ * S * CL))
                  pare[ieu0, ip+1] = V
                  dh = para[iaalt, ip+1] - para[iaalt, ip]
                  dVsq = pare[ieu0, ip+1]^2 - pare[ieu0, ip]^2

                  dR = (dh + 0.5 * dVsq / gee) / FoW[ip]
                  dt = dR * Vgi[ip]
                  rW = exp(-dR * FFC[ip])


                  para[iaRange, ip+1] = para[iaRange, ip] + dR
                  para[iatime, ip+1] = para[iatime, ip] + dt
                  para[iafracW, ip+1] = para[iafracW, ip] * rW

                  lon_next, lat_next = forward(geod_sphere, para[iaRange, ip+1])
                  para[ialat, ip+1] = lat_next
                  para[ialon, ip+1] = lon_next
            end

      end # done integrating climb

      # First cruise point is last climb point
      para[iaRange, ipcruise1] = para[iaRange, ipclimbn]
      para[iatime, ipcruise1] = para[iatime, ipclimbn]
      para[ialat, ipcruise1] = para[ialat, ipclimbn]
      para[ialon, ipcruise1] = para[ialon, ipclimbn]
      para[iafracW, ipcruise1] = para[iafracW, ipclimbn]
      para[iaWbuoy, ipcruise1] = para[iaWbuoy, ipclimbn]

      pare[iePLH2, ipcruise1] = pare[iePLH2, ipclimbn]
      pare[ieyg, ipcruise1] = pare[ieyg, ipclimbn]

      # Cruise start
      ip = ipcruise1
      # Set pitch trim by adjusting CLh
      Wf = para[iafracW, ip] * WMTO - Wzero
      rfuel = Wf / parg[igWfuel]
      opt_trim_var = "CL_htail"
      balance_aircraft!(ac, imission, ip, rfuel, rpay, ξpay, opt_trim_var; 
                        Ldebug = Ldebug)

      if calculate_cruise #If start of cruise has to be calculated (e.g., in off-design)
            # println("Calculating cruise point")
            # Calculate only if requested since for design mission start of cruise is the des point and ∴ already calcualted 
            # Calculate drag
            computes_wing_direct = true
            aircraft_drag!(ac, imission, ip, computes_wing_direct)
            DoL = para[iaCD, ip] / para[iaCL, ip]
            W = para[iafracW, ip] * WMTO
            BW = W + para[iaWbuoy, ip]
            F = BW * (DoL + para[iagamV, ip])
            pare[ieFe, ip] = F / parg[igneng] #Store required thrust for engine calcs
            Wpay = parg[igWpay]
            
            eng.enginecalc!(ac, "off_design", imission, ip, initializes_engine)

      end

      # set cruise-climb climb angle, from fuel burn rate and atmospheric dp/dz
      TSFC = pare[ieTSFC, ip]
      V = pare[ieu0, ip]
      p0 = pare[iep0, ip]
      ρ0 = pare[ierho0, ip]
      DoL = para[iaCD, ip] / para[iaCL, ip]
      W = para[iafracW, ip] * WMTO
      BW = W + para[iaWbuoy, ip]

      # Calculate Cruise-climb angle:
      # ------
      # γ ≈ dh/dR = dh/dp × dp/dW × dW/dR
      #           = -1/(ρg) × p/W × -̇mf g/(Vcosγ)
      #        ∴γ ≈ ̇mf*p/(ρWV)
      # For conventional aircraft can represent this as function of TSFC: (see TASOPT docs Eq 438)
      # gamVcr1 = DoL*p0*TSFC/(ρ0*gee*V - p0*TSFC)
      if constant_altitiude_cruise
            gamVcr1 = 0.0
      else
            gamVcr1 = DoL * p0 * TSFC / (ρ0 * gee * V - p0 * TSFC)
      end

      para[iagamV, ip] = gamVcr1

      Ftotal = pare[ieFe, ip] * parg[igneng]

      cosg = cos(gamVcr1)

      FoW[ip] = Ftotal / (BW * cosg) - DoL
      mfuel = pare[iemfuel, ip]
      FFC[ip] = mfuel * gee / (W * V * cosg)
      Vgi[ip] = 1.0 / (V * cosg)

      #---- set end-of-cruise point "d" using cruise and descent angles, 
      #-     and remaining range legs
      gamVde1 = parm[imgamVDE1]
      gamVden = parm[imgamVDEn]
      gamVdeb = 0.5 * (gamVde1 + gamVden)
      if !isnothing(end_descent_alt_m)
            para[iaalt, ipdescentn] = end_descent_alt_m
      end
      alte = para[iaalt, ipdescentn]
      dRclimb = para[iaRange, ipclimbn] - para[iaRange, ipclimb1]
      dRcruise = (alte - altc - gamVdeb * (Rangetot - dRclimb)) / (gamVcr1 - gamVdeb)

      #---- March through cruise segments ----
      ip1 = ipcruise1
      ipn = ipcruisen
      nseg = ipn - ip1
      dRseg = dRcruise / nseg

      for ip = ip1:ipn-1

            # Set next point
            ip_next = ip + 1
 
            # Set pitch trim by adjusting CLh
            Wf = para[iafracW, ip] * WMTO - Wzero
            rfuel = Wf / parg[igWfuel]
            opt_trim_var = "CL_htail"
            balance_aircraft!(ac, imission, ip, rfuel, rpay, ξpay, opt_trim_var; 
                              Ldebug = Ldebug)
 
            # Calculate drag
            computes_wing_direct = true
            aircraft_drag!(ac, imission, ip, computes_wing_direct)
            DoL = para[iaCD, ip] / para[iaCL, ip]
            W = para[iafracW, ip] * WMTO
            BW = W + para[iaWbuoy, ip]
            Ftotal = BW * (DoL + para[iagamV, ip])
            pare[ieFe, ip] = Ftotal / parg[igneng] #Store required thrust for engine calcs
            Wpay = parg[igWpay]
            
            # Calculate engine performance
            eng.enginecalc!(ac, "off_design", imission, ip, initializes_engine)

            # Set cruise-climb climb angle, from fuel burn rate and atmospheric dp/dz
            TSFC = pare[ieTSFC, ip]
            V = pare[ieu0, ip]
            p0 = pare[iep0, ip]
            ρ0 = pare[ierho0, ip]
            DoL = para[iaCD, ip] / para[iaCL, ip]

            if constant_altitiude_cruise
                  gamV = 0.0
            else
                  gamV = DoL * p0 * TSFC / (ρ0 * gee * V - p0 * TSFC)
            end

            para[iagamV, ip] = gamV

            Ftotal = pare[ieFe, ip] * parg[igneng]

            cosg = cos(gamV)

            # Wind implementation
            tas_hor = V * cos(gamV)
            lon_s = para[ialon, ip]
            lat_s = para[ialat, ip]
            h = para[iaalt, ip]

            gs = get_gs(tas_hor, lat_s, lon_s, h, dest_lon, dest_lat, use_wind, met, met_lats, met_lons, h_edge)
 
            FoW[ip] = Ftotal / (BW * cosg) - DoL
            mfuel = pare[iemfuel, ip]
            FFC[ip] = mfuel * gee / (W * gs)
            Vgi[ip] = 1.0 / (gs)

            # ---- March to next point ----
            para[iaRange, ip_next] = para[iaRange, ip] + dRseg
            para[iatime, ip_next]  = para[iatime,  ip] + dRseg * Vgi[ip]

            lon_next, lat_next = forward(geod_sphere, para[iaRange, ip_next])
            para[ialat, ip_next]  = lat_next
            para[ialon, ip_next]  = lon_next
            para[iaalt, ip_next]   = para[iaalt, ip] + gamV * dRseg
            para[iafracW, ip_next] = para[iafracW, ip] * exp(-FFC[ip] * dRseg)

            # ---- Update atmosphere & buoyancy at next point ----
            Mach = para[iaMach, ip_next]
            altkm = para[iaalt, ip_next] / 1000.0
            T0, p0, ρ0, a0, μ0 = atmos(altkm, ΔTatmos)

            pare[iep0, ip_next]    = p0
            pare[ieT0, ip_next]    = T0
            pare[iea0, ip_next]    = a0
            pare[ierho0, ip_next]  = ρ0
            pare[iemu0, ip_next]   = μ0
            pare[ieM0, ip_next]    = Mach
            pare[ieu0, ip_next]    = Mach * a0
            para[iaReunit, ip_next] = Mach * a0 * ρ0 / μ0
 
            ρcab = max(parg[igpcabin], p0) / (RSL * Tref)
            para[iaWbuoy, ip_next] = (ρcab - ρ0) * gee * parg[igcabVol]
      end

      # Descent
      ip = ipdescent1
      pare[iep0, ip] = pare[iep0, ipcruisen]
      pare[ieT0, ip] = pare[ieT0, ipcruisen]
      pare[iea0, ip] = pare[iea0, ipcruisen]
      pare[ierho0, ip] = pare[ierho0, ipcruisen]
      pare[iemu0, ip] = pare[iemu0, ipcruisen]
      pare[ieM0, ip] = pare[ieM0, ipcruisen]
      pare[ieu0, ip] = pare[ieu0, ipcruisen]

      para[iaMach, ip] = para[iaMach, ipcruisen]
      para[iaReunit, ip] = para[iaReunit, ipcruisen]
      para[iaalt, ip] = para[iaalt, ipcruisen]

      para[iaRange, ip] = para[iaRange, ipcruisen]
      para[iatime, ip] = para[iatime, ipcruisen]
      para[ialat, ip] = para[ialat, ipcruisen]
      para[ialon, ip] = para[ialon, ipcruisen]
      para[iafracW, ip] = para[iafracW, ipcruisen]
      para[iaWbuoy, ip] = para[iaWbuoy, ipcruisen]

      Rd = para[iaRange, ipdescent1]
      Re = para[iaRange, ipdescentn]
      lon, lat = forward(geod_sphere, para[iaRange, ipdescentn])
      para[ialat, ipdescentn] = lat
      para[ialon, ipdescentn] = lon
      altd = para[iaalt, ipdescent1]
      alte = para[iaalt, ipdescentn]
      para[iagamV, ipdescent1] = gamVde1
      para[iagamV, ipdescentn] = gamVden

      for ip = ipdescent1+1:ipdescentn-1
            frac = float(ip - ipdescent1) / float(ipdescentn - ipdescent1)
            R = Rd * (1.0 - frac) + Re * frac

            alt = altd + (Re - Rd) * (gamVde1 * (frac - 0.5 * frac^2) + gamVden * 0.5 * frac^2)
            gamVde = gamVde1 * (1.0 - frac) + gamVden * frac
            para[iagamV, ip] = gamVde

            altkm = alt / 1000.0
            T0, p0, ρ0, a0, μ0 = atmos(altkm, ΔTatmos)
            pare[iep0, ip] = p0
            pare[ieT0, ip] = T0
            pare[iea0, ip] = a0
            pare[ierho0, ip] = ρ0
            pare[iemu0, ip] = μ0

            para[iaRange, ip] = R
            lon, lat = forward(geod_sphere, para[iaRange, ip])
            para[ialat, ip] = lat
            para[ialon, ip] = lon
            para[iaalt, ip] = alt

            rhocab = max(parg[igpcabin], p0) / (RSL * Tref)
            para[iaWbuoy, ip] = (rhocab - ρ0) * gee * parg[igcabVol]
      end
      para[iaWbuoy, ipdescentn] = 0.0

      # integrate time and weight over descent
      for ip = ipdescent1:ipdescentn

            # velocity calculation from CL, Weight, altitude
            gamVde = para[iagamV, ip]
            cosg = cos(gamVde)
            W = para[iafracW, ip] * WMTO
            BW = W + para[iaWbuoy, ip]
            CL = para[iaCL, ip]
            rho = pare[ierho0, ip]
            V = sqrt(2.0 * BW * cosg / (rho * S * CL))
            Mach = V / pare[iea0, ip]

            para[iaMach, ip] = Mach
            para[iaReunit, ip] = V * rho / pare[iemu0, ip]

            pare[ieu0, ip] = V
            pare[ieM0, ip] = Mach

            # set pitch trim by adjusting CLh
            Wf = W - Wzero
            rfuel = Wf / parg[igWfuel]
            opt_trim_var = "CL_htail"
            balance_aircraft!(ac, imission, ip, rfuel, rpay, ξpay, opt_trim_var; 
                        Ldebug = Ldebug)

            if (ip == ipdescentn)
                  # use explicitly specified wing cdf,cdp
                  computes_wing_direct = false
            else
                  # use airfoil database for wing cdf,cdp
                  computes_wing_direct = true
            end
            aircraft_drag!(ac, imission, ip, computes_wing_direct)

            # set up for engine calculation
            sing = sin(gamVde)
            cosg = cos(gamVde)
            DoL = para[iaCD, ip] / para[iaCL, ip]
            Fspec = BW * (sing + cosg * DoL)
            pare[ieFe, ip] = Fspec / parg[igneng]

            if initializes_engine
                  pare[iembf, ip] = pare[iembf, ip-1]
                  pare[iemblc, ip] = pare[iemblc, ip-1]
                  pare[iembhc, ip] = pare[iembhc, ip-1]
                  pare[iepif, ip] = pare[iepif, ip-1]
                  pare[iepilc, ip] = pare[iepilc, ip-1]
                  pare[iepihc, ip] = pare[iepihc, ip-1]
                  initializes_engine = false #Apparently, this helps convergence
                                             #on descent, where the engine is at lower throttle

                  # make better estimate for new Tt4, adjusted for new ambient T0
                  dTburn = pare[ieTt4, ip-1] - pare[ieTt3, ip-1]
                  OTR = pare[ieTt3, ip-1] / pare[ieTt2, ip-1]
                  Tt3 = pare[ieT0, ip] * OTR
                  pare[ieTt4, ip] = Tt3 + dTburn + 50.0

                  # make better estimate for new pt5, adjusted for new ambient p0
                  pare[iept5, ip] = pare[iept5, ip-1] * pare[iep0, ip] / pare[iep0, ip-1]

            end

            eng.enginecalc!(ac, "off_design", imission, ip, initializes_engine)
            
            # Calculate wind components relative to desired ground azi
            tas_hor = V * cos(gamVde)
            lat_s = para[ialat, ip]
            lon_s = para[ialon, ip]
            h = para[iaalt, ip]

            gs = get_gs(tas_hor, lat_s, lon_s, h, dest_lon, dest_lat, use_wind, met, met_lats, met_lons, h_edge)

            # store effective thrust, effective TSFC
            F = pare[ieFe, ip] * parg[igneng]
            TSFC = pare[ieTSFC, ip]

            # store integrands for Range and Weight integration
            FoW[ip] = F / (BW * cosg) - DoL

            Vgi[ip] = 1.0 / (gs)

            # if F < 0, then TSFC is not valid, so calculate mdot_fuel directly
            mfuel = pare[iemfuel, ip]
            FFC[ip] = mfuel * gee / (W * gs)

            if (ip > ipdescent1)
                  #  corrector integration step, approximate trapezoidal
                  dh = para[iaalt, ip] - para[iaalt, ip-1]
                  dVsq = pare[ieu0, ip]^2 - pare[ieu0, ip-1]^2

                  FoWavg = 0.5 * (FoW[ip] + FoW[ip-1])
                  FFCavg = 0.5 * (FFC[ip] + FFC[ip-1])
                  Vgiavg = 0.5 * (Vgi[ip] + Vgi[ip-1])

                  dR = para[iaRange, ip] - para[iaRange, ip-1]
                  dt = dR * Vgiavg
                  rW = exp(-dR * FFCavg)

                  para[iatime, ip] = para[iatime, ip-1] + dt
                  para[iafracW, ip] = para[iafracW, ip-1] * rW
            end

            if (ip < ipdescentn)

                  # predictor integration step, forward Euler
                  gamVde = para[iagamV, ip+1]
                  cosg = cos(gamVde)
                  W = para[iafracW, ip+1] * WMTO

                  BW = W + para[iaWbuoy, ip+1]

                  CL = para[iaCL, ip+1]
                  rho = pare[ierho0, ip+1]
                  V = sqrt(2 * BW * cosg / (rho * S * CL))
                  pare[ieu0, ip+1] = V

                  dh = para[iaalt, ip+1] - para[iaalt, ip]
                  dVsq = pare[ieu0, ip+1]^2 - pare[ieu0, ip]^2

                  dR = para[iaRange, ip+1] - para[iaRange, ip]
                  dt = dR * Vgi[ip]
                  rW = exp(-dR * FFC[ip])

                  para[iatime, ip+1] = para[iatime, ip] + dt
                  para[iafracW, ip+1] = para[iafracW, ip] * rW

            end
      end

      # mission fuel fractions and weights
      Wfvent = parm[imWfvent] #Weight of fuel that is vented from tank

      ffvent = Wfvent/WMTO #weight fraction of vented fuel
      ffLTO = WfLTO / WMTO #weight fraction of fuel burned in LTO
      fracWa = para[iafracW, ipclimb1]
      fracWe = para[iafracW, ipdescentn]
      freserve = parg[igfreserve]
      fburn = fracWa - fracWe + ffvent + ffLTO #include vented fuel, if any
      ffuel = fburn * (1.0 + freserve)
      Wfuel = WMTO * ffuel
      WTO = Wzero + Wfuel

      parm[imWTO] = WTO
      parm[imWfuel] = Wfuel
      #TODO the above calculation does not account for the effect of venting on the flight profile

      # mission PFEI
      Wburn = WMTO * fburn
      parm[imPFEI] = Wburn/gee * parg[igLHVfuel] / (parm[imWpay] * parm[imRange])

end

function nearest_met_indices(met_lats, met_lons, h_edge, lat_s, lon_s, h)

            ilev = clamp(searchsortedfirst(h_edge, h) - 1,
                        1, length(h_edge) - 1)
            ilat_h = min(length(met_lats), searchsortedfirst(met_lats, lat_s))
            ilat_l = max(1, ilat_h - 1)

            if met_lats[ilat_h] - lat_s < lat_s - met_lats[ilat_l]
                  ilat = ilat_h
            else
                  ilat = ilat_l
            end

            ilon_h = min(length(met_lons), searchsortedfirst(met_lons, lon_s))
            ilon_l = max(1, ilon_h - 1)

            if met_lons[ilon_h] - lon_s < lon_s - met_lons[ilon_l]
                  ilon = ilon_h
            else
                  ilon = ilon_l
            end

            ilon = mod1(ilon, length(met_lons))

            return ilat, ilon, ilev
end

function get_gs(tas_hor, lat_s, lon_s, h, dest_lon, dest_lat, use_wind, met, met_lats, met_lons, h_edge)
    if !use_wind
        return tas_hor
    end

    ilat, ilon, ilev = nearest_met_indices(met_lats, met_lons, h_edge, lat_s, lon_s, h)
    ws   = met["WS"][ilon, ilat, ilev]
    wdir = met["WDIR"][ilon, ilat, ilev]

    azi, _, _ = inverse(lon_s, lat_s, dest_lon, dest_lat)
    alpha = min((wdir - azi) % 360, (azi - wdir) % 360)
    ws_parallel = ws * cosd(alpha)
    ws_perpendicular = ws * sind(alpha)

    beta = asind(clamp(ws_perpendicular / tas_hor, -1.0, 1.0))
    return tas_hor * cosd(beta) + ws_parallel
end