      subroutine res_nutrient (iob)

      use reservoir_data_module
      use time_module
      use reservoir_module
      use hydrograph_module, only : resz, ob, ht2, wbody
      use climate_module
      
      implicit none      
      
      integer, intent (in) :: iob
      real :: phosk = 0.         !              |
      real :: phossolk = 0.      !              |
      real :: tpco = 0.          !              |
      real :: chlaco = 0.        !              |
      integer :: iwst = 0        !none          |weather station number
      real :: psetlr = 0.        !              |
      real :: psolr = 0.         !              |
      real :: conc_p = 0.        !              |
      real :: conc_solp = 0.     !              |
      real :: theta              !              |
      real :: v = 0.             !m3            |reservoir volume
      real :: qout = 0.          !m3/day        |daily outflow
      real :: tau = 0.           !day           |detention time
      real :: tau_eff = 0.       !day           |calibrated detention time
      real :: t_react = 0.       !day           |effective reaction time for this day
      real :: a0_m2 = 0.         !m2            |static reservoir area from reservoir.con
      real :: area_m2 = 0.       !m2            |water surface area
      real :: v0 = 0.            !m3            |reference volume for area scaling
      real :: v_eff = 0.         !m3            |effective current volume for area scaling
      real :: v0_eff = 0.        !m3            |effective reference volume for area scaling
      real :: beta = 0.          !none          |area-volume scaling exponent
      real :: tave = 0.          !deg C         |mean daily temperature
      real :: v_l = 0.           !L             |reservoir volume in liters
      real :: m_orgn = 0.        !mg            |organic N mass
      real :: m_nh3 = 0.         !mg            |ammonium mass
      real :: m_no2 = 0.         !mg            |nitrite mass
      real :: m_no3 = 0.         !mg            |nitrate mass
      real :: c_orgn = 0.        !mg/L          |organic N concentration
      real :: c_nh3 = 0.         !mg/L          |ammonium concentration
      real :: c_no2 = 0.         !mg/L          |nitrite concentration
      real :: c_no3 = 0.         !mg/L          |nitrate concentration
      real :: k_min_t = 0.       !1/day         |OrgN -> NH3 rate at temperature
      real :: k_nit1_t = 0.      !1/day         |NH3 -> NO2 rate at temperature
      real :: k_nit2_t = 0.      !1/day         |NO2 -> NO3 rate at temperature
      real :: v_no2_t = 0.       !m/day         |NO2 sink velocity at temperature
      real :: v_no3_t = 0.       !m/day         |NO3 sink velocity at temperature
      real :: v_nh3_t = 0.       !m/day         |NH3 sink velocity at temperature
      real :: v_set_t = 0.       !m/day         |OrgN settling velocity at temperature
      real :: dm_min = 0.        !mg            |OrgN -> NH3 transformed mass
      real :: dm_nit1 = 0.       !mg            |NH3 -> NO2 transformed mass
      real :: dm_nit2 = 0.       !mg            |NO2 -> NO3 transformed mass
      real :: f_set_orgn = 0.    !mg/day        |OrgN sink flux
      real :: f_nh3 = 0.         !mg/day        |NH3 sink flux
      real :: f_no2 = 0.         !mg/day        |NO2 sink flux
      real :: f_no3 = 0.         !mg/day        |NO3 sink flux
      real :: dm_set = 0.        !mg            |OrgN sink mass
      real :: dm_sink = 0.       !mg            |generic sink mass
      real :: m_before_sink = 0. !mg            |species mass before each sink step
      real :: sink_cap = 1.0     !none          |optional max sink fraction per day
      integer :: jres = -1       !none          |reservoir index matching iob
      integer :: ires = 0        !none          |counter for reservoir lookup
      logical :: is_res_obj = .false.
      logical :: jres_found = .false.
      logical, parameter :: dbg_res_run = .false.
      integer, parameter :: dbg_jres1 = -1
      integer, parameter :: dbg_jres2 = -1
      logical, save :: dbg_hdr_written = .false.
      logical, save :: warn_nonres_once = .false.
      logical, save :: warn_map_once = .false.
      real :: m_orgn_beg = 0.    !kg            |starting organic N mass
      real :: m_nh3_beg = 0.     !kg            |starting NH3 mass
      real :: m_no2_beg = 0.     !kg            |starting NO2 mass
      real :: m_no3_beg = 0.     !kg            |starting NO3 mass
      logical :: dbg_this = .false.
      

      !! if reservoir volume less than 1 m^3, set all nutrient levels to
      !! zero and perform no nutrient calculations
      if (wbody%flo < 1.e-6) then
        wbody = resz
        return
      end if

      !! if reservoir volume greater than 1 m^3, perform nutrient calculations
      if (time%mo >= wbody_prm%nut%ires1 .and. time%mo <= wbody_prm%nut%ires2) then
        psetlr = wbody_prm%nut%psetlr1
      else
        psetlr = wbody_prm%nut%psetlr2
      endif
      psolr = wbody_prm%nut%psolr

      !! n and p concentrations kg/m3 * kg/1000 t * 1000000 ppp = 1000
      conc_p = 1000. * wbody%sedp / wbody%flo
      conc_solp = 1000. * wbody%solp / wbody%flo
      
      !! new inputs thetn, thetap, conc_pmin, conc_nmin
      !! Ikenberry wetland eqs modified - not function of area - fraction of difference in concentrations
      iwst = ob(iob)%wst
      phosk = (conc_p - wbody_prm%nut%conc_pmin) * Theta(psetlr, wbody_prm%nut%theta_p, wst(iwst)%weat%tave)
      phosk = amin1 (phosk, 1.)
      phosk = max (phosk, 0.)
      phossolk = (conc_solp - wbody_prm%nut%conc_pmin) * Theta(psolr, wbody_prm%nut%theta_p, wst(iwst)%weat%tave)
      phossolk = amin1 (phossolk, 1.)
      phossolk = max (phossolk, 0.)

      !! remove nutrients from reservoir by settling - exclude soluble nutrients
      !! other part of equation 29.1.3 in SWAT manual
      !! phosphorus logic kept as in the original model
      wbody%solp = wbody%solp * (1. - phosk * wbody_prm%solp_stl_fr)
      wbody%sedp = wbody%sedp * (1. - phosk)

      !! process-based nitrogen kinetics:
      !! detention-time scaled reaction time (daily cap), temperature corrected by theta_n,
      !! and one-way reservoir -> bed sinks (no bed pools, no upward fluxes).
      tave = wst(iwst)%weat%tave
      v = wbody%flo
      qout = ht2%flo
      m_orgn_beg = wbody%orgn
      m_nh3_beg = wbody%nh3
      m_no2_beg = wbody%no2
      m_no3_beg = wbody%no3
      tau = v / max(qout, 1.e-6)
      tau_eff = tau * wbody_prm%nut%delT_cal
      t_react = min(1.0, max(0.0, tau_eff))

      !! area source fix:
      !! always use object connectivity area from reservoir.con
      is_res_obj = (trim(adjustl(ob(iob)%typ)) == "res")
      if (.not. is_res_obj .and. .not. warn_nonres_once) then
        warn_nonres_once = .true.
        write(9001,*) "WARNING(res_nutrient): non-res object type passed in (iob,typ)=", iob, trim(ob(iob)%typ), &
          " ; area-based reservoir sinks disabled for this call path."
      end if
      a0_m2 = max(1.0, ob(iob)%area_ha * 10000.0)
      beta = wbody_prm%nut%res_area_beta

      !! map object number to reservoir index for pvol/evol lookup
      jres = -1
      jres_found = .false.
      if (allocated(res_ob)) then
        do ires = lbound(res_ob,1), ubound(res_ob,1)
          if (res_ob(ires)%ob == iob) then
            jres = ires
            jres_found = .true.
            exit
          end if
        end do
      end if

      select case (nint(wbody_prm%nut%res_area_v0_opt))
      case (1)
        if (jres_found) then
          v0 = res_ob(jres)%pvol
        else
          v0 = v
        end if
      case (2)
        if (jres_found) then
          v0 = res_ob(jres)%evol
        else
          v0 = v
        end if
      case (3)
        v0 = v
      case default
        if (jres_found) then
          v0 = res_ob(jres)%pvol
        else
          v0 = v
        end if
      end select
      if (is_res_obj .and. .not. jres_found .and. .not. warn_map_once) then
        warn_map_once = .true.
        write(9001,*) "WARNING(res_nutrient): iob->jres mapping failed; using V0=V fallback. iob=", iob
      end if
      if (v0 <= 1.e-9) v0 = max(v, 1.0)

      v_eff = max(v, wbody_prm%nut%res_area_vmin)
      v0_eff = max(v0, wbody_prm%nut%res_area_vmin)
      area_m2 = a0_m2 * (v_eff / v0_eff) ** beta
      area_m2 = max(1.0, area_m2)
      area_m2 = min(area_m2, 2.0 * a0_m2)
      if (.not. is_res_obj) then
        area_m2 = 0.
      else
        if (area_m2 <= 1.e-6) then
          area_m2 = 1.0
        end if
      end if

      v_l = 1000. * v
      m_orgn = 1.e6 * max(0., wbody%orgn)
      m_nh3 = 1.e6 * max(0., wbody%nh3)
      m_no2 = 1.e6 * max(0., wbody%no2)
      m_no3 = 1.e6 * max(0., wbody%no3)

      k_min_t = max(0., Theta(wbody_prm%nut%res_min,  wbody_prm%nut%theta_n, tave))
      k_nit1_t = max(0., Theta(wbody_prm%nut%res_nit1, wbody_prm%nut%theta_n, tave))
      k_nit2_t = max(0., Theta(wbody_prm%nut%res_nit2, wbody_prm%nut%theta_n, tave))
      v_no2_t = max(0., Theta(wbody_prm%nut%res_no2_diff, wbody_prm%nut%theta_n, tave))
      v_no3_t = max(0., Theta(wbody_prm%nut%res_no3_diff, wbody_prm%nut%theta_n, tave))
      v_nh3_t = max(0., Theta(wbody_prm%nut%res_nh3_diff, wbody_prm%nut%theta_n, tave))
      v_set_t = max(0., Theta(wbody_prm%nut%res_orgn_settle, wbody_prm%nut%theta_n, tave))
      if (wbody_prm%nut%t_min_n > -900. .and. tave < wbody_prm%nut%t_min_n) then
        k_min_t = 0.
        k_nit1_t = 0.
        k_nit2_t = 0.
        v_no2_t = 0.
        v_no3_t = 0.
        v_nh3_t = 0.
        v_set_t = 0.
      end if

      !! OrgN -> NH3
      dm_min = m_orgn * (1. - exp(-k_min_t * t_react))
      dm_min = min(m_orgn, max(0., dm_min))
      m_orgn = m_orgn - dm_min
      m_nh3 = m_nh3 + dm_min

      !! NH3 -> NO2
      dm_nit1 = m_nh3 * (1. - exp(-k_nit1_t * t_react))
      dm_nit1 = min(m_nh3, max(0., dm_nit1))
      m_nh3 = m_nh3 - dm_nit1
      m_no2 = m_no2 + dm_nit1

      !! NO2 -> NO3
      dm_nit2 = m_no2 * (1. - exp(-k_nit2_t * t_react))
      dm_nit2 = min(m_no2, max(0., dm_nit2))
      m_no2 = m_no2 - dm_nit2
      m_no3 = m_no3 + dm_nit2

      !! one-way reservoir -> bed sinks using v(T) * A * C
      c_orgn = m_orgn / max(v_l, 1.e-6)
      c_nh3 = m_nh3 / max(v_l, 1.e-6)
      c_no2 = m_no2 / max(v_l, 1.e-6)
      c_no3 = m_no3 / max(v_l, 1.e-6)

      sink_cap = wbody_prm%nut%sink_fmax

      f_set_orgn = v_set_t * area_m2 * c_orgn * 1000.
      m_before_sink = m_orgn
      dm_set = min(m_orgn, max(0., f_set_orgn * t_react))
      if (sink_cap < 1.) dm_set = min(dm_set, max(0., sink_cap) * m_before_sink)
      m_orgn = m_orgn - dm_set

      f_nh3 = v_nh3_t * area_m2 * c_nh3 * 1000.
      m_before_sink = m_nh3
      dm_sink = min(m_nh3, max(0., f_nh3 * t_react))
      if (sink_cap < 1.) dm_sink = min(dm_sink, max(0., sink_cap) * m_before_sink)
      m_nh3 = m_nh3 - dm_sink

      f_no2 = v_no2_t * area_m2 * c_no2 * 1000.
      m_before_sink = m_no2
      dm_sink = min(m_no2, max(0., f_no2 * t_react))
      if (sink_cap < 1.) dm_sink = min(dm_sink, max(0., sink_cap) * m_before_sink)
      m_no2 = m_no2 - dm_sink

      f_no3 = v_no3_t * area_m2 * c_no3 * 1000.
      m_before_sink = m_no3
      dm_sink = min(m_no3, max(0., f_no3 * t_react))
      if (sink_cap < 1.) dm_sink = min(dm_sink, max(0., sink_cap) * m_before_sink)
      m_no3 = m_no3 - dm_sink

      dbg_this = (dbg_jres1 < 1 .and. dbg_jres2 < 1)
      dbg_this = dbg_this .or. (jres == dbg_jres1) .or. (jres == dbg_jres2)
      dbg_this = dbg_this .and. (time%day_mo == 1 .or. jres == dbg_jres1 .or. jres == dbg_jres2)
      if (dbg_res_run .and. dbg_this) then
        open(9101,file="debug_reservoir.csv",status="unknown",position="append")
        if (.not. dbg_hdr_written) then
          write(9101,'(a)') "stage,day,mo,yr,jres,iob,name,V_m3,Qout_m3,tau_d,t_react,A0_m2,A_m2,beta,V0_m3,orgn_beg_kg,orgn_end_kg,nh3_beg_kg,nh3_end_kg,no2_beg_kg,no2_end_kg,no3_beg_kg,no3_end_kg,dm_min_mg,dm_nit1_mg,dm_nit2_mg,F_orgn_mg_d,F_nh3_mg_d,F_no2_mg_d,F_no3_mg_d"
          dbg_hdr_written = .true.
        end if
        write(9101,*) "run,", time%day, ",", time%mo, ",", time%yrc, ",", jres, ",", iob, ",", trim(ob(iob)%name), ",", v, ",", qout, ",", &
          tau, ",", t_react, ",", a0_m2, ",", area_m2, ",", beta, ",", v0, ",", m_orgn_beg, ",", m_orgn/1.e6, ",", m_nh3_beg, ",", m_nh3/1.e6, ",", &
          m_no2_beg, ",", m_no2/1.e6, ",", m_no3_beg, ",", m_no3/1.e6, ",", dm_min, ",", dm_nit1, ",", dm_nit2, ",", f_set_orgn, ",", f_nh3, ",", f_no2, ",", f_no3
        close(9101)
      end if

      wbody%orgn = max(0., m_orgn / 1.e6)
      wbody%nh3 = max(0., m_nh3 / 1.e6)
      wbody%no2 = max(0., m_no2 / 1.e6)
      wbody%no3 = max(0., m_no3 / 1.e6)

      !! calculate chlorophyll-a and water clarity
      chlaco = 0.
      wbody%chla = 0.
      tpco = 1.e+6 * (wbody%solp + wbody%sedp) / (wbody%flo + ht2%flo)
      if (tpco > 1.e-4) then
        !! equation 29.1.6 in SWAT manual
        !chlaco = wbody_prm%nut%chlar * 0.551 * (tpco**0.76)
        wbody%chla = (wbody%flo + ht2%flo) * 1.e-6
      endif
      
      !! check nutrient masses greater than zero
      wbody%no3 = max (wbody%no3, 0.0)
      wbody%orgn = max (wbody%orgn, 0.0)
      wbody%sedp = max (wbody%sedp, 0.0)
      wbody%solp = max (wbody%solp, 0.0)
      wbody%chla = max (wbody%chla, 0.0)
      wbody%nh3 = max (wbody%nh3, 0.0)
      wbody%no2 = max (wbody%no2, 0.0)

      !! calculate amount of nutrients leaving reservoir
      ht2%no3 = wbody%no3 * ht2%flo / (wbody%flo + ht2%flo)
      ht2%orgn = wbody%orgn * ht2%flo / (wbody%flo + ht2%flo)
      ht2%sedp = wbody%sedp * ht2%flo / (wbody%flo + ht2%flo)
      ht2%solp = wbody%solp * ht2%flo / (wbody%flo + ht2%flo)
      ht2%chla = wbody%chla * ht2%flo / (wbody%flo + ht2%flo)
      ht2%nh3 = wbody%nh3 * ht2%flo / (wbody%flo + ht2%flo)
      ht2%no2 = wbody%no2 * ht2%flo / (wbody%flo + ht2%flo)
      
      !! remove nutrients leaving reservoir
      wbody%no3 = max(0.,wbody%no3 - ht2%no3) !No less than zero, Jaehak 2024
      wbody%orgn = max(0.,wbody%orgn - ht2%orgn)
      wbody%sedp = max(0.,wbody%sedp - ht2%sedp)
      wbody%solp = max(0.,wbody%solp - ht2%solp)
      wbody%chla = max(0.,wbody%chla - ht2%chla)
      wbody%nh3 = max(0.,wbody%nh3 - ht2%nh3)
      wbody%no2 = max(0.,wbody%no2 - ht2%no2)

      return
      end subroutine res_nutrient


