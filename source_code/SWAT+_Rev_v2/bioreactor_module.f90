      module bioreactor_module

      use hru_module
      use time_module
      use maximum_data_module
      use output_landscape_module
      use basin_module, only : bsn_cc

      implicit none
      real, external :: theta

      integer, save :: bio_unit = 8812
      logical, save :: bio_open = .false.

      contains

      subroutine bioreactor_assign_hru(j, source_tag)
        implicit none

        integer, intent(in) :: j
        character(len=*), intent(in) :: source_tag

        integer :: ibio
        integer :: idx
        character(len=40) :: name_req

        if (j <= 0 .or. j > size(hru)) return

        hru(j)%bio%is_configured = 0
        hru(j)%bio%db_idx = 0
        hru(j)%bio%prm = bioreactor_parameters()

        if (hru(j)%bio%on /= 1) return

        if (.not. allocated(bioreactor_db) .or. db_mx%bioreactor <= 0) then
          write (9001,*) "HRU", j, ": bioreactor requested in ", trim(source_tag), &
                         " but bioreactor.str has no records. Disabling bioreactor."
          hru(j)%bio%on = 0
          return
        end if

        name_req = adjustl(trim(hru(j)%bio%name))
        idx = 0
        if (name_req /= "" .and. name_req /= "null") then
          do ibio = 1, db_mx%bioreactor
            if (trim(bioreactor_db(ibio)%name) == trim(name_req)) then
              idx = ibio
              exit
            end if
          end do
        end if

        if (idx == 0) then
          idx = 1
          write (9001,*) "HRU", j, ': "', trim(name_req), &
                         '" not found in bioreactor.str. Switching to default.'
        end if

        hru(j)%bio%prm = bioreactor_db(idx)
        hru(j)%bio%is_configured = 1
        hru(j)%bio%db_idx = idx
      end subroutine bioreactor_assign_hru

      subroutine bioreactor_apply(j, temp_c, qtile_mm, tileno3_kg_ha)
        implicit none

        integer, intent(in) :: j
        real, intent(in) :: temp_c
        real, intent(inout) :: qtile_mm
        real, intent(inout) :: tileno3_kg_ha

        real, parameter :: eps = 1.e-12
        real, parameter :: day_to_year = 1.0 / 365.25

        real :: area_ha
        real :: bio_area_m2
        real :: bio_depth_m
        real :: reactive_volume_m3
        
        real :: br_inflo_m3_d
        real :: br_no3_in_kg_d
        
        real :: q_cap
        real :: q_diverted
        real :: q_bypass
        real :: mass_in_diverted
        real :: mass_bypass
        
        real :: storage_vol_total
        real :: no3_bio_total
        
        real :: y_age
        real :: k_eff
        real :: hrt_calc
        real :: no3_removed
        real :: no3_bio_reacted
        real :: removal_eff
        
        real :: f_lag
        real :: q_released
        real :: q_released_final
        real :: conc_bio
        real :: mass_out_treated
        
        real :: q_final
        real :: mass_final
        
        real :: in_no3_mg_l
        real :: out_no3_mg_l
        real :: c_0
        real :: vmax_t
        real :: k_corrected
        real :: vmax_corrected
        real :: r_eff
        real :: no3_removed_pot
        real :: r_mm

        if (j <= 0 .or. j > size(hru)) return
        if (hru(j)%bio%on /= 1) return
        if (hru(j)%bio%is_configured /= 1) call bioreactor_assign_hru(j, "runtime")
        if (hru(j)%bio%is_configured /= 1) return

        area_ha = max(0.0, hru(j)%area_ha)
        if (area_ha <= 0.0) return

        ! --- PRE-CALCULATION OF DIMENSIONS ---
        bio_area_m2 = max(0.0, hru(j)%bio%prm%bio_frac) * area_ha * 10000.0
        if (bio_area_m2 <= eps) then
          bio_area_m2 = max(0.0, hru(j)%bio%prm%length_m) * max(0.0, hru(j)%bio%prm%width_m)
        end if
        bio_depth_m = max(0.0, hru(j)%bio%prm%bio_depth_m)
        
        if (hru(j)%bio%prm%v_pore > eps) then
          reactive_volume_m3 = hru(j)%bio%prm%v_pore
        else
          reactive_volume_m3 = bio_area_m2 * bio_depth_m * max(0.0, hru(j)%bio%prm%porosity)
        end if

        ! --- PHASE A: HYDRAULIC INFLOW SEPARATION ---
        br_inflo_m3_d = max(0.0, qtile_mm) * area_ha * 10.0
        br_no3_in_kg_d = max(0.0, tileno3_kg_ha) * area_ha

        if (hru(j)%bio%prm%q_capacity > eps) then
          q_cap = hru(j)%bio%prm%q_capacity
        else
          q_cap = reactive_volume_m3 * 24.0 / max(eps, hru(j)%bio%prm%design_hrt_hr)
        end if

        q_diverted = min(br_inflo_m3_d, q_cap)
        q_bypass = max(0.0, br_inflo_m3_d - q_diverted)

        if (br_inflo_m3_d > eps) then
          mass_in_diverted = br_no3_in_kg_d * (q_diverted / br_inflo_m3_d)
        else
          mass_in_diverted = 0.0
        end if
        mass_bypass = max(0.0, br_no3_in_kg_d - mass_in_diverted)

        ! --- PHASE B: STATE UPDATE (MIXING) ---
        storage_vol_total = hru(j)%bio%storage_vol + q_diverted
        no3_bio_total = hru(j)%bio%no3_bio + mass_in_diverted

        ! --- PHASE C: KINETIC DECAY (THE SINK) ---
        ! Media Age Logic
        y_age = 1.0 - (1.0 - hru(j)%bio%prm%f_age) * (hru(j)%bio%age_yr / max(eps, hru(j)%bio%prm%design_life))
        if (hru(j)%bio%age_yr > hru(j)%bio%prm%design_life) hru(j)%bio%age_yr = 0.0

        ! Adjusted Reaction Rate / apparent k_eff
        removal_eff = 0.0
        no3_removed = 0.0
        k_eff = 0.0

        if (temp_c > 0.0) then
          k_corrected = hru(j)%bio%prm%k_base * (hru(j)%bio%prm%theta**(temp_c - 20.0)) * y_age * hru(j)%bio%prm%f_carbon
          vmax_corrected = hru(j)%bio%prm%vmax_base * (hru(j)%bio%prm%theta**(temp_c - 20.0)) * y_age * hru(j)%bio%prm%f_carbon

          select case (bsn_cc%mm_equation)
          case (0)
            ! First-Order Denitrification (Default)
            k_eff = k_corrected
            removal_eff = 1.0 - exp(-k_eff * (hrt_calc / 24.0))
            no3_removed = no3_bio_total * removal_eff

          case (1)
            ! Zero-Order Denitrification
            r_eff = k_corrected
            if (no3_bio_total > eps) then
              no3_removed_pot = r_eff * (hrt_calc / 24.0) * storage_vol_total * 0.001
              no3_removed = min(no3_bio_total, no3_removed_pot)
              removal_eff = no3_removed / no3_bio_total
            end if

          case (2)
            ! Michaelis-Menten Zero-Order Denitrification
            if (no3_bio_total > eps .and. storage_vol_total > eps) then
              c_0 = no3_bio_total / (storage_vol_total * 0.001)
              r_mm = vmax_corrected * c_0 / (hru(j)%bio%prm%half_sat + c_0)
              no3_removed_pot = r_mm * (hrt_calc / 24.0) * storage_vol_total * 0.001
              no3_removed = min(no3_bio_total, no3_removed_pot)
              removal_eff = no3_removed / no3_bio_total
            end if

          case (3)
            ! Michaelis-Menten First-Order Denitrification (Corrected pseudo-first-order)
            if (no3_bio_total > eps .and. storage_vol_total > eps) then
              c_0 = no3_bio_total / (storage_vol_total * 0.001)
              k_eff = vmax_corrected / (hru(j)%bio%prm%half_sat + c_0)
              removal_eff = 1.0 - exp(-k_eff * (hrt_calc / 24.0))
              no3_removed = no3_bio_total * removal_eff
            end if

          case default
            ! Fallback to First-Order (default bsn_cc%mm_equation = 0)
            k_eff = k_corrected
            removal_eff = 1.0 - exp(-k_eff * (hrt_calc / 24.0))
            no3_removed = no3_bio_total * removal_eff
          end select

          ! Apply user-defined caps from bioreactor.str only if above freezing
          removal_eff = max(hru(j)%bio%prm%min_eff, min(hru(j)%bio%prm%max_eff, removal_eff))
          no3_removed = no3_bio_total * removal_eff
        else
          removal_eff = 0.0
          no3_removed = 0.0
        end if
        
        no3_bio_reacted = max(0.0, no3_bio_total - no3_removed)

        ! --- PHASE D: HYDRAULIC LAG & DISCHARGE ---
        f_lag = 1.0 - exp(-24.0 / max(eps, hrt_calc))
        q_released = storage_vol_total * f_lag

        ! Physical Capacity Check
        if ((storage_vol_total - q_released) > (reactive_volume_m3 + eps)) then
          q_released_final = storage_vol_total - reactive_volume_m3
        else
          q_released_final = q_released
        end if

        ! Calculate Concentration and Mass leaving
        if (storage_vol_total > eps) then
          conc_bio = no3_bio_reacted / storage_vol_total
        else
          conc_bio = 0.0
        end if
        mass_out_treated = q_released_final * conc_bio

        ! --- PHASE E: FINAL OUTPUT & CARRYOVER ---
        q_final = q_bypass + q_released_final
        mass_final = mass_bypass + mass_out_treated

        ! Final Units Conversion for HRU Tile flow
        qtile_mm = q_final / (10.0 * area_ha)
        tileno3_kg_ha = mass_final / area_ha

        ! Update State Variables for tomorrow
        hru(j)%bio%storage_vol = max(0.0, storage_vol_total - q_released_final)
        hru(j)%bio%no3_bio = max(0.0, no3_bio_reacted - mass_out_treated)
        hru(j)%bio%age_yr = hru(j)%bio%age_yr + day_to_year

        ! Cleanup
        if (hru(j)%bio%no3_bio < 1.e-12) hru(j)%bio%no3_bio = 0.0
        if (hru(j)%bio%storage_vol < 1.e-9) hru(j)%bio%storage_vol = 0.0

        ! Diagnostics / Output mapping
        if (br_inflo_m3_d > eps) then
          in_no3_mg_l = br_no3_in_kg_d / (br_inflo_m3_d * 0.001)
        else
          in_no3_mg_l = 0.0
        end if
        if (q_final > eps) then
          out_no3_mg_l = mass_final / (q_final * 0.001)
        else
          out_no3_mg_l = 0.0
        end if

        hru(j)%bio%in_flow_m3_d = br_inflo_m3_d
        hru(j)%bio%diverted_flow_m3_d = q_diverted
        hru(j)%bio%released_flow_m3_d = q_released_final
        hru(j)%bio%bypass_flow_m3_d = q_bypass
        hru(j)%bio%in_load_kg_d = br_no3_in_kg_d
        hru(j)%bio%out_load_kg_d = mass_final
        hru(j)%bio%removed_load_kg_d = no3_removed
        hru(j)%bio%k_eff_day = k_eff
        hru(j)%bio%removal_frac = no3_removed / max(eps, no3_bio_total)
        hru(j)%bio%hrt_hr = hrt_calc

        if (allocated(bio_d)) then
          bio_d(j)%in_flow = br_inflo_m3_d
          bio_d(j)%treat_in = q_diverted
          bio_d(j)%treat_out = q_released_final
          bio_d(j)%bypass = q_bypass
          bio_d(j)%overflow = hru(j)%bio%storage_vol
          bio_d(j)%in_load = br_no3_in_kg_d
          bio_d(j)%out_load = mass_final
          bio_d(j)%removed_load = no3_removed
          bio_d(j)%temp_c = temp_c
          bio_d(j)%no3_in_mg_l = in_no3_mg_l
          bio_d(j)%no3_out_mg_l = out_no3_mg_l
          bio_d(j)%hrt_hr = hrt_calc
          bio_d(j)%removal_frac = hru(j)%bio%removal_frac
        end if

      end subroutine bioreactor_apply
      
      end module bioreactor_module
