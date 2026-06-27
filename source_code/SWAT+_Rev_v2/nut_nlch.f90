      subroutine nut_nlch
      
!!    ~ ~ ~ PURPOSE ~ ~ ~
!!    this subroutine simulates the loss of nitrate via surface runoff, 
!!    lateral flow, tile flow, and percolation out of the profile

!!    ~ ~ ~ INCOMING VARIABLES ~ ~ ~
!!    name        |units         |definition
!!    ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
!!    nperco      |none          |nitrate percolation coefficient (0-1)
!!                               |0:concentration of nitrate in surface runoff
!!                               |  is zero
!!                               |1:surface runoff has same concentration of
!!                               |  nitrate as percolate
!!    surfq(:)    |mm H2O        |surface runoff generated on day in HRU
!!    ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~

!!    ~ ~ ~ OUTGOING VARIABLES ~ ~ ~
!!    name        |units         |definition
!!    ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
!!    ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~

!!    ~ ~ ~ LOCAL DEFINITIONS ~ ~ ~
!!    name        |units         |definition
!!    ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~
!!    ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~ ~

!!    ~ ~ ~ SUBROUTINES/FUNCTIONS CALLED ~ ~ ~
!!    Intrinsic: Exp, Max, Min

!!    ~ ~ ~ ~ ~ ~ END SPECIFICATIONS ~ ~ ~ ~ ~ ~

      use basin_module
      use organic_mineral_mass_module
      use hru_module, only : hru, latno3, percn, surqno3, tileno3, surfq, ihru, qtile, gwsoiln
      use gwflow_module, only : gw_soil_flag,gw_solute_flag,hru_soil
      use soil_module
      
      implicit none 

      integer :: j = 0     !none          |HRU number
      integer :: jj = 0    !none          |counter 
      integer :: jlo = 0   !none          |counter for taking tile no3 from lower layers
      real :: sro = 0.     !mm H2O        |surface runoff 
      real :: ssfnlyr = 0. !kg N/ha       |nitrate transported in lateral flow from layer
      real :: percnlyr = 0.  !kg N/ha       |nitrate leached to next lower layer with
                           !              |percolation
      real :: vv = 0.      !mm H2O        |water mixing with nutrient in layer
      real :: vno3 = 0.    !              |
      real :: co = 0.      !kg N/mm       |concentration of nitrate in solution
      real :: ww = 0.      !varies        |variable to hold intermediate calculation
      real :: tileno3_lyr = 0. !kg N/ha   |nitrate transported in tile flow from layer
      real :: total_no3_removed = 0.
      real :: scale = 1.0
      real :: surqno3_lyr = 0.

      j = ihru

      
      !rtb gwflow: add nitrate mass transferred to soil profile from the aquifer
      if (gw_soil_flag == 1 .and. gw_solute_flag == 1) then
        do jj = 1, soil(j)%nly
          soil1(j)%mn(jj)%no3 = soil1(j)%mn(jj)%no3 + hru_soil(j,jj,1) !kg/ha
          gwsoiln(j) = gwsoiln(j) + hru_soil(j,jj,1) !HRU total
        enddo
      endif
      
      percnlyr = 0.
      tileno3(j) = 0.

      do jj = 1, soil(j)%nly

        !! add nitrate leached from layer above
        soil1(j)%mn(jj)%no3 = soil1(j)%mn(jj)%no3 + percnlyr
        if (soil1(j)%mn(jj)%no3 < 1.e-6) soil1(j)%mn(jj)%no3 = 0.0

        !! determine concentration of nitrate in mobile water
        if (jj == 1) then
          sro = surfq(j)
        else
          sro = 0.
        end if
        vv = soil(j)%ly(jj)%prk + sro + soil(j)%ly(jj)%flat + soil(j)%ly(jj)%tileq + 1.e-10
        
        ww = -vv / ((1. - soil(j)%anion_excl) * soil(j)%phys(jj)%ul)
        if (ww < -80.0) then   ! This check was added to prevent gfortran aborting on the Exp(ww) function below.
          ww = -80.0
        endif
        vno3 = soil1(j)%mn(jj)%no3 * (1. - Exp(ww))
        co = Max(vno3 / vv, 0.)     !kg/ha/mm (if * 100 = ppm)

        !! calculate raw NO3 removals
        if (jj == 1) then
          surqno3_lyr = surfq(j) * hru(j)%nut%nperco * co
        else
          surqno3_lyr = 0.
        endif
        
        tileno3_lyr = co * hru(j)%nut%nperco_lchtile * soil(j)%ly(jj)%tileq
        ssfnlyr = co * hru(j)%nut%nperco_lat * soil(j)%ly(jj)%flat
        percnlyr = co * soil(j)%ly(jj)%prk
        
        !! check mass balance and scale if necessary
        total_no3_removed = surqno3_lyr + tileno3_lyr + ssfnlyr + percnlyr
        
        if (total_no3_removed > 1.e-6) then
          scale = min(1.0, vno3 / total_no3_removed)
          scale = min(scale, soil1(j)%mn(jj)%no3 / total_no3_removed)
          
          surqno3_lyr = surqno3_lyr * scale
          tileno3_lyr = tileno3_lyr * scale
          ssfnlyr = ssfnlyr * scale
          percnlyr = percnlyr * scale
        end if
        
        !! update HRU-level accumulations and soil pool
        if (jj == 1) surqno3(j) = surqno3_lyr
        tileno3(j) = tileno3(j) + tileno3_lyr
        latno3(j) = latno3(j) + ssfnlyr
        
        soil1(j)%mn(jj)%no3 = soil1(j)%mn(jj)%no3 - surqno3_lyr - tileno3_lyr - ssfnlyr - percnlyr
        soil1(j)%mn(jj)%no3 = max(0.0, soil1(j)%mn(jj)%no3)
        ! print*, "in nut_nlch", jj, soil1(j)%mn(jj)%no3, percnlyr
        
        !! last layer leaches from soil profile
        if (jj == soil(j)%nly) then
          percn(j) = percnlyr
        end if
      end do
      
      !nloss = (2.18 * hru(j)%topo%dis_stream - 8.63) / 100.
      !nloss = Max(0.,nloss)
      !nloss = Amin1(1.,nloss)
      !latno3(j) = (1. - nloss) * latno3(j)

      return
      end subroutine nut_nlch