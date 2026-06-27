      subroutine res_read_nut
      
      use input_file_module
      use maximum_data_module
      use reservoir_data_module

!!    ~ ~ ~ PURPOSE ~ ~ ~
!!    this subroutine reads data from the lake water quality input file (.lwq).
!!    This file contains data related to initial pesticide and nutrient levels
!!    in the lake/reservoir and transformation processes occurring within the 
!!    lake/reservoir. Data in the lake water quality input file is assumed to
!!    apply to all reservoirs in the watershed.    

      implicit none
      
      character (len=80) :: titldum = ""  !             |title of file
      character (len=80) :: header = "" !             |header of file
      integer :: eof = 0                !             |end of file
      integer :: imax = 0               !             |determine max number for array (imax) and total number in file
      logical :: i_exist                !none         |check to determine if file exists
      integer :: ires = 0               !none         |counter
      
      eof = 0
      imax = 0

      inquire (file=in_res%nut_res,exist=i_exist)
      if (.not. i_exist .or. in_res%nut_res == "null") then
        allocate (res_nut(0:0))
      else
      do
        open (105,file=in_res%nut_res)
        read (105,*,iostat=eof) titldum
        if (eof < 0) exit
        read (105,*,iostat=eof) header
        if (eof < 0) exit
          do while (eof == 0)
            read (105,*,iostat=eof) titldum
            if (eof < 0) exit
            imax = imax + 1
          end do   
          
        db_mx%res_nut = imax
        
        allocate (res_nut(0:imax))
        rewind (105)
        read (105,*,iostat=eof) titldum
        if (eof < 0) exit
        read (105,*,iostat=eof) header
        if (eof < 0) exit
          
        do ires = 1, imax
          read (105,'(a)',iostat=eof) titldum
          if (eof < 0) exit
          ! read the known standard fields first
          read (titldum,*,iostat=eof) res_nut(ires)%name, res_nut(ires)%ires1, res_nut(ires)%ires2, &
             res_nut(ires)%nsetlr1, res_nut(ires)%nsetlr2, res_nut(ires)%psetlr1, res_nut(ires)%psetlr2, &
             res_nut(ires)%nsolr, res_nut(ires)%psolr, res_nut(ires)%theta_n, res_nut(ires)%theta_p, &
             res_nut(ires)%conc_nmin, res_nut(ires)%conc_pmin
          ! attempt to read new optional fields
          read (titldum,*,iostat=eof) res_nut(ires)%name, res_nut(ires)%ires1, res_nut(ires)%ires2, &
             res_nut(ires)%nsetlr1, res_nut(ires)%nsetlr2, res_nut(ires)%psetlr1, res_nut(ires)%psetlr2, &
             res_nut(ires)%nsolr, res_nut(ires)%psolr, res_nut(ires)%theta_n, res_nut(ires)%theta_p, &
             res_nut(ires)%conc_nmin, res_nut(ires)%conc_pmin, &
             res_nut(ires)%delT_cal, res_nut(ires)%res_area_beta, res_nut(ires)%res_area_v0_opt, &
             res_nut(ires)%res_area_vmin, res_nut(ires)%res_min, res_nut(ires)%res_nit1, res_nut(ires)%res_nit2, &
             res_nut(ires)%res_no2_diff, res_nut(ires)%res_no3_diff, res_nut(ires)%res_nh3_diff, &
             res_nut(ires)%res_orgn_settle, res_nut(ires)%t_min_n, res_nut(ires)%sink_fmax
          eof = 0 ! Ignore EOF on the optional read
        end do
        exit
      enddo
      endif
      close(105)
      
      !! convert units
      do ires = 1, imax
        res_nut(ires)%psetlr1 = res_nut(ires)%psetlr1 / 365.         !m/yr -> m/day
        res_nut(ires)%psetlr2 = res_nut(ires)%psetlr2 / 365.
        res_nut(ires)%nsetlr1 = res_nut(ires)%nsetlr1 / 365.
        res_nut(ires)%nsetlr2 = res_nut(ires)%nsetlr2 / 365.
        res_nut(ires)%nsolr = res_nut(ires)%nsolr / 365.
        res_nut(ires)%psolr = res_nut(ires)%psolr / 365.
      end do

      return
      end subroutine res_read_nut