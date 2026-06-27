      subroutine bioreactor_read

      use input_file_module
      use hru_module
      use maximum_data_module

      implicit none

      character(len=80) :: titldum = ""
      character(len=80) :: header = ""
      character(len=512) :: line = ""
      character(len=40) :: name = ""
      character(len=80) :: description = ""
      integer :: eof = 0
      integer :: imax = 0
      integer :: i = 0
      logical :: i_exist
      integer :: ios = 0
      
      real :: k_base = 0.8
      real :: theta = 1.07
      real :: f_age = 0.8
      real :: f_carbon = 1.0
      real :: design_life = 10.0
      real :: min_eff = 0.0
      real :: max_eff = 0.85
      real :: bio_frac = 0.
      real :: bio_depth_m = 0.6
      real :: design_hrt_hr = 8.
      real :: porosity = 0.35
      real :: vmax_base = 0.
      real :: half_sat = 0.
      
      eof = 0
      imax = 0

      inquire(file=in_str%bioreactor_str, exist=i_exist)
      if (.not. i_exist) then
        allocate(bioreactor_db(0:0))
        db_mx%bioreactor = 0
        return
      end if

      do
        open(107, file=in_str%bioreactor_str)
        read(107,*,iostat=eof) titldum
        if (eof < 0) exit
        read(107,*,iostat=eof) header
        if (eof < 0) exit

        do while (eof == 0)
          read(107,'(A)',iostat=eof) line
          if (eof < 0) exit
          if (len_trim(line) == 0) cycle
          imax = imax + 1
        end do

        rewind(107)
        read(107,*,iostat=eof) titldum
        if (eof < 0) exit
        read(107,*,iostat=eof) header
        if (eof < 0) exit

        allocate(bioreactor_db(0:imax))
        do i = 1, imax
          read(107,'(A)',iostat=eof) line
          if (eof < 0) exit
          if (len_trim(line) == 0) cycle

          name = ""
          description = ""
          k_base = 0.8
          theta = 1.07
          f_age = 0.8
          f_carbon = 1.0
          design_life = 10.0
          min_eff = 0.0
          max_eff = 0.85
          bio_frac = 0.
          bio_depth_m = 0.6
          design_hrt_hr = 8.
          porosity = 0.35
          vmax_base = 0.
          half_sat = 0.

          read(line,*,iostat=ios) name, bio_frac, bio_depth_m, porosity, design_hrt_hr, &
                                  k_base, theta, f_age, f_carbon, design_life, &
                                  min_eff, max_eff, vmax_base, half_sat, description
          
          if (ios /= 0) then
            write(*,*) "Error reading bioreactor.str at line: ", line
            cycle
          end if

          bioreactor_db(i)%name = name
          bioreactor_db(i)%bio_frac = bio_frac
          bioreactor_db(i)%bio_depth_m = bio_depth_m
          bioreactor_db(i)%porosity = porosity
          bioreactor_db(i)%design_hrt_hr = design_hrt_hr
          bioreactor_db(i)%k_base = k_base
          bioreactor_db(i)%theta = theta
          bioreactor_db(i)%f_age = f_age
          bioreactor_db(i)%f_carbon = f_carbon
          bioreactor_db(i)%design_life = design_life
          bioreactor_db(i)%min_eff = min_eff
          bioreactor_db(i)%max_eff = max_eff
          bioreactor_db(i)%vmax_base = vmax_base
          bioreactor_db(i)%half_sat = half_sat
          bioreactor_db(i)%description = description
          
          ! Defaults for other fields in type
          bioreactor_db(i)%v_pore = 0.0
          bioreactor_db(i)%q_capacity = 0.0
          bioreactor_db(i)%length_m = 0.0
          bioreactor_db(i)%width_m = 0.0
        end do

        exit
      end do

      close(107)
      db_mx%bioreactor = imax

      return
      end subroutine bioreactor_read
