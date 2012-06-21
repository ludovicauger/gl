! Rose Munro (July 97) Filename declaration for all satellite series 

      CHARACTER (LEN=10), PARAMETER :: SIGMA_FILE  = 'sigmab.dat'       ! COMFILES
      CHARACTER (LEN=10), PARAMETER :: CORREL_FILE = 'correl.dat'

      CHARACTER (LEN=16), PARAMETER :: RMTBERR_FILE(JPTSERIES) = 
     *(/ 'rmtberr_noaa.dat',
     *   'rmtberr_dmsp.dat',
     *   'rmtberr_meto.dat',
     *   'rmtberr_goes.dat',
     *   'rmtberr__gms.dat' /)
      CHARACTER (LEN=15), PARAMETER :: CSTLIM_FILE(JPTSERIES) = 
     *(/ 'cstlim_noaa.dat',
     *   'cstlim_dmsp.dat',
     *   'cstlim_meto.dat',
     *   'cstlim_goes.dat',
     *   'cstlim__gms.dat' /)
      CHARACTER (LEN=17), PARAMETER :: CHANSPEC_FILE(JPTSERIES) = 
     *(/ 'chanspec_noaa.dat',
     *   'chanspec_dmsp.dat',
     *   'chanspec_meto.dat',
     *   'chanspec_goes.dat',
     *   'chanspec__gms.dat' /)
      CHARACTER (LEN=13), PARAMETER :: BCOR_FILE(JPTSERIES) = 
     *(/ 'bcor_noaa.dat',
     *   'bcor_dmsp.dat',
     *   'bcor_meto.dat',
     *   'bcor_goes.dat',
     *   'bcor__gms.dat' /)

