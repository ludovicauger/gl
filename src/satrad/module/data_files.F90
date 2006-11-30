MODULE DATA_FILES
USE PARKIND1  ,ONLY : JPIM     ,JPRB 
! Rose Munro (July 97) Filename declaration for all satellite series 
! Matt Szyndel (Mar 2005) Add MTSAT, FY-2
       USE PARAM_1DVAR, ONLY :JPTSERIES 

      CHARACTER (LEN=10), PARAMETER :: SIGMA_FILE  = 'sigmab.dat'       ! COMFILES
      CHARACTER (LEN=10), PARAMETER :: CORREL_FILE = 'correl.dat'

      CHARACTER (LEN=16), PARAMETER :: RMTBERR_FILE(JPTSERIES) = &
     (/ 'rmtberr_noaa.dat',&
        'rmtberr_ssmi.dat',&
        'rmtberr_meto.dat',&
        'rmtberr_goes.dat',&
        'rmtberr__gms.dat',&
        'rmtberr__fy2.dat',&
        'dummy___noseries',&
        'dummy___noseries',&
        'dummy___noseries',&
        'dummy___noseries',&
        'dummy___noseries',&
        'dummy___noseries',&
        'dummy___noseries',&
        'dummy___noseries',&
        'rmtberr_mtst.dat',&
        'dummy___noseries',&
        'dummy___airs.dat' /)
      CHARACTER (LEN=15), PARAMETER :: CSTLIM_FILE(JPTSERIES) = & 
     (/ 'cstlim_noaa.dat',&
        'cstlim_ssmi.dat',&
        'cstlim_meto.dat',&
        'cstlim_goes.dat',&
        'cstlim__gms.dat',&
        'cstlim__fy2.dat',&
        'dummy__noseries',&
        'dummy__noseries',&
        'dummy__noseries',&
        'dummy__noseries',&
        'dummy__noseries',&
        'dummy__noseries',&
        'dummy__noseries',&
        'dummy__noseries',&
        'cstlim_mtst.dat',&
        'dummy__noseries',&
        'dummy__airs.dat' /)
      CHARACTER (LEN=17), PARAMETER :: CHANSPEC_FILE(JPTSERIES) = &
     (/ 'chanspec_noaa.dat',&
        'chanspec_ssmi.dat',&
        'chanspec_meto.dat',&
        'chanspec_goes.dat',&
        'chanspec__gms.dat',&
        'chanspec__fy2.dat',&
        'dummy____noseries',&
        'dummy____noseries',&
        'dummy____noseries',&
        'dummy____noseries',&
        'dummy____noseries',&
        'dummy____noseries',&
        'dummy____noseries',&
        'dummy____noseries',&
        'chanspec_mtst.dat',&
        'dummy____noseries',&
        'dummy____airs.dat' /)
      CHARACTER (LEN=13), PARAMETER :: BCOR_FILE(JPTSERIES) = &
     (/ 'bcor_noaa.dat',&
        'bcor_ssmi.dat',&
        'bcor_meto.dat',&
        'bcor_goes.dat',&
        'bcor__gms.dat',& 
        'bcor__fy2.dat',&
        'dummynoseries',&
        'dummynoseries',&
        'dummynoseries',&
        'dummynoseries',&
        'dummynoseries',&
        'dummynoseries',&
        'dummynoseries',&
        'dummynoseries',&
        'bcor_mtst.dat',&
        'dummynoseries',&
        'bcor_airs.dat' /)
END MODULE DATA_FILES

