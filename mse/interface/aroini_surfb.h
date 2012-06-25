INTERFACE
      SUBROUTINE AROINI_SURFB(KYEAR, KMONTH, KDAY, KSSSSS, PLOCEN, PSTRET, CDSUFF)
      USE PARKIND1, ONLY : JPRB, JPIM
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK
!     #######################################################
!
!!****  *INI_SURF* - routine to initialize externalised surface things for AROME
!!
!!    PURPOSE
!!    -------
!!
!!**  METHOD
!!    ------
!!
!!    EXTERNAL
!!    --------
!!
!!
!!    IMPLICIT ARGUMENTS
!!    ------------------
!!
!!    REFERENCE
!!    ---------
!!
!!
!!    AUTHOR
!!    ------
!!	S.Malardel   *Meteo France*	
!!
!!    MODIFICATIONS
!!    -------------
!!      Original    02/2004
!!      A.Alias     06/2007 - setup for ARPEGE (Gaussian Grid)
!!      A.Alias     09/2007 - arguments added to AROINI_SURF (KULOUT/PLOCEN/PSTRET)
!!      Y.Seity     01/2008 - add consistency checks for date
!!      Y.Seity     09/2008 - modifications for DUSTS
!!      A.Alias     04/2008 - init surface file is from now in FA format for a ARPEGE run
!!      Y.Seity     10/2009 - Add missed deallocations
!!     R. El Khatib 06/2010 - CDSURFEX_FNAME
!!     P.Marguinaud 07/2010 - Read only for NBLOCK==1 and distribute on other procs
!!     P.Marguinaud 08/2010 - Cleaning
!!     P.Marguinaud 09/2010 - Broadcast small parameters
!!     A.Voldoire   12/2010 - test on PLOCEN fixed and CALL FLUSH added
!!     A.Alias      12/2010 - Modification to deal with FA file for ALADIN
!!     B.Decharme   12/2010 - Put Earth System Model key into SURFEX
!!     A.Alias      06/2011 - Bugfix : no open of file .des when LLFA
!!     P.Marguinaud 07/2001 - Use YSURFEX_CACHE_IN
!-------------------------------------------------------------------------------
!
!*       0.    DECLARATIONS
!              ------------
!
!
!
!
USE MODD_SURF_PAR,   ONLY   : XUNDEF
!
USE MODD_IO_SURF_ARO, ONLY : COUT,                                &
                           & CFILE, CFILETYPE, COUTFILE,          &
                           & LGAUSS, NGPTOTG,                     &
                           & NIU, NJU, NIB, NJB, NIE, NJE, NI, NJ,&
                           & NEXTI, NEXTJ, NGPTOT, NPROMA,        &
                           & NBLOCKTOT, NMASDEV,                  &
                           & NDESINFM,NDESOUTFM,XLON0,XRPK,XBETA, &
                           & NGPTOT_CAP,MYPROC,                   &
                           & SURFEX_FIELD_TIME,                   &
                           & SURFEX_FIELD_BUF_RESET,              &
                           & SURFEX_FIELD_BUF_DEALLOC,            &
                           & SURFEX_MPI_XCHG,                     &
                           & SURFEX_FIELD_BUF_READ_MISC,          &
                           & SURFEX_FIELD_BUF_CACHE,              &
                           & SURFEX_FIELD_BUF_GET,                &
                           & SURFEX_FIELD_BUF_DUMP,               &
                           & YSURFEX_CACHE_IN,                    &
                           & LFMWRIT, LFMREAD,                    &
                           & NDATE_IN, XTIME_IN
USE MODD_IO_SURF_FA, ONLY : NUNIT_FA, IVERBFA, CDNOMC, CFILEIN_FA
USE MODI_GET_FRAC_n
USE MODI_READ_ALL_NAMELISTS
USE MODI_INI_CSTS
!
USE MODI_FMREAD
USE MODI_FMWRIT
!
USE MODI_INI_SUN
USE MODI_INI_SW_SETUP
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER(KIND=JPIM),  INTENT(IN)    :: KYEAR      ! Current Year
INTEGER(KIND=JPIM),  INTENT(IN)    :: KMONTH     ! Current Month
INTEGER(KIND=JPIM),  INTENT(IN)    :: KDAY       ! Current Day 
INTEGER(KIND=JPIM),  INTENT(IN)    :: KSSSSS     ! Number of seconds since 0 TU
REAL(KIND=JPRB),     OPTIONAL, INTENT(IN) :: PLOCEN    ! Longitude of the pole of stretching
REAL(KIND=JPRB),     OPTIONAL, INTENT(IN) :: PSTRET    ! Stretching factor
CHARACTER(LEN=16),   OPTIONAL, INTENT(IN) :: CDSUFF (:)

END SUBROUTINE
END INTERFACE
