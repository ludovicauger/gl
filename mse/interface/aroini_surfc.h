INTERFACE
      SUBROUTINE AROINI_SURFC(KSV,KSWB, &
                              PCO2, PMU0, PDIR_ALB, PSCA_ALB, PEMIS, PTSRAD, PSW_BANDS, &
                              OMCC03, PITM, LDOUT )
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
USE MODD_IO_SURF_ARO, ONLY : NGPTOT, NPROMA, NBLOCKTOT, NGPTOT_CAP, &
                           & SURFEX_FIELD_BUF_RESET,                &
                           & SURFEX_FIELD_BUF_DEALLOC,              &
                           & SURFEX_FIELD_BUF_DUMP,                 &
                           & YSURFEX_CACHE_IN,                      &
                           & LFMWRIT, LFMREAD,                      &
                           & NDATE_IN, XTIME_IN
USE MODD_FROMMPA,  ONLY   : CSV_MSE, NSV_CHEMBEG_MSE, NSV_CHEMEND_MSE, &
                            NSV_AERBEG_MSE, NSV_AEREND_MSE,            &
                            NSV_SLTBEG_MSE, NSV_SLTEND_MSE,            &
                            NSV_DSTBEG_MSE, NSV_DSTEND_MSE,            &
                            NSV_DSTDEPBEG_MSE, NSV_DSTDEPEND_MSE,      &
                            NSV_CO2_MSE
USE MODD_SURF_ATM,   ONLY : LCPL_ESM
USE MODI_GET_FRAC_n
USE MODI_READ_ALL_NAMELISTS
USE MODI_INI_CSTS
!
USE MODI_INI_SUN
USE MODI_INI_SW_SETUP
!
IMPLICIT NONE
!
!*       0.1   Declarations of arguments
!              -------------------------
!
INTEGER(KIND=JPIM),  INTENT(IN)    :: KSV        ! number of passiv scalars 
                                                 !for chemical scheme
INTEGER(KIND=JPIM),  INTENT(IN)    :: KSWB       ! number of SW bands
REAL(KIND=JPRB),     INTENT(IN)    :: PCO2       ! CO2 concentration (kg/kg)
REAL(KIND=JPRB),     INTENT(IN),   DIMENSION(NGPTOT)      :: PMU0      ! cos of zenithal angle at t  +dt
REAL(KIND=JPRB),     INTENT(OUT),  DIMENSION(NGPTOT,KSWB) :: PDIR_ALB  ! direct albedo for each band
REAL(KIND=JPRB),     INTENT(OUT),  DIMENSION(NGPTOT,KSWB) :: PSCA_ALB  ! diffuse albedo for each band
REAL(KIND=JPRB),     INTENT(OUT),  DIMENSION(NGPTOT)      :: PEMIS     ! emissivity
REAL(KIND=JPRB),     INTENT(OUT),  DIMENSION(NGPTOT)      :: PTSRAD    ! radiative temperature
REAL(KIND=JPRB),     INTENT(IN),   DIMENSION(KSWB)        :: PSW_BANDS ! centers of spectral bands
REAL(KIND=JPRB),     INTENT(OUT),  DIMENSION(NGPTOT)      :: PITM      ! land-sea mask
LOGICAL,             INTENT(IN)    :: OMCC03    ! Oceanic variables are given by the coupler
LOGICAL,             INTENT(IN), OPTIONAL :: LDOUT

END SUBROUTINE
END INTERFACE

