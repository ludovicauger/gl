SUBROUTINE MWAVE_PUT(KLEN, YD_MWAVE_RAD)

!*****MWAVE_PUT* - 4D-VAR RAIN ASSIMILATION 

!     P. Bauer, P. Lopez, D. Salmond   ECMWF    Aug 2006

!     PURPOSE.
!     -------
!     PUT BRIGHTNESS TEMPERATURES FROM GRID-POINT SPACE TO ODB

!**   INTERFACE.
!**   ---------
!**   *CALL* * MWAVE_PUT()*  (FROM GP_MODEL)

!        Explicit arguments :
!        --------------------

!     AUTHOR: Deborah Salmond
!     DATE  : 01-08-2006

!     Modifications :
!     23 April 2008   A. Geer   Extension to multiple sensors
!     01 Oct   2008   A. Geer   Tidy up 
!     10 June  2009   A. Geer   Polarisation differences stored; per-channel
!                               status flag; passive mode enabled
!     01-Nov-2009   Anne Fouilloux  Obs to grid point mapping now in ODB
!     16-Dec-2009   F. Karbou  Allow surface emissivity handling
!     21-Sep-2010   A. Geer      All-sky AMSU-A
!     11-Jan-2012   Alan Geer    All-sky operator now works from HOP not CALLPAR
!     01-feb-2013   F Baordo    EMIS_RTIN/EMIS_RTOUT/EMIS_RTRET enabled 

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMCT0   , ONLY : LSCREEN, LIFSTRAJ
USE YOMVAR   , ONLY : NUPTRA, MUPTRA, LMONITOR_OBSTATFC
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMEV  , ONLY : NR1EVENT
USE YOMMWAVE , ONLY : N_SATSENS, MWAVE_ID, MWAVE_OK,&
     & MWAVE_SERIOUS, MWAVE_REJECTOBS,&
     & MWAVE_RAD_TYPE, CLDBIT_SHIFT
USE VARNO_MODULE, ONLY : VARNO
USE PARMWAVE , ONLY : NMAX_CHAN, IMWAVE_P_OBS, IMWAVE_P_SIM, &
     & IMWAVE_RWP, IMWAVE_TCIW, IMWAVE_SWP, IMWAVE_CFRAC, IMWAVE_RAIN_SFC, &
     & IMWAVE_SNOW_SFC, IMWAVE_TCLW, IMWAVE_TCWV, IMWAVE_THETA700, &
     & IMWAVE_THETASFC, IMWAVE_UTH     

IMPLICIT NONE

TYPE(MWAVE_RAD_TYPE), INTENT(INOUT) :: YD_MWAVE_RAD (:)
INTEGER(KIND=JPIM), INTENT(IN) :: KLEN

INTEGER(KIND=JPIM) :: JOBS
INTEGER(KIND=JPIM) :: IVNM, ICHAN, JBODY, IBODY, ICH
INTEGER(KIND=JPIM) :: ICMBDY
INTEGER(KIND=JPIM) :: ISAT
LOGICAL :: LLMWAVE_OK
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcobs.func.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('MWAVE_PUT',0,ZHOOK_HANDLE)

IF ( N_SATSENS == 0 ) THEN
  IF (LHOOK) CALL DR_HOOK('MWAVE_PUT',1,ZHOOK_HANDLE)
  RETURN
ENDIF

DO JOBS = 1,KLEN

  ISAT = YD_MWAVE_RAD(JOBS) % ISAT

  ! Certain error conditions will reject whole observation
  LLMWAVE_OK=.TRUE.
  IF (.NOT. LMONITOR_OBSTATFC) THEN
  DO ICH=1,MWAVE_ID (ISAT) % NCHANNELS
    IF( MWAVE_REJECTOBS(YD_MWAVE_RAD (JOBS) % SCREEN (ICH)) ) THEN

      LLMWAVE_OK=.FALSE.
      ROBHDR (JOBS,MDBRST)  = ZCHSTAT_REJECT (ROBHDR (JOBS,MDBRST))
      ROBHDR (JOBS,MDBREV1) = ZCHEV1 (ROBHDR (JOBS,MDBREV1),NR1EVENT%QC_FAILED)
      EXIT
    ENDIF
  ENDDO
  ENDIF
  IF (LLMWAVE_OK) THEN

    ! Diagnostix output
    IF (LSCREEN) THEN ! 1st traj
      SATHDR (JOBS,MDB_FG_RAIN_RATE)             = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_RAIN_SFC)
      SATHDR (JOBS,MDB_FG_SNOW_RATE)             = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_SNOW_SFC)
      SATHDR (JOBS,MDB_FG_TCWV)                  = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_TCWV)
      SATHDR (JOBS,MDB_FG_CWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_TCLW)
      SATHDR (JOBS,MDB_FG_IWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_TCIW)
      SATHDR (JOBS,MDB_FG_RWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_RWP)
      SATHDR (JOBS,MDB_FG_SWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_SWP)
      SATHDR (JOBS,MDB_FG_RTTOV_CLD_FRAC)        = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_CFRAC)
      SATHDR (JOBS,MDB_FG_THETA700)              = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_THETA700)
      SATHDR (JOBS,MDB_FG_THETASFC)              = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_THETASFC)
      SATHDR (JOBS,MDB_FG_UTH)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_UTH)
    ENDIF

    IF (LIFSTRAJ) THEN  ! all traj
      ! Diagnostix output, last traj
      SATHDR (JOBS,MDB_AN_RAIN_RATE)             = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_RAIN_SFC)
      SATHDR (JOBS,MDB_AN_SNOW_RATE)             = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_SNOW_SFC)
      SATHDR (JOBS,MDB_AN_TCWV)                  = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_TCWV)
      SATHDR (JOBS,MDB_AN_CWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_TCLW)
      SATHDR (JOBS,MDB_AN_IWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_TCIW)
      SATHDR (JOBS,MDB_AN_RWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_RWP)
      SATHDR (JOBS,MDB_AN_SWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_SWP)
      SATHDR (JOBS,MDB_AN_RTTOV_CLD_FRAC)        = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_CFRAC) 
      SATHDR (JOBS,MDB_AN_THETA700)              = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_THETA700)
      SATHDR (JOBS,MDB_AN_THETASFC)              = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_THETASFC)
      SATHDR (JOBS,MDB_AN_UTH)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_UTH) 
    ENDIF

    ! Cloud / rain diagnostic bitfield
    IF (LSCREEN)          SATHDR(JOBS,MDB_REPORT_TBCLOUD) = YD_MWAVE_RAD (JOBS) % TBCLOUD
    IF (NUPTRA == MUPTRA) SATHDR(JOBS,MDB_REPORT_TBCLOUD) = &
           & SATHDR(JOBS,MDB_REPORT_TBCLOUD) + ISHFT( YD_MWAVE_RAD (JOBS) % TBCLOUD, CLDBIT_SHIFT) 

    ! Observed and FG polarisation differences
    IF (LSCREEN)  THEN
      SATHDR (JOBS,MDB_OB_P37) = YD_MWAVE_RAD (JOBS) % CPROX (IMWAVE_P_OBS)  
      SATHDR (JOBS,MDB_FG_P37) = YD_MWAVE_RAD (JOBS) % CPROX (IMWAVE_P_SIM) 
    ENDIF

    ! Working polarisation differences (= analysed after final traj)
    IF (LIFSTRAJ) THEN
      SATHDR (JOBS,MDB_AN_P37) = YD_MWAVE_RAD (JOBS) % CPROX (IMWAVE_P_SIM)  
    ENDIF

  ENDIF

  ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
  DO JBODY=1,ICMBDY
    IBODY = MLNKH2B(JOBS)+(JBODY-1)
    ICHAN=ROBODY(IBODY,MDBPPP)
    IVNM  = ROBODY(IBODY,MDBVNM)

    ! Make sure we only look at radiance body entries
    IF (IVNM /= VARNO%RAWBT) CYCLE          

      DO ICH=1,NMAX_CHAN
        IF(ICHAN == ICH)THEN

          IF (LSCREEN)  THEN
            SATBODY (IBODY,MDB_EMIS_RTIN)  = YD_MWAVE_RAD (JOBS) %  EMIS_RTIN(ICH)   ! emissivity rttov in
            SATBODY (IBODY,MDB_EMIS_FG)    = YD_MWAVE_RAD (JOBS) %  EMIS_RTOUT(ICH)  ! emissivity rttov out
            SATBODY (IBODY,MDB_EMIS_RETR)  = YD_MWAVE_RAD (JOBS) %  EMIS_RTRET(ICH)  ! emissivity retrieved over land
            SATBODY (IBODY,MDB_EMIS_ATLAS) = YD_MWAVE_RAD (JOBS) %  EMIS_ATLAS(ICH)  ! emissivity over land from ATLAS
            SATBODY (IBODY,MDB_TAUSFC)     = YD_MWAVE_RAD (JOBS) %  TAUSFC_CLR(ICH)  ! trasmittance from surface clear column
          ENDIF

          ! Status flag
          IF (.NOT. LMONITOR_OBSTATFC) THEN
          SATBODY(IBODY,MDB_DATUM_TBFLAG) = YD_MWAVE_RAD (JOBS) % SCREEN (ICH)  
          ENDIF
          ! For all OK obs and those with "non-serious" errors we can calculate
          ! a TB and hence a departure.
          IF ( .NOT. MWAVE_SERIOUS(YD_MWAVE_RAD (JOBS) % SCREEN (ICH)) ) THEN
            SATBODY (IBODY,MDB_TBVALUE) = YD_MWAVE_RAD (JOBS) % FW (ICH)               ! TB FG
            IF (LSCREEN) SATBODY (IBODY,MDB_TBCLEAR) = YD_MWAVE_RAD (JOBS) % CLR (ICH) ! FG clear-sky TB
            ROBODY (IBODY,MDBFOE)  = YD_MWAVE_RAD (JOBS) % OERR (ICH)                 ! TB Obserr
            SATBODY (IBODY,MDBOER) = YD_MWAVE_RAD (JOBS) % OERR (ICH)                 ! Not used in 4D-Var but still checked!

            ! Jacobian peak and half-width for EnKF localisation 
            SATBODY (IBODY,MDB_JACOBIAN_PEAK)  = YD_MWAVE_RAD (JOBS) % JACOBIAN_PEAK (ICH)
            SATBODY (IBODY,MDB_JACOBIAN_HPEAK) = YD_MWAVE_RAD (JOBS) % JACOBIAN_HPEAK (ICH) 

            IF (.NOT. LMONITOR_OBSTATFC) THEN  ! VarBC taken frm parent exp if OBSTATFC configuration
              IF (LIFSTRAJ) ROBODY (IBODY,MDBTORB) = YD_MWAVE_RAD (JOBS) % BIAS (ICH)   ! VarBC bias correction
            ENDIF
          ENDIF
          IF (.NOT. LMONITOR_OBSTATFC) THEN
          IF (.NOT. LLMWAVE_OK .OR. (.NOT. MWAVE_OK(YD_MWAVE_RAD (JOBS) % SCREEN (ICH))))  THEN  
            ! Reject body entry
            ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
          ENDIF
          ENDIF
          EXIT
        ENDIF
      ENDDO
  ENDDO
ENDDO
  
IF (LHOOK) CALL DR_HOOK('MWAVE_PUT',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE MWAVE_PUT
