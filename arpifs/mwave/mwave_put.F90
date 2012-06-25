SUBROUTINE MWAVE_PUT(YD_MWAVE_RAD)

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
!     16-Dec-2009   F. Karbou	 Allow surface emissivity handling
!     21-Sep-2010   A. Geer      All-sky AMSU-A

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMCT0   , ONLY : LSCREEN, LIFSTRAJ
USE YOMVAR   , ONLY : NUPTRA, MUPTRA, LMONITOR_OBSTATFC
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMEV  , ONLY : NR1EVENT
USE YOMECTAB , ONLY : YECVAR
USE YOMMWAVE , ONLY : N_SATSENS, MWAVE_ID, MWAVE_OK,&
     & MWAVE_SERIOUS, MWAVE_REJECTOBS,&
     & MWAVE_RAD_TYPE, CLDBIT_SHIFT
USE PARMWAVE , ONLY : NMAX_CHAN, IMWAVE_P_OBS, IMWAVE_P_SIM, &
     & IMWAVE_RWP, IMWAVE_TCIW, IMWAVE_SWP, IMWAVE_CFRAC, IMWAVE_RAIN_SFC, &
     & IMWAVE_SNOW_SFC, IMWAVE_TCLW, IMWAVE_TCWV

IMPLICIT NONE

!  Can't have INTENT on NEC for POINTER
!  TYPE(MWAVE_RAD_TYPE), POINTER, INTENT(INOUT) :: YD_MWAVE_RAD (:)
TYPE(MWAVE_RAD_TYPE), POINTER :: YD_MWAVE_RAD (:)

INTEGER(KIND=JPIM) :: JOBS
INTEGER(KIND=JPIM) :: IRET, IVNM, ICHAN, ILEN, JBODY, IBODY, ICH
INTEGER(KIND=JPIM) :: INFO(2)
INTEGER(KIND=JPIM) :: ICMBDY
INTEGER(KIND=JPIM) :: ISAT
LOGICAL :: LLMWAVE_OK
REAL(KIND=JPRB) :: ZINFO(0)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "getdb.h"
#include "putdb.h"
END INTERFACE

#include "fcobs.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('MWAVE_PUT',0,ZHOOK_HANDLE)

IF ( N_SATSENS == 0 ) THEN
  IF (LHOOK) CALL DR_HOOK('MWAVE_PUT',1,ZHOOK_HANDLE)
  RETURN
ENDIF

INFO(1)=YECVAR%NTSLOTNOS
INFO(2)=YECVAR%NTSLOTNOE

CALL GETDB('MWAVE_PUT_SSMI',0, ILEN, INFO, 2, ZINFO, 0, &
  & -1, -1, -1, -1, -1, -1)  

DO JOBS = 1,ILEN

  ISAT = YD_MWAVE_RAD(JOBS) % ISAT

  ! Certain error conditions will reject whole observation
  LLMWAVE_OK=.TRUE.
  IF (.NOT. LMONITOR_OBSTATFC) THEN
  DO ICH=1,MWAVE_ID (ISAT) % NCHANNELS
    IF( MWAVE_REJECTOBS(YD_MWAVE_RAD (JOBS) % SCREEN (ICH)) ) THEN

      LLMWAVE_OK=.FALSE.
      ROBHDR (JOBS,MDBRST)  = ZCHSTAT_REJECT (ROBHDR (JOBS,MDBRST))
      ROBHDR (JOBS,MDBREV1) = ZCHEV1 (ROBHDR (JOBS,MDBREV1),NR1EVENT(16))
      EXIT
    ENDIF
  ENDDO
  ENDIF
  IF (LLMWAVE_OK) THEN

    ! Diagnostix output
    IF (LSCREEN) THEN ! 1st traj
      ROBHDR (JOBS,MDB_FG_RAIN_RATE)             = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_RAIN_SFC)
      ROBHDR (JOBS,MDB_FG_SNOW_RATE)             = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_SNOW_SFC)
      ROBHDR (JOBS,MDB_FG_TCWV)                  = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_TCWV)
      ROBHDR (JOBS,MDB_FG_CWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_TCLW)
      ROBHDR (JOBS,MDB_FG_IWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_TCIW)
      ROBHDR (JOBS,MDB_FG_RWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_RWP)
      ROBHDR (JOBS,MDB_FG_SWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_SWP)
      ROBHDR (JOBS,MDB_FG_RTTOV_CLD_FRAC)        = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_CFRAC)
    ENDIF
    IF (LIFSTRAJ) THEN  ! all traj
      ! Diagnostix output, last traj
      ROBHDR (JOBS,MDB_AN_RAIN_RATE)             = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_RAIN_SFC)
      ROBHDR (JOBS,MDB_AN_SNOW_RATE)             = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_SNOW_SFC)
      ROBHDR (JOBS,MDB_AN_TCWV)                  = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_TCWV)
      ROBHDR (JOBS,MDB_AN_CWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_TCLW)
      ROBHDR (JOBS,MDB_AN_IWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_TCIW)
      ROBHDR (JOBS,MDB_AN_RWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_RWP)
      ROBHDR (JOBS,MDB_AN_SWP)                   = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_SWP)
      ROBHDR (JOBS,MDB_AN_RTTOV_CLD_FRAC)        = YD_MWAVE_RAD (JOBS) % DIAG (IMWAVE_CFRAC) 
    ENDIF

    ! Cloud / rain diagnostic bitfield
    IF (LSCREEN)          ROBHDR(JOBS,MDB_REPORT_TBCLOUD) = YD_MWAVE_RAD (JOBS) % TBCLOUD
    IF (NUPTRA == MUPTRA) ROBHDR(JOBS,MDB_REPORT_TBCLOUD) = &
           & ROBHDR(JOBS,MDB_REPORT_TBCLOUD) + ISHFT( YD_MWAVE_RAD (JOBS) % TBCLOUD, CLDBIT_SHIFT) 

    ! Gradient norm output
    IF (LSCREEN) THEN
    ! Gradient-norm output, 1st traj, don't overwrite after
      ROBHDR (JOBS,MDB_GNORM_10MWIND)  = YD_MWAVE_RAD (JOBS) % GRAD_NORM (1)
      ROBHDR (JOBS,MDB_GNORM_SKINTEMP) = YD_MWAVE_RAD (JOBS) % GRAD_NORM (2)
      ROBHDR (JOBS,MDB_GNORM_TEMP)     = YD_MWAVE_RAD (JOBS) % GRAD_NORM (3)
      ROBHDR (JOBS,MDB_GNORM_Q)        = YD_MWAVE_RAD (JOBS) % GRAD_NORM (4)
      ROBHDR (JOBS,MDB_GNORM_RAINFLUX) = YD_MWAVE_RAD (JOBS) % GRAD_NORM (5)
      ROBHDR (JOBS,MDB_GNORM_SNOWFLUX) = YD_MWAVE_RAD (JOBS) % GRAD_NORM (6)
      ROBHDR (JOBS,MDB_GNORM_CLW)      = YD_MWAVE_RAD (JOBS) % GRAD_NORM (7)
      ROBHDR (JOBS,MDB_GNORM_CIW)      = YD_MWAVE_RAD (JOBS) % GRAD_NORM (8)
      ROBHDR (JOBS,MDB_GNORM_CC)       = YD_MWAVE_RAD (JOBS) % GRAD_NORM (9)
    ENDIF

    ! Observed and FG polarisation differences
    IF (LSCREEN)  THEN
      ROBHDR (JOBS,MDB_OB_P37) = YD_MWAVE_RAD (JOBS) % CPROX (IMWAVE_P_OBS)  
      ROBHDR (JOBS,MDB_FG_P37) = YD_MWAVE_RAD (JOBS) % CPROX (IMWAVE_P_SIM) 
    ENDIF

    ! Working polarisation differences (= analysed after final traj)
    IF (LIFSTRAJ) THEN
      ROBHDR (JOBS,MDB_AN_P37) = YD_MWAVE_RAD (JOBS) % CPROX (IMWAVE_P_SIM)  
    ENDIF

  ENDIF

  ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
  DO JBODY=1,ICMBDY
    IBODY = MLNKH2B(JOBS)+(JBODY-1)
    IVNM  = ROBODY(IBODY,MDBVNM)
    IF (IVNM == NVNUMB(50)) THEN          
      ICHAN=ROBODY(IBODY,MDBPPP)

      DO ICH=1,NMAX_CHAN
        IF(ICHAN == ICH)THEN

          IF (LSCREEN)  THEN
            ROBODY (IBODY,MDB_EMIS_FG)= YD_MWAVE_RAD (JOBS) % PERS1 (ICH)  ! emissivity used in fw model
          ENDIF

          ! Status flag
          IF (.NOT. LMONITOR_OBSTATFC) THEN
            ROBODY(IBODY,MDB_DATUM_TBFLAG) = YD_MWAVE_RAD (JOBS) % SCREEN (ICH)  
          ENDIF
          ! For all OK obs and those with "non-serious" errors we can calculate
          ! a TB and hence a departure.
          IF ( .NOT. MWAVE_SERIOUS(YD_MWAVE_RAD (JOBS) % SCREEN (ICH)) ) THEN
            ROBODY (IBODY,MDB_TBVALUE) = YD_MWAVE_RAD (JOBS) % FW (ICH)               ! TB FG
            IF (LSCREEN) ROBODY (IBODY,MDB_TBCLEAR) = YD_MWAVE_RAD (JOBS) % CLR (ICH) ! FG clear-sky TB
            ROBODY (IBODY,MDBFOE)  = YD_MWAVE_RAD (JOBS) % OERR (ICH)                 ! TB Obserr
            ROBODY (IBODY,MDBOER)  = YD_MWAVE_RAD (JOBS) % OERR (ICH)                 ! Not used in 4D-Var but still checked!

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
    ENDIF
  ENDDO
ENDDO
  
CALL PUTDB('MWAVE_PUT_SSMI', 0, IRET, INFO, 0, ZINFO, 0)

IF (LHOOK) CALL DR_HOOK('MWAVE_PUT',1,ZHOOK_HANDLE)

END SUBROUTINE MWAVE_PUT
