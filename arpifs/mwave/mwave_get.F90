SUBROUTINE MWAVE_GET(KLEN, YD_MWAVE_RAD)

!**** *MWAVE_GET* - 4D-VAR RAIN ASSIMILATION

!     P. Bauer, P. Lopez, D. Salmond   ECMWF    Aug 2006

!     PURPOSE.
!     -------
!     GET SSM/I OBS FROM ODB 

!**   INTERFACE.
!**   ---------
!**   *CALL* * MWAVE_GET()*  (FROM GP_MODEL) 

!        Explicit arguments :


!     AUTHOR: Deborah Salmond
!     DATE  : 01-08-2006

!     Modifications :
!     11-Apr-2008   Alan Geer    Multiple sensors
!     05-Mar-2009   W. Bell      Add azimuthal angle for Windsat
!     01-Jun-2009   Alan Geer    Passive monitoring enabled; per channel status
!     01-Nov-2009   Anne Fouilloux  Obs to grid point mapping now in ODB
!     21-Sep-2010   Alan Geer    All-sky AMSU-A
!     11-Jan-2012   Alan Geer    All-sky operator now works from HOP not CALLPAR
!     01-feb-2013   F Baordo     EMIS_RTIN/EMIS_RTOUT/EMIS_RTRET enabled 
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMVNMB  , ONLY : NVNUMB
USE YOMANCS  , ONLY : RDEGREES, RMDI, NMDI
USE PARMWAVE , ONLY : NMAX_CHAN, RMISSING_ANGLE, RMWAVE_NO_EMIS
USE VARNO_MODULE, ONLY : VARNO
USE YOMMWAVE , ONLY : MWAVE_PASSIVE, &
                    & MWAVE_NO_OBS, MWAVE_GETSAT, MWAVE_RAD_TYPE

IMPLICIT NONE

TYPE(MWAVE_RAD_TYPE), INTENT(INOUT) :: YD_MWAVE_RAD (:)
INTEGER(KIND=JPIM), INTENT(IN) :: KLEN

INTEGER(KIND=JPIM) :: ICH,JOBS,ICHAN
INTEGER(KIND=JPIM) :: JBODY, IBODY, ISAT
INTEGER(KIND=JPIM) :: INSTA, IDSTA(4)
INTEGER(KIND=JPIM) :: ICMBDY, IVNM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ngedsta.intfb.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('MWAVE_GET',0,ZHOOK_HANDLE)

DO JOBS=1,KLEN

  ! Initialise
  YD_MWAVE_RAD (JOBS) % SCREEN(:) = IBSET(0,MWAVE_NO_OBS)
  YD_MWAVE_RAD (JOBS) % OERR(:)   = 999.0_JPRB
  YD_MWAVE_RAD (JOBS) % EMIS_RTIN(:)  = RMWAVE_NO_EMIS
  YD_MWAVE_RAD (JOBS) % EMIS_RTOUT(:) = RMWAVE_NO_EMIS
  YD_MWAVE_RAD (JOBS) % EMIS_RTRET(:) = RMWAVE_NO_EMIS
  YD_MWAVE_RAD (JOBS) % EMIS_ATLAS(:) = RMWAVE_NO_EMIS
  YD_MWAVE_RAD (JOBS) % TAUSFC_CLR(:) = RMDI
  YD_MWAVE_RAD (JOBS) % OBS  (:)  = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % FW  (:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % CLR (:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % TL  (:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % AD  (:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % BIAS(:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % JACOBIAN_PEAK(:) = RMDI 
  YD_MWAVE_RAD (JOBS) % JACOBIAN_HPEAK(:) = RMDI
  YD_MWAVE_RAD (JOBS) % DIAG(:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % CPROX(:)  = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % VARBC_IX(:) = NMDI
  YD_MWAVE_RAD (JOBS) % TBCLOUD     = 0

  ! Find satellite index in our local table
  YD_MWAVE_RAD(JOBS) % ISAT =  &
    & MWAVE_GETSAT( INT(SATHDR(JOBS,MDB_SATID_AT_SAT)), &
    & INT(ROBHDR(JOBS,MDBSSIA)) ) 
  ISAT = YD_MWAVE_RAD(JOBS) % ISAT

  ! Grid point index and PE
  YD_MWAVE_RAD(JOBS) % JROF = SATHDR(JOBS,MDB_GP_NUMBER)
  YD_MWAVE_RAD(JOBS) % PROC = SATHDR(JOBS,MDB_DISTRIBID_AT_HDR)

  ! GOM-array mapping
  YD_MWAVE_RAD(JOBS) % MAPOMM = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)

  ! Sateliite zenith and azimuth angles, scan position, and time, lat, lon of obs
  YD_MWAVE_RAD(JOBS) % ZENITH = SATHDR(JOBS,MDB_ZENITH_AT_SAT)
  IF (YD_MWAVE_RAD(JOBS) % ZENITH < 0.0_JPRB) YD_MWAVE_RAD(JOBS) % ZENITH = RMISSING_ANGLE
  YD_MWAVE_RAD(JOBS) % AZIMUTH = SATHDR(JOBS,MDB_AZIMUTH_AT_SAT)
  IF (YD_MWAVE_RAD(JOBS) % AZIMUTH < 0.0_JPRB) YD_MWAVE_RAD(JOBS) % AZIMUTH = RMISSING_ANGLE
  YD_MWAVE_RAD(JOBS) % SCANPOS = SATHDR(JOBS,MDB_SCANPOS_AT_RADIANCE)
  YD_MWAVE_RAD(JOBS) % OBTIME  = ROBHDR(JOBS,MDBETM)
  YD_MWAVE_RAD(JOBS) % LON     = ROBHDR(JOBS,MDBLON) * RDEGREES
  YD_MWAVE_RAD(JOBS) % LAT     = ROBHDR(JOBS,MDBLAT) * RDEGREES

  ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
  DO JBODY=1,ICMBDY

    IBODY=MLNKH2B(JOBS)+(JBODY-1)
    ICHAN=ROBODY(IBODY,MDBPPP)
    IVNM =ROBODY(IBODY,MDBVNM)

    ! Make sure we only look at radiance body entries
    IF ( IVNM /= VARNO%RAWBT ) CYCLE

    DO ICH=1,NMAX_CHAN

      IF(ICHAN == ICH)THEN

        ! Observed brightness temperatures
        YD_MWAVE_RAD(JOBS) % OBS(ICH) = ROBODY(IBODY,MDBVAR)

        ! VarBC index
        YD_MWAVE_RAD(JOBS) % VARBC_IX(ICH) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)

        ! Check for passive monitoring data and flag (in actual fact,
        ! because blacklisting comes at end of FG traj, this is pointless here).
        CALL NGEDSTA(INT(ROBODY(IBODY,MDBDSTA)),INSTA,IDSTA)         
        IF (IDSTA(2) == 1) YD_MWAVE_RAD(JOBS) % SCREEN(ICH) = &
          &     IBSET( YD_MWAVE_RAD(JOBS) % SCREEN(ICH), MWAVE_PASSIVE )     

        EXIT
      ENDIF
    ENDDO
  ENDDO

ENDDO

IF (LHOOK) CALL DR_HOOK('MWAVE_GET',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE MWAVE_GET
