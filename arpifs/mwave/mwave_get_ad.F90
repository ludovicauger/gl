SUBROUTINE MWAVE_GET_AD(KLEN, YD_MWAVE_RAD)

!**** *MWAVE_GET_AD* - 4D-VAR RAIN ASSIMILATION

!     P. Bauer, P. Lopez, D. Salmond   ECMWF    Aug 2006

!     PURPOSE.
!     -------
!     PUT ALL-SKY INFOMRATION INTO ODB 

!**   INTERFACE.
!**   ---------
!**   *CALL* * MWAVE_GET_AD()*  (FROM GP_MODEL_AD)

!        Explicit arguments :


!     AUTHOR: Deborah Salmond
!     DATE  : 01-08-2006

!     Modifications :
!     25-Apr-2008   Alan Geer    Multiple sensor extensions
!     09-Mar-2009   W. Bell      Add azimuth angle for windsat-like sensors
!     10-Jun-2009   Alan Geer    Per-channel status flag
!     01-Nov-2009   Anne Fouilloux  Obs to grid point mapping now in ODB
!     16-Dec-2009   F. Karbou  Allow surface emissivity handling
!     15-Feb-2010   Alan Geer    Make adjoint sum bit-reproducible
!     21-Sep-2010   Alan Geer    All-sky AMSU-A
!     11-Jan-2012   Alan Geer    All-sky operator now works from HOP not CALLPAR
!     01-feb-2013   F Baordo    PERS1 REPLACED WITH EMIS_RTIN
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMVNMB  , ONLY : NVNUMB
USE YOMANCS  , ONLY : RDEGREES
USE PARMWAVE , ONLY : NMAX_CHAN, RMISSING_ANGLE
USE YOMMWAVE , ONLY : MWAVE_NO_OBS, MWAVE_GETSAT, MWAVE_RAD_TYPE

IMPLICIT NONE

TYPE(MWAVE_RAD_TYPE), INTENT(INOUT) :: YD_MWAVE_RAD (:)
INTEGER(KIND=JPIM), INTENT(IN) :: KLEN

INTEGER(KIND=JPIM) :: ICH,JOBS,ICHAN
INTEGER(KIND=JPIM) :: JBODY, IBODY, ISAT
INTEGER(KIND=JPIM) :: ICMBDY, IVNM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('MWAVE_GET_AD',0,ZHOOK_HANDLE)

! First pass through data
DO JOBS=1,KLEN

  ! Initialise
  YD_MWAVE_RAD (JOBS) % SCREEN(:) = IBSET(0, MWAVE_NO_OBS)
  YD_MWAVE_RAD (JOBS) % OERR(:)   = 999.0_JPRB
  YD_MWAVE_RAD (JOBS) % EMIS_RTIN(:)  = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % OBS  (:)  = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % FW  (:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % TL  (:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % AD  (:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % DIAG(:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % CPROX(:)  = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % GRAD_NORM = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % VARBC_IX(:) = 0
  YD_MWAVE_RAD (JOBS) % TBCLOUD   = 0

  ! Find satellite index in our local table
  YD_MWAVE_RAD(JOBS) % ISAT = &
    & MWAVE_GETSAT( INT(SATHDR(JOBS,MDB_SATID_AT_SAT)), &
   & INT(ROBHDR(JOBS,MDBSSIA)) ) 
  ISAT = YD_MWAVE_RAD(JOBS) % ISAT

  ! Grid point index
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
    IF ( IVNM /= NVNUMB(50) ) CYCLE

    DO ICH=1,NMAX_CHAN
      IF(ICHAN == ICH)THEN

        ! Adjoint TB contribution
        YD_MWAVE_RAD (JOBS) % AD  (ICH) = SATBODY(IBODY,MDB_TBVALUEAD)

        ! Observed brightness temperatures
        YD_MWAVE_RAD(JOBS) % OBS(ICH) = ROBODY(IBODY,MDBVAR)

        ! Observation error 
        YD_MWAVE_RAD (JOBS) % OERR(ICH) = ROBODY(IBODY,MDBFOE)

        ! Surface emissivity 
        YD_MWAVE_RAD (JOBS) % EMIS_RTIN(ICH) = SATBODY(IBODY,MDB_EMIS_RTIN)

        ! Status flag
        YD_MWAVE_RAD (JOBS) % SCREEN(ICH) = SATBODY(IBODY,MDB_DATUM_TBFLAG)

        ! VarBC index
        YD_MWAVE_RAD(JOBS) % VARBC_IX(ICH) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)

        EXIT
      ENDIF
    ENDDO
  ENDDO

ENDDO

IF (LHOOK) CALL DR_HOOK('MWAVE_GET_AD',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE MWAVE_GET_AD
