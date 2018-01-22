SUBROUTINE MWAVE_GET_TL(ROBHDR,ROBODY,SATHDR,SATBODY, & 
                      & KLEN, YD_MWAVE_RAD)

!**** *MWAVE_GET_TL* - 4D-VAR RAIN ASSIMILATION 

!     P. Bauer, P. Lopez, D. Salmond   ECMWF    Aug 2006

!     PURPOSE.
!     -------
!     GET ALL-SKY OBS FROM ODB

!     AUTHOR: Deborah Salmond
!     DATE  : 01-08-2006

!     Modifications :
!     25-Apr-2008   Alan Geer    Multiple sensor extensions
!     09-Mar-2009   W. Bell      Add azimuth angle for windsat
!     10-Jun-2009   Alan Geer    Passive monitoring enabled; per-channel status
!     01-Nov-2009   Anne Fouilloux  Obs to grid point mapping now in ODB
!     16-Dec-2009   F. Karbou   Allow surface emissivity handling
!     21-Sep-2010   Alan Geer    All-sky AMSU-A
!     11-Jan-2012   Alan Geer    All-sky operator now works from HOP not CALLPAR
!     01-feb-2013   F Baordo    PERS1 REPLACED WITH EMIS_RTIN
!     13-Jan-2015   Alan Geer    Variable zenith angles for Windsat and GMI
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMANCS  , ONLY : RDEGREES, NMDI, RMDI
USE PARMWAVE  ,ONLY : NMAX_CHAN, RMISSING_ANGLE, IMWAVE_P_OBS, RMWAVE_NO_EMIS
USE VARNO_MODULE, ONLY : VARNO
USE IFS_DBASE_VIEW_MOD, ONLY: IFS_DBASE_VIEW
USE YOMMWAVE  ,ONLY : MWAVE_NO_OBS, MWAVE_PASSIVE, &
  & MWAVE_GETSAT, MWAVE_RAD_TYPE

IMPLICIT NONE

TYPE(IFS_DBASE_VIEW), INTENT(INOUT)     :: ROBHDR,ROBODY,SATHDR,SATBODY 
TYPE(MWAVE_RAD_TYPE), INTENT(INOUT) :: YD_MWAVE_RAD (:)
INTEGER(KIND=JPIM), INTENT(IN) :: KLEN

INTEGER(KIND=JPIM) :: ICH,JOBS,ICHAN 
INTEGER(KIND=JPIM) :: JBODY, IBODY, ISAT
INTEGER(KIND=JPIM) :: INSTA, IDSTA(4)
INTEGER(KIND=JPIM) :: ICMBDY, IVNM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "ngedsta.intfb.h"

IF (LHOOK) CALL DR_HOOK('MWAVE_GET_TL',0,ZHOOK_HANDLE)

DO JOBS=1,KLEN

  ! Initialise
  YD_MWAVE_RAD (JOBS) % SCREEN(:) = IBSET(0, MWAVE_NO_OBS)
  YD_MWAVE_RAD (JOBS) % OERR(:)   = 999.0_JPRB
  YD_MWAVE_RAD (JOBS) % EMIS_RTIN(:)  = RMWAVE_NO_EMIS
  YD_MWAVE_RAD (JOBS) % OBS  (:)  = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % FW  (:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % CLR (:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % TL  (:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % AD  (:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % DIAG(:)   = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % CPROX(:)  = 0.0_JPRB
  YD_MWAVE_RAD (JOBS) % VARBC_IX(:) = NMDI
  YD_MWAVE_RAD (JOBS) % TBCLOUD   = 0

  ! Find satellite index in our local table
  YD_MWAVE_RAD(JOBS) % ISAT = &
    & MWAVE_GETSAT( INT(SATHDR%SAT%SATELLITE_IDENTIFIER(JOBS)), &
    & INT(ROBHDR%HDR%SENSOR(JOBS)) ) 
  ISAT = YD_MWAVE_RAD(JOBS) % ISAT

  ! Grid point index
  YD_MWAVE_RAD(JOBS) % JROF = SATHDR%HDR%GP_NUMBER(JOBS)
  YD_MWAVE_RAD(JOBS) % PROC = SATHDR%HDR%DISTRIBID(JOBS)

  ! GOM-array mapping
  YD_MWAVE_RAD(JOBS) % MAPOMM = ROBHDR%INDEX%MAPOMM(JOBS)

  ! Observed polarisation differences (computed in screening trajectory)
  YD_MWAVE_RAD(JOBS) % CPROX(IMWAVE_P_OBS) = SATHDR%ALLSKY%OB_P37(JOBS)   

  ! Satellite zenith and azimuth angles, scan position, and time, lat, lon of obs
  YD_MWAVE_RAD(JOBS) % ZENITH(:) = SATHDR%SAT%ZENITH(JOBS)
  IF (YD_MWAVE_RAD(JOBS) % ZENITH(1) < 0.0_JPRB) YD_MWAVE_RAD(JOBS) % ZENITH(:) = RMISSING_ANGLE
  YD_MWAVE_RAD(JOBS) % AZIMUTH = SATHDR%SAT%AZIMUTH(JOBS)
  IF (YD_MWAVE_RAD(JOBS) % AZIMUTH < 0.0_JPRB) YD_MWAVE_RAD(JOBS) % AZIMUTH = RMISSING_ANGLE
  YD_MWAVE_RAD(JOBS) % SCANPOS = SATHDR%RADIANCE%SCANPOS(JOBS)
  YD_MWAVE_RAD(JOBS) % OBTIME  = ROBHDR%HDR%TIME(JOBS)
  YD_MWAVE_RAD(JOBS) % OBDATE  = ROBHDR%HDR%DATE(JOBS)
  YD_MWAVE_RAD(JOBS) % LON     = ROBHDR%HDR%LON(JOBS) * RDEGREES
  YD_MWAVE_RAD(JOBS) % LAT     = ROBHDR%HDR%LAT(JOBS) * RDEGREES

  ICMBDY=ROBODY%REPORT_END_ROW(JOBS)+1-ROBODY%REPORT_START_ROW(JOBS)
  DO JBODY=1,ICMBDY

    IBODY=ROBODY%REPORT_START_ROW(JOBS)+(JBODY-1)
    ICHAN=ROBODY%BODY%VERTCO_REFERENCE_1(IBODY)
    IVNM =ROBODY%BODY%VARNO(IBODY)

    ! Make sure we only look at radiance body entries
    IF ( IVNM /= VARNO%RAWBT ) CYCLE

    DO ICH=1,NMAX_CHAN
      IF(ICHAN == ICH)THEN

        ! Observed brightness temperatures
        YD_MWAVE_RAD(JOBS) % OBS(ICH) = ROBODY%BODY%OBSVALUE(IBODY)

        ! Possible channel-dependent zenith angle
        IF( SATBODY%RADIANCE_BODY%ZENITH_BY_CHANNEL(IBODY) /= RMDI ) THEN
          YD_MWAVE_RAD(JOBS) % ZENITH(ICH) = SATBODY%RADIANCE_BODY%ZENITH_BY_CHANNEL(IBODY)
        ENDIF

        ! Observation error 
        YD_MWAVE_RAD (JOBS) % OERR(ICH) = ROBODY%ERRSTAT%FINAL_OBS_ERROR(IBODY)

        ! Surface emissivity
         YD_MWAVE_RAD (JOBS) % EMIS_RTIN(ICH) = SATBODY%RADIANCE_BODY%EMIS_RTIN(IBODY)

        ! Status flag
        YD_MWAVE_RAD (JOBS) % SCREEN(ICH) = SATBODY%ALLSKY_BODY%DATUM_TBFLAG(IBODY)

        ! VarBC index
        YD_MWAVE_RAD(JOBS) % VARBC_IX(ICH) = ROBODY%BODY%VARBC_IX(IBODY)

        ! Check for passive monitoring data and flag (we will do this multiple
        ! times but that will not matter)
        CALL NGEDSTA(INT(ROBODY%BODY%DATUM_STATUS(IBODY)),INSTA,IDSTA)     
        IF (IDSTA(2) == 1) YD_MWAVE_RAD (JOBS) % SCREEN(ICH) = &
          &     IBSET( YD_MWAVE_RAD (JOBS) % SCREEN(ICH), MWAVE_PASSIVE )  

        EXIT
      ENDIF
    ENDDO
  ENDDO
ENDDO

IF (LHOOK) CALL DR_HOOK('MWAVE_GET_TL',1,ZHOOK_HANDLE)


END SUBROUTINE MWAVE_GET_TL
