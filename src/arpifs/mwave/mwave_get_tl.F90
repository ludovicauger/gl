SUBROUTINE MWAVE_GET_TL(YD_MWAVE_RAD)

!**** *MWAVE_GET_TL* - 4D-VAR RAIN ASSIMILATION 

!     P. Bauer, P. Lopez, D. Salmond   ECMWF    Aug 2006

!     PURPOSE.
!     -------
!     GET ALL-SKY OBS FROM ODB

!**   INTERFACE.
!**   ---------
!**   *CALL* * MWAVE_GET_TL()*  (FROM GP_MODEL_TL)

!        Explicit arguments :


!     AUTHOR: Deborah Salmond
!     DATE  : 01-08-2006

!     Modifications :
!     25-Apr-2008   Alan Geer    Multiple sensor extensions
!     09-Mar-2009   W. Bell      Add azimuth angle for windsat
!     10-Jun-2009   Alan Geer    Passive monitoring enabled; per-channel status
!     01-Nov-2009   Anne Fouilloux  Obs to grid point mapping now in ODB
!     16-Dec-2009   F. Karbou	 Allow surface emissivity handling
!     21-Sep-2010   Alan Geer    All-sky AMSU-A
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDB
USE YOMECTAB  ,ONLY : YECVAR
USE YOMANCS  , ONLY : RDEGREES
USE PARMWAVE  ,ONLY : NMAX_CHAN, RMISSING_ANGLE, IMWAVE_P_OBS, RMWAVE_NO_EMIS
USE YOMMWAVE  ,ONLY : MWAVE_NO_OBS, MWAVE_PASSIVE, &
  & MWAVE_GETSAT, MWAVE_RAD_TYPE

IMPLICIT NONE

!  Can't have INTENT on NEC for POINTER
!  TYPE(MWAVE_RAD_TYPE), POINTER, INTENT(INOUT) :: YD_MWAVE_RAD (:)
TYPE(MWAVE_RAD_TYPE), POINTER :: YD_MWAVE_RAD (:)

INTEGER(KIND=JPIM) :: ILEN,ICH,JOBS,ICHAN 
INTEGER(KIND=JPIM) :: JBODY, INFO(2), IRET, IBODY, JROF, ISAT
INTEGER(KIND=JPIM) :: INSTA, IDSTA(4)
INTEGER(KIND=JPIM) :: ICMBDY
REAL(KIND=JPRB) :: ZHOOK_HANDLE, ZINFO(0)

INTERFACE
#include "getdb.h"
#include "putdb.h"
END INTERFACE

#include "ngedsta.intfb.h"
#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('MWAVE_GET_TL',0,ZHOOK_HANDLE)

INFO(1)=YECVAR%NTSLOTNOS
INFO(2)=YECVAR%NTSLOTNOE

CALL GETDB('MWAVE_GET_SSMI',0, ILEN, INFO, 2, ZINFO, 0, &
 & -1, -1, -1, -1, -1, -1)

ALLOCATE(YD_MWAVE_RAD(ILEN))

DO JOBS=1,ILEN

  ! Initialise
  YD_MWAVE_RAD (JOBS) % SCREEN(:) = IBSET(0, MWAVE_NO_OBS)
  YD_MWAVE_RAD (JOBS) % OERR(:)   = 999.0_JPRB
  YD_MWAVE_RAD (JOBS) % PERS1(:)  = RMWAVE_NO_EMIS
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
    & MWAVE_GETSAT( INT(ROBHDR(JOBS,MDB_SATID_AT_SAT)), &
    & INT(ROBHDR(JOBS,MDBSSIA)) ) 
  ISAT = YD_MWAVE_RAD(JOBS) % ISAT

  ! Grid point index
  YD_MWAVE_RAD(JOBS) % JROF = ROBHDR(JOBS,MDB_GP_NUMBER)

  ! GOM-array mapping
  YD_MWAVE_RAD(JOBS) % MAPOMM = ROBHDR(JOBS,MDB_MAPOMM_AT_INDEX)

  ! Observed polarisation differences (computed in screening trajectory)
  YD_MWAVE_RAD(JOBS) % CPROX(IMWAVE_P_OBS) = ROBHDR (JOBS,MDB_OB_P37)   

  ! Satellite zenith and azimuth angles, scan position, and time, lat, lon of obs
  YD_MWAVE_RAD(JOBS) % ZENITH = ROBHDR(JOBS,MDB_ZENITH_AT_SAT)
  IF (YD_MWAVE_RAD(JOBS) % ZENITH < 0.0_JPRB) YD_MWAVE_RAD(JOBS) % ZENITH = RMISSING_ANGLE
  YD_MWAVE_RAD(JOBS) % AZIMUTH = ROBHDR(JOBS,MDB_AZIMUTH_AT_SAT)
  IF (YD_MWAVE_RAD(JOBS) % AZIMUTH < 0.0_JPRB) YD_MWAVE_RAD(JOBS) % AZIMUTH = RMISSING_ANGLE
  YD_MWAVE_RAD(JOBS) % SCANPOS = ROBHDR(JOBS,MDB_SCANPOS_AT_RADIANCE)
  YD_MWAVE_RAD(JOBS) % OBTIME  = ROBHDR(JOBS,MDBETM)
  YD_MWAVE_RAD(JOBS) % LON     = ROBHDR(JOBS,MDBLON) * RDEGREES
  YD_MWAVE_RAD(JOBS) % LAT     = ROBHDR(JOBS,MDBLAT) * RDEGREES

  ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
  DO JBODY=1,ICMBDY

    IBODY=MLNKH2B(JOBS)+(JBODY-1)
    ICHAN=ROBODY(IBODY,MDBPPP)

    DO ICH=1,NMAX_CHAN
      IF(ICHAN == ICH)THEN

        ! Observed brightness temperatures
        YD_MWAVE_RAD(JOBS) % OBS(ICH) = ROBODY(IBODY,MDBVAR)

        ! Observation error 
        YD_MWAVE_RAD (JOBS) % OERR(ICH) = ROBODY(IBODY,MDBFOE)

        ! Surface emissivity
        YD_MWAVE_RAD (JOBS) % PERS1(ICH) = ROBODY(IBODY,MDB_EMIS_FG)

        ! Status flag
        YD_MWAVE_RAD (JOBS) % SCREEN(ICH) = ROBODY(IBODY,MDB_DATUM_TBFLAG)

        ! VarBC index
        YD_MWAVE_RAD(JOBS) % VARBC_IX(ICH) = ROBODY(IBODY,MDB_VARBC_IX_AT_BODY)

        ! Check for passive monitoring data and flag (we will do this multiple
        ! times but that will not matter)
        CALL NGEDSTA(INT(ROBODY(IBODY,MDBDSTA)),INSTA,IDSTA)     
        IF (IDSTA(2) == 1) YD_MWAVE_RAD (JOBS) % SCREEN(ICH) = &
          &     IBSET( YD_MWAVE_RAD (JOBS) % SCREEN(ICH), MWAVE_PASSIVE )  

        EXIT
      ENDIF
    ENDDO
  ENDDO
ENDDO

CALL PUTDB('MWAVE_GET_SSMI', 0, IRET, INFO, 0, ZINFO, 0)

IF (LHOOK) CALL DR_HOOK('MWAVE_GET_TL',1,ZHOOK_HANDLE)

END SUBROUTINE MWAVE_GET_TL
