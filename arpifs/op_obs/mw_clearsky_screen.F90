SUBROUTINE MW_CLEARSKY_SCREEN(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                            & KOBS,KSENSOR,PZENANG,PLAT,PLS5,PCI5,PTS5)

!**** * - MW_CLEARSKY_SCREEN: Fill observation-derived screening
!              parameters for microwave sounders.
!
!              The routine fills ODB columns like lwp_obs or scatterindex
!              columns for AMSU-A, -B, MHS, and ATMS. At the end, calls the
!              QC subroutines

!  Niels Bormann        ECMWF   11/11/2011


!**   INTERFACE/ARGUMENTS:
!     --------------------
!
!     KOBS - Observation number
!     KSENSOR - Sensor ID
!     PZEANG - Zenith angle [deg]
!     PLS5 - Land/sea mask
!     PLS5 - Sea-ice mask
!     PLS5 - Surface temperature
!
!**   MODIFICATIONS
!     -------------
!     LF. Meunier    5-Sep-2012 Change in ATMS thresholds
!     LF. Meunier   26-Aug-2013 QC decisions moved to other routines
!     LF. Meunier   21-Nov-2013 Use of mwave_lwp & new scattering module
!     LF. Meunier   23-Jul-2014 Allow to flag data without rejecting it
!     C. Lupu       19-Nov-2014 Updates to sensors and platform lists from rttov_consts
!
!----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMANCS  , ONLY : RMDI, RADIANS
USE YOMEMIS  , ONLY : RTSTH_ICE, RISTH, RLSTH_EMIS
USE YOMCT0   , ONLY : LECMWF
USE YOMVNMB  , ONLY : NVNUMB
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMSATS  , ONLY : MSENSOR_CHANCOUNT
USE RTTOV_CONST, ONLY : INST_ID_AMSUA, INST_ID_ATMS, INST_ID_AMSUB, INST_ID_MHS,&
                         & INST_ID_SSMIS
USE VARNO_MODULE, ONLY : VARNO
USE ODB_INTERFACE, ONLY: AVIEW
USE GET_SCATTIDXCOEFF_MIX, ONLY : YSCATTCOEFF, GET_SCATTIDXCOEFF

!----------------------------------------------------------------------

IMPLICIT NONE

! Arguments

TYPE(AVIEW), INTENT(INOUT)     :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
INTEGER(KIND=JPIM), INTENT(IN) :: KOBS     ! Observation index
INTEGER(KIND=JPIM), INTENT(IN) :: KSENSOR  ! Sensor ID
REAL(KIND=JPRB), INTENT(IN)    :: PZENANG  ! Zenith angle (degrees)
REAL(KIND=JPRB), INTENT(IN)    :: PLAT     ! Latitude (degrees)
REAL(KIND=JPRB), INTENT(IN)    :: PLS5     ! Land/sea mask
REAL(KIND=JPRB), INTENT(IN)    :: PCI5     ! Sea-ice mask
REAL(KIND=JPRB), INTENT(IN)    :: PTS5     ! Surface temperature

!----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JREJECT(MSENSOR_CHANCOUNT(KSENSOR))
INTEGER(KIND=JPIM) :: JBODY
INTEGER(KIND=JPIM) :: ICHAN
REAL(KIND=JPRB) :: ZOBS(MSENSOR_CHANCOUNT(KSENSOR))
REAL(KIND=JPRB) :: ZFGDEP(MSENSOR_CHANCOUNT(KSENSOR))
REAL(KIND=JPRB) :: ZBIAS(MSENSOR_CHANCOUNT(KSENSOR))

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "mw_clearsky_screen_ecdecis.intfb.h"
#include "mw_clearsky_screen_mfdecis.intfb.h"

#include "fcobs.func.h"

!----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN',0,ZHOOK_HANDLE)

ZOBS    = RMDI
ZFGDEP  = RMDI
ZBIAS   = RMDI

! Put observations in handy array

DO JBODY = ROBODY%MLNKH2B(KOBS),ROBODY%MLNKH2B(KOBS+1)-1
  IF(ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) /= VARNO%RAWBT) CYCLE
  ICHAN=NINT(ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))
  IF(ICHAN > 0 .AND. ICHAN <= MSENSOR_CHANCOUNT(KSENSOR))THEN
    ZOBS(ICHAN)   = ROBODY%DATA(JBODY,ROBODY%OBSVALUE_AT_BODY)
    ZFGDEP(ICHAN) = ROBODY%DATA(JBODY,ROBODY%FG_DEPAR_AT_BODY)
    ZBIAS(ICHAN)  = ROBODY%DATA(JBODY,ROBODY%BIASCORR_AT_BODY)
  ENDIF
ENDDO

! The coefficients for the scatter indices have been derived on the 
! basis of simulated clear-sky data (sea) or observations (land). 
! The rejection thresholds have been derived from stdev(FG-dep) vs
! scatter index plots. 
! The LWP regression for AMSU-A/ATMS is taken from Grody et al 2001, JGR.

SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_89_AT_RADIANCE) = RMDI
SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_89_157_AT_RADIANCE) = RMDI
SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_165_AT_RADIANCE) = RMDI
SATHDR%DATA(KOBS,SATHDR%LWP_OBS_AT_RADIANCE) = RMDI

SELECT CASE (KSENSOR)

  ! AMSUA
  !================================================

  CASE (INST_ID_AMSUA)

    ! Calculate scatter index
    IF(ZOBS(1) /= RMDI .AND. ZOBS(15) /= RMDI)THEN
      IF(PLS5 >= RLSTH_EMIS .OR. PCI5 >= RISTH &
       & .OR. (PLS5 < RLSTH_EMIS .AND. PTS5 < RTSTH_ICE))THEN
        !   Over land/seaice
        SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_89_AT_RADIANCE) = ZOBS(1)-ZOBS(15)
      ELSE
        SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_89_AT_RADIANCE) = ZFGDEP(1)-ZFGDEP(15)
      ENDIF  
    ENDIF

    ! Calculate liquid water path over open sea
    CALL CALC_LWP(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                & KSENSOR, KOBS, PLS5, PCI5, ZOBS, PZENANG)

  ! MHS/AMSUB
  !================================================

  CASE (INST_ID_MHS, INST_ID_AMSUB)

    ! Calculate scatter index (not currently used for QC)
    CALL CALC_SCATTINDEXES(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                         & KSENSOR, KOBS, PLS5, PCI5, ZOBS, PZENANG)


  ! ATMS--------------------------------------
  !================================================

  CASE (INST_ID_ATMS)

    ! Deal with lunar intrusions

    DO JBODY = ROBODY%MLNKH2B(KOBS),ROBODY%MLNKH2B(KOBS+1)-1
      IF(ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) /= VARNO%RAWBT) CYCLE
      ICHAN=NINT(ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))
      ! Bit 3 of 12-bit field indicates lunar intrusion
      IF(BTEST(NINT(SATBODY%DATA(JBODY,SATBODY%CHANNEL_QC_AT_RADIANCE_BODY)),12-3))THEN  
        ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT( ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY))
        ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY) = &
         &        ZCHEV1( ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY),ND1EVENT%BAD_PRACTICE)
        ZOBS(ICHAN)    = RMDI  ! For QC-channels this will prompt rejection
        ZFGDEP(ICHAN)  = RMDI  ! of data QC-ed with these channels
      ENDIF
    ENDDO

    ! Note!! From now on ZOBS or ZFGDEP can be missing values due to 
    ! intrusion flagging.

    ! Calculate scatter indeces
    CALL CALC_SCATTINDEXES(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                         & KSENSOR, KOBS, PLS5, PCI5, ZOBS, PZENANG)

    ! Calculate liquid water path over open sea
    CALL CALC_LWP(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                & KSENSOR, KOBS, PLS5, PCI5, ZOBS, PZENANG)

  ! SSMIS
  !================================================

  CASE (INST_ID_SSMIS)

    ! Calculate liquid water path over open sea
    CALL CALC_LWP(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                & KSENSOR, KOBS, PLS5, PCI5, ZOBS, PZENANG)

END SELECT


! Take rejection decisions
!===================================
IF (LECMWF) THEN
  CALL MW_CLEARSKY_SCREEN_ECDECIS(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                                & KOBS,KSENSOR,PLAT,PLS5,PCI5,PTS5, &
                                & ZFGDEP, ZOBS, JREJECT)
ELSE
  CALL MW_CLEARSKY_SCREEN_MFDECIS(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                                & KOBS,KSENSOR,PLAT,PLS5,PCI5,PTS5, &
                                & ZFGDEP, ZBIAS, ZOBS, JREJECT)
ENDIF


! Actual rejection, setting of flags
!===================================

DO JBODY = ROBODY%MLNKH2B(KOBS),ROBODY%MLNKH2B(KOBS+1)-1
  IF(ROBODY%DATA(JBODY,ROBODY%VARNO_AT_BODY) /= VARNO%RAWBT) CYCLE
  ICHAN=NINT(ROBODY%DATA(JBODY,ROBODY%VERTCO_REFERENCE_1_AT_BODY))
  IF(JREJECT(ICHAN) /= 0)THEN
    ! If JREJECT < 0, flag the data but do not reject it.
    IF (JREJECT(ICHAN) > 0) THEN 
      ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY) = ZCHSTAT_REJECT( ROBODY%DATA(JBODY,ROBODY%DATUM_STATUS_AT_BODY))
    ENDIF
    ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1(ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY), ABS(JREJECT(ICHAN)))
    ! At MF, we want rain => cloud
    IF ((.NOT. LECMWF) .AND. ABS(JREJECT(ICHAN)) == ND1EVENT%CONTAM_RAIN_FLAG) THEN
      ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY) = ZCHEV1(ROBODY%DATA(JBODY,ROBODY%DATUM_EVENT1_AT_BODY), &
                                   & ND1EVENT%CONTAM_CLD_FLAG)
    ENDIF
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('MW_CLEARSKY_SCREEN',1,ZHOOK_HANDLE)

!===================================
! A few function called to calculate a few usual things...
!===================================
CONTAINS

  ! Calculate the LWP (only over open sea)
  SUBROUTINE CALC_LWP(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                    & KSENSOR, KOBS, PLS5, PCI5, POBS, PZEN)
    TYPE(AVIEW), INTENT(INOUT)      :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
    INTEGER(KIND=JPIM), INTENT(IN)  :: KSENSOR
    INTEGER(KIND=JPIM), INTENT(IN)  :: KOBS
    REAL(KIND=JPRB), INTENT(IN)     :: PLS5, PCI5
    REAL(KIND=JPRB), INTENT(IN)     :: POBS(:)
    REAL(KIND=JPRB), INTENT(IN)     :: PZEN

    REAL(KIND=JPRB), EXTERNAL :: MWAVE_LWP

    IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB)THEN
      SATHDR%DATA(KOBS,SATHDR%LWP_OBS_AT_RADIANCE) = MWAVE_LWP(MSENSOR_CHANCOUNT(KSENSOR), &
                                  & POBS, PZEN, KSENSOR, .FALSE., .FALSE.)
    ENDIF

  END SUBROUTINE CALC_LWP

  ! Calculate the scattering indexes (apply the correction over open sea)
  SUBROUTINE CALC_SCATTINDEXES(ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU, & 
                             & KSENSOR, KOBS, PLS5, PCI5, POBS, PZEN)
    TYPE(AVIEW), INTENT(INOUT)      :: ROBHDR,ROBODY,SATHDR,SATBODY,ROBSU 
    INTEGER(KIND=JPIM), INTENT(IN)  :: KSENSOR
    INTEGER(KIND=JPIM), INTENT(IN)  :: KOBS
    REAL(KIND=JPRB), INTENT(IN)     :: PLS5, PCI5
    REAL(KIND=JPRB), INTENT(IN)     :: POBS(:)
    REAL(KIND=JPRB), INTENT(IN)     :: PZEN

    TYPE(YSCATTCOEFF) :: YLCOEFF

    IF ( GET_SCATTIDXCOEFF(KSENSOR, YLCOEFF) ) THEN

      IF (YLCOEFF%I23 > 0 .AND. YLCOEFF%I89 > 0) THEN
        IF(POBS(YLCOEFF%I23) /= RMDI .AND. POBS(YLCOEFF%I89) /= RMDI)THEN
          IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB) THEN
            SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_89_AT_RADIANCE) = POBS(YLCOEFF%I23) - POBS(YLCOEFF%I89) - &
              & (YLCOEFF%ZA_23_89 + YLCOEFF%ZB_23_89 * PZEN)
          ELSE
            SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_89_AT_RADIANCE) = POBS(YLCOEFF%I23) - POBS(YLCOEFF%I89)
          ENDIF
        ENDIF    
      ENDIF

      IF (YLCOEFF%I23 > 0 .AND. YLCOEFF%I165 > 0) THEN
        IF(POBS(YLCOEFF%I23) /= RMDI .AND. POBS(YLCOEFF%I165) /= RMDI)THEN
          IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB) THEN
            SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_165_AT_RADIANCE) = POBS(YLCOEFF%I23) - POBS(YLCOEFF%I165) - &
              & (YLCOEFF%ZA_23_165 + YLCOEFF%ZB_23_165 * PZEN)
          ELSE
            SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_23_165_AT_RADIANCE) = POBS(YLCOEFF%I23) - POBS(YLCOEFF%I165)
          ENDIF
        ENDIF    
      ENDIF

      IF (YLCOEFF%I89 > 0 .AND. YLCOEFF%I157 > 0) THEN
        IF(POBS(YLCOEFF%I89) /= RMDI .AND. POBS(YLCOEFF%I157) /= RMDI)THEN
          IF(PLS5 < 0.01_JPRB .AND. PCI5 < 0.01_JPRB) THEN
            SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_89_157_AT_RADIANCE) = POBS(YLCOEFF%I89) - POBS(YLCOEFF%I157) - &
              & (YLCOEFF%ZA_89_157 + YLCOEFF%ZB_89_157 * PZEN)
          ELSE
            SATHDR%DATA(KOBS,SATHDR%SCATTERINDEX_89_157_AT_RADIANCE) = POBS(YLCOEFF%I89) - POBS(YLCOEFF%I157)
          ENDIF
        ENDIF    
      ENDIF

    ELSE

      CALL ABOR1(' MW_CLEARSKY_SCREEN:CALC_SCATTINDEXES: Unknown instrument') 

    ENDIF

  END SUBROUTINE CALC_SCATTINDEXES


END SUBROUTINE MW_CLEARSKY_SCREEN
