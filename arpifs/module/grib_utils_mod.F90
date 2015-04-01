MODULE GRIB_UTILS_MOD

!     Purpose.
!     --------

!      Set GRIB headers

!     Author.
!     -------
!     Mats Hamrud(ECMWF)

!     Modifications.
!     --------------
!        Original : 2015-01-01
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE GRIB_API_INTERFACE, ONLY : IGRIB_SET_VALUE, IGRIB_GET_VALUE
USE YOM_GRIB_CODES, ONLY : NGRBMX2T3,NGRBMN2T3,NGRB10FG3,NGRBMXTPR3,NGRBMNTPR3,&
 & NGRBMX2T6,NGRBMN2T6,NGRB10FG6,NGRBMXTPR6,NGRBMNTPR6,NGRBZ,NGRBLNSP,NGRBCC,&
 & NGRBSD,NGRBFSR,NGRBCLWC,NGRBCIWC

USE FITSPECTRUM_MOD, ONLY : FITSPECTRUM
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
IMPLICIT NONE
CONTAINS
!================================================================
SUBROUTINE GRIB_SET_PARAMETER(KGRIB_HANDLE,KGRIBCD)

! Purpose - Set GRIB parameter


!     Modifications.
!     --------------
!        Original : 2015-01-01
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIB_HANDLE ! GRIB_API handle
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIBCD      ! Grib paramid code

INTEGER(KIND=JPIM) :: ITABLE,IPARAM
CHARACTER :: CLTYPE*6
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!---------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GRIB_UTILS_MOD:GRIB_SET_PARAMETER',0,ZHOOK_HANDLE)
ITABLE = 128
IPARAM = KGRIBCD
IF(IPARAM > 1000) THEN
  ITABLE = KGRIBCD/1000
  IPARAM = KGRIBCD - ITABLE*1000
ENDIF
CALL IGRIB_GET_VALUE(KGRIB_HANDLE,'type',CLTYPE)
SELECT CASE (CLTYPE(1:2))
CASE('4i','me')
  IF(ITABLE == 128) IPARAM = 200000 + IPARAM
  IF(ITABLE == 210) IPARAM = 211000 + IPARAM
CASE('sg','sf')
  IF(ITABLE == 128) IPARAM = 129000 + IPARAM            
CASE DEFAULT
  IF(ITABLE /= 128) IPARAM = ITABLE*1000 + IPARAM
END SELECT
IF(IPARAM /= 128) CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'paramId',IPARAM)
IF (LHOOK) CALL DR_HOOK('GRIB_UTILS_MOD:GRIB_SET_PARAMETER',1,ZHOOK_HANDLE)

END SUBROUTINE GRIB_SET_PARAMETER
!===========================================================================
SUBROUTINE GRIB_SET_LEVELS(KGRIB_HANDLE,KLEV,KBOT,KTOP,CDLTYPE)

! Purpose - Set GRIB level info


!     Modifications.
!     --------------
!        Original : 2015-01-01
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIB_HANDLE ! GRIB_API handle
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV         ! Level 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTOP         ! Top level (for soil fields)
INTEGER(KIND=JPIM),INTENT(IN)    :: KBOT         ! Bottom level (for soil fields)
CHARACTER         ,INTENT(IN)    :: CDLTYPE*(*)  ! Level type (model, pressure etc.)

CHARACTER(LEN=128) :: CLERR
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GRIB_UTILS_MOD:GRIB_SET_LEVELS',0,ZHOOK_HANDLE)
IF(CDLTYPE(1:2) == 'SF' .OR. CDLTYPE(1:1) == 's') THEN
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'typeOfLevel','surface')
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'level',0)
  IF(KTOP >=0 .AND. KBOT >=0) THEN
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'typeOfLevel','depthBelowLandLayer')
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'topLevel',KTOP)
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'bottomLevel',KBOT)
  ENDIF
ELSEIF(CDLTYPE(1:2) == 'ML' .OR. CDLTYPE(1:1) == 'm') THEN
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'typeOfLevel','hybrid')
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'level',KLEV)
ELSEIF(CDLTYPE(1:2) == 'PL' .OR. CDLTYPE(1:1) == 'p') THEN
  IF(KLEV >= 100) THEN
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'typeOfLevel','isobaricInhPa')
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'level',KLEV/100)
  ELSE
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'typeOfLevel','isobaricInPa')
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'level',KLEV)
  ENDIF
ELSEIF(CDLTYPE(1:2) == 'PV' .OR. CDLTYPE(1:1) == 'v') THEN
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'typeOfLevel','potentialVorticity')
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'level',KLEV)
ELSEIF(CDLTYPE(1:2) == 'TH' .OR. CDLTYPE(1:1) == 't') THEN
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'typeOfLevel','theta')
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'level',KLEV)
ELSE
  WRITE(CLERR,'(2A)') &
   & 'GRIB_UTILS_MOD:GRIB_SET_LEVELS - LEVEL TYPE NOT SUPPORTED ',TRIM(CDLTYPE)
  CALL ABOR1(CLERR)
ENDIF

IF (LHOOK) CALL DR_HOOK('GRIB_UTILS_MOD:GRIB_SET_LEVELS',1,ZHOOK_HANDLE)
END SUBROUTINE GRIB_SET_LEVELS
!=================================================================================
SUBROUTINE GRIB_SET_PACKING(KGRIB_HANDLE,KGRIBCD,CDLTYPE,LDSPEC,LDGRAD,PDATA,KSMAX)
! Purpose - Set GRIB packing


!     Modifications.
!     --------------
!        Original : 2015-01-01
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIB_HANDLE ! GRIB_API handle 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIBCD      ! Grib paramid code
CHARACTER         ,INTENT(IN)    :: CDLTYPE*(*)  ! Level type (model, pressure etc.)
LOGICAL           ,INTENT(IN)    :: LDSPEC       ! TRUE if spectral field
LOGICAL           ,INTENT(IN)    :: LDGRAD       ! TRUE if gradient field
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDATA(:)     ! Field values
INTEGER(KIND=JPIM),INTENT(IN)    :: KSMAX        ! Spectral truncation

INTEGER(KIND=JPIM) :: ISPEC2,IBITSSH,ISTRUNC
REAL(KIND=JPRB)    :: ZP,ZBETA0,ZBETA1
REAL(KIND=JPRB), PARAMETER :: ZMDI=HUGE(ZMDI)
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GRIB_UTILS_MOD:GRIB_SET_PACKING',0,ZHOOK_HANDLE)

IF(LDSPEC) THEN ! Spectral fields
  ISPEC2 = (KSMAX+1)*(KSMAX+2)
  IBITSSH = 16
  IF(KSMAX >= 213) THEN
    ISTRUNC = 20
  ELSE
    ISTRUNC = MIN(10,KSMAX)
  ENDIF
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'numberOfBitsContainingEachPackedValue',IBITSSH)
  IF(KGRIBCD == NGRBZ   .AND. (CDLTYPE(1:2) == 'ML' .OR. CDLTYPE(1:1) == 'm')) THEN
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'laplacianOperator',0.5_JPRB)
  ELSEIF (KGRIBCD == NGRBLNSP.AND. (CDLTYPE(1:2) == 'ML' .OR. CDLTYPE(1:1) == 'm') .AND. .NOT. LDGRAD) THEN
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'laplacianOperator',0.5_JPRB)
  ELSEIF(ISTRUNC < KSMAX ) THEN
    ! Fit line to spectrum for complex spectral packing
    CALL FITSPECTRUM(KSMAX,ISPEC2,PDATA,ISTRUNC,ZBETA0,ZBETA1)
    ZP        = -ZBETA1
    ZP        = MAX(-9.9_JPRB,MIN(9.9_JPRB,ZP))
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'laplacianOperator',ZP)
  ELSE
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'laplacianOperator',0.0_JPRB)
  ENDIF
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'subSetJ',ISTRUNC)
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'subSetK',ISTRUNC)
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'subSetM',ISTRUNC)
ELSE ! Grid point fields
  IF(KGRIBCD == NGRBCC) THEN
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'numberOfBitsContainingEachPackedValue',8)
  ELSEIF(KGRIBCD == NGRBSD.OR.KGRIBCD == NGRBFSR) THEN
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'numberOfBitsContainingEachPackedValue',24)
  ELSEIF(KGRIBCD == NGRBCLWC.AND.(CDLTYPE(1:2) == 'PL' .OR. CDLTYPE(1:1) == 'p')) THEN
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'numberOfBitsContainingEachPackedValue',12)
  ELSEIF(KGRIBCD == NGRBCIWC.AND.(CDLTYPE(1:2) == 'PL' .OR. CDLTYPE(1:1) == 'p')) THEN
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'numberOfBitsContainingEachPackedValue',12)
  ELSEIF(KGRIBCD > 210000 .AND. KGRIBCD < 228000 )  THEN
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'numberOfBitsContainingEachPackedValue',24)
  ELSE
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'numberOfBitsContainingEachPackedValue',16)
  ENDIF
  IF(ANY(PDATA(:) == ZMDI)) THEN
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'bitmapPresent',1)
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'missingValue',ZMDI)
  ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('GRIB_UTILS_MOD:GRIB_SET_PACKING',1,ZHOOK_HANDLE)
END SUBROUTINE GRIB_SET_PACKING
!=================================================================================

SUBROUTINE GRIB_SET_TIME(KGRIB_HANDLE,LDPPSTEPS,KSTEP,PTSTEP,KSTEPINI,LDVAREPS,KLEG,&
 & KFCHO_TRUNC_INI,KFCLENGTH_INI,KREFERENCE,KSTREAM,CDTYPE,KPREVPP,KGRIBCD)

! Purpose - Set GRIB time (step) info


!     Modifications.
!     --------------
!        Original : 2015-01-01
IMPLICIT NONE
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIB_HANDLE ! GRIB_API handle
LOGICAL           ,INTENT(IN)    :: LDPPSTEPS    ! TRUE if fiddling model steps into hours
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP        ! Model step
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSTEP       ! Time step (s)
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEPINI     ! Shift of step (s)
LOGICAL           ,INTENT(IN)    :: LDVAREPS     ! TRUE if VAREPS system with multiple legs
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEG         ! Leg number in VAREPS
INTEGER(KIND=JPIM),INTENT(IN)    :: KFCHO_TRUNC_INI ! ?? see code below
INTEGER(KIND=JPIM),INTENT(IN)    :: KFCLENGTH_INI   ! ?? see code below
INTEGER(KIND=JPIM),INTENT(IN)    :: KREFERENCE      ! ?? see code below
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTREAM         ! MARS stream
CHARACTER         ,INTENT(IN)    :: CDTYPE*(*)      ! MARS type (an, fc etc.)
INTEGER(KIND=JPIM),INTENT(IN)    :: KPREVPP         ! Time of last  post-processing step for parameter
INTEGER(KIND=JPIM),INTENT(IN)    :: KGRIBCD         ! GRIB paramId

INTEGER(KIND=JPIM) :: ISEC,ISEC0,ISECOVERLAP,ISTEPLPP,ISECLPP,ISECSTART
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!--------------------------------------------------------------------------

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('GRIB_UTILS_MOD:GRIB_SET_TIME',0,ZHOOK_HANDLE)
IF( LDPPSTEPS ) THEN
  ISEC  = KSTEP*3600._JPRB  
ELSE
  ISEC  = KSTEP*PTSTEP
ENDIF

IF(TRIM(CDTYPE) == 'fc') THEN
  ISEC = ISEC+KSTEPINI*3600
ENDIF

!* CHANGE GRIB HEADERS TO WRITE FC IF VAREPS

!   Consider a VAREPS system with two legs: ModelA and modelB

!           t=0              ISEC0  ISECOVERLAP
!   ModelA:  |-----------------|----x----|

!                             t=0  ISEC
!   ModelB:                    |----x-------------------|------------|
!
!   In ModelB, to define correctly the time-step in the grib-header,
!   ISEC is shifted by ISEC0. Then, if ISEC is less than ISECOVERLAP
!   data are written in the overlap stream efov (1034-1032), otherwise
!   in stream enfo (1035-1033).

IF(LDVAREPS.AND.(KLEG >= 2)) THEN
  ISEC0=KFCHO_TRUNC_INI*3600
  ISEC =ISEC0+ISEC
  ISECOVERLAP=KFCLENGTH_INI*3600
  IF(ISEC <= ISECOVERLAP .AND. KLEG == 2 ) THEN
    IF(KREFERENCE > 0 ) THEN
      CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stream',1032)
    ELSE
      CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stream',1034)
    ENDIF
  ELSE
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stream',KSTREAM)
  ENDIF
ELSE
  ISEC0=0
ENDIF

CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'timeRangeIndicator',0)

IF(ISEC<= 0) THEN
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stepType','instant')
  IF(TRIM(CDTYPE) /= 'an') THEN
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'timeRangeIndicator',1)
  ENDIF
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stepUnits','s')
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'endStep',ISEC)
ELSE
!   For these parameters apply to time since the last post-processing step
  IF(KPREVPP >= 0) THEN
    ISTEPLPP = KPREVPP
    ISECLPP  = ISTEPLPP*PTSTEP+ISEC0
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stepUnits','s')
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stepType','max')
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'startStep',ISECLPP)
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'endStep',ISEC)
  ELSEIF(KGRIBCD == NGRBMX2T3.OR.KGRIBCD == NGRBMN2T3.OR.KGRIBCD == NGRB10FG3 &
 &   .OR.KGRIBCD == NGRBMXTPR3.OR.KGRIBCD == NGRBMNTPR3) THEN
!       these parameters apply to the last 3 hours
    IF (MOD(ISEC,3600) /= 0) CALL ABOR1('GRIB_CODE_MESSAGE : 3 hour min/max only on whole hours ')
    ISECSTART  = MAX(ISEC-3*3600,ISEC0)
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stepUnits','s')
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stepType','max')
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'startStep',ISECSTART)
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'endStep',ISEC)
  ELSEIF(KGRIBCD == NGRBMX2T6.OR.KGRIBCD == NGRBMN2T6.OR.KGRIBCD == NGRB10FG6 &
 &   .OR.KGRIBCD == NGRBMXTPR6.OR.KGRIBCD == NGRBMNTPR6) THEN
!       these parameters apply to the last 6 hours
    IF (MOD(ISEC,3600) /= 0) CALL ABOR1('GRIB_CODE_MESSAGE : 6 hour min/max only on whole hours ')
    ISECSTART  = MAX(ISEC-6*3600,ISEC0)
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stepUnits','s')
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stepType','max')
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'startStep',ISECSTART)
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'endStep',ISEC)
  ELSE
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stepUnits','s')
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stepType','instant')
    CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'endStep',ISEC)
  ENDIF
ENDIF
! Reset step-units to default(hours) for downstream inquiries
IF(ISEC > 0 .AND. MOD(ISEC,3600) == 0) THEN
  CALL IGRIB_SET_VALUE(KGRIB_HANDLE,'stepUnits','h')
ENDIF

IF (LHOOK) CALL DR_HOOK('GRIB_UTILS_MOD:GRIB_SET_TIME',1,ZHOOK_HANDLE)
END SUBROUTINE GRIB_SET_TIME
!===========================================================================

END MODULE GRIB_UTILS_MOD
