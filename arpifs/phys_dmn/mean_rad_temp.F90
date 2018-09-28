!OPTIONS XOPT(NOEVAL)
SUBROUTINE MEAN_RAD_TEMP(KIDIA,KFDIA,KLON,     &
! - INPUT 1D
 & PMU0,PFRSOS,PFRSODS,PFRSOPS,PFRTHS,PFRTHDS, &
! - OUTPUT 1D
 & PMRT)

! Purpose:
! --------
!   MEAN_RAD_TEMP - Computation of mean radiant temperature.

! Interface:
! ----------
! INPUT:
!   KIDIA    - initial index for horizontal loops
!   KFDIA    - final index for horizontal loops
!   KLON     - horizontal dimension of arrays
!   PMU0     - cosine of solar zenith angle
!   PFRSOS   - net SW flux at the surface
!   PFRSODS  - downward SW flux at the surface (parallel + diffuse)
!   PFRSOPS  - parallel SW flux at the surface
!   PFRTHS   - net LW flux at the surface
!   PFRTHDS  - downward LW flux at the surface (diffuse)
!   
! OUTPUT:
!   PMRT     - mean radiant temperature

! Externals:
! ----------
!   none

! Method:
! -------
!   Mean radiant temperature is defined as the temperature of blackbody
!   enclosure that yields the same radiative exchange with human body
!   as actual environment. Used algorithm does not consider effect of
!   human body on model radiative fluxes (body shadow/reflections are
!   ignored).

! Reference:
! ----------
!   Fanger (1970): Thermal Comfort

! Author:
! -------
!   2018-09, J. Masek

! Modifications:
! --------------
! End Modifications
!-------------------------------------------------------------------------------

USE PARKIND1 ,ONLY : JPIM     ,JPRB
USE YOMCST   ,ONLY : RPI      ,RSIGMA
USE YOMHOOK  ,ONLY : LHOOK    ,DR_HOOK

INTEGER(KIND=JPIM),INTENT(IN) :: KIDIA
INTEGER(KIND=JPIM),INTENT(IN) :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN) :: KLON

REAL(KIND=JPRB),INTENT(IN)  :: PMU0   (KLON)
REAL(KIND=JPRB),INTENT(IN)  :: PFRSOS (KLON)
REAL(KIND=JPRB),INTENT(IN)  :: PFRSODS(KLON)
REAL(KIND=JPRB),INTENT(IN)  :: PFRSOPS(KLON)
REAL(KIND=JPRB),INTENT(IN)  :: PFRTHS (KLON)
REAL(KIND=JPRB),INTENT(IN)  :: PFRTHDS(KLON)
REAL(KIND=JPRB),INTENT(OUT) :: PMRT   (KLON)

INTEGER(KIND=JPIM) :: JLON

REAL(KIND=JPRB) :: ZA2E,ZELEV,ZFP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('MEAN_RAD_TEMP',0,ZHOOK_HANDLE)

! ratio of SW absorptivity to LW emissivity for human body
ZA2E_BODY=0.7_JPRB/0.97_JPRB

! calculate mean radiant temperature
DO JLON=KIDIA,KFDIA

  ! LW contribution
  PMRT(JLON)=PFRTHDS(JLON)-0.5_JPRB*PFRTHS(JLON)

  ! SW contribution (only points with sun above horizon)
  IF ( PMU0(JLON) > 0._JPRB ) THEN
    ZELEV=ASIN(PMU0(JLON))
    ZFP  =0.308_JPRB*COS(ZELEV*(1._JPRB-ZELEV*ZELEV/14.744_JPRB))
    PMRT(JLON)=PMRT(JLON)+ZA2E_BODY*(PFRSODS(JLON)-0.5_JPRB* &
     & (PFRSOPS(JLON)+PFRSOS(JLON))+ZFP*PFRSOPS(JLON)/PMU0(JLON))
  ENDIF

  ! final value
  PMRT(JLON)=SQRT(SQRT((PMRT(JLON)/RSIGMA)))

ENDDO

IF (LHOOK) CALL DR_HOOK('MEAN_RAD_TEMP',1,ZHOOK_HANDLE)

END SUBROUTINE MEAN_RAD_TEMP
