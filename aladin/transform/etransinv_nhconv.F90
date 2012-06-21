SUBROUTINE ETRANSINV_NHCONV(&
 ! ----- OUTPUT --------------------------------------------------------------
 & PU,PV,PT,PTL,PTM,PSPD,PSPDL,PSPDM,PSVD,PSP,PSPL,PSPM, &
 & PQ,PQL,PQM,PL,PLL,PLM,PI,PIL,PIM,PR,PS,PG &
 &)

#ifdef DOC
!* ETRANSINV_NHCONV - Conversion of NH variables (model to file and vice-versa)
!                     Inverse transforms for ALADIN

! Purpose
! -------

! Interface
! ---------
!  * OUTPUT:
!     PU     : U-wind
!     PV     : V-wind
!     PT     : temperature
!     PTL    : zonal comp of grad(temperature)
!     PTM    : merid comp of grad(temperature)
!     PSPD   : NH pressure departure variable "spd"
!     PSPDL  : zonal comp of grad(spd)
!     PSPDM  : merid comp of grad(spd)
!     PSVD   : NH vertical divergence variable "svd"
!     PSP    : log(prehyd)
!     PSPL   : zonal comp of grad(log(prehyd))
!     PSPM   : merid comp of grad(log(prehyd))
!     PQ     : moisture
!     PQL    : zonal comp of grad(moisture)
!     PQM    : merid comp of grad(moisture)
!     PL     : liquid water
!     PLL    : zonal comp of grad(liquid water)
!     PLM    : merid comp of grad(liquid water)
!     PI     : ice
!     PIL    : zonal comp of grad(ice)
!     PIM    : merid comp of grad(ice)
!     PR     : rain
!     PS     : snow
!     PG     : graupels

! Externals
! ---------

! Method
! ------
!   See documentation

! Reference
! ---------

! Author
! ------
!   27-Jan-2005 K. Yessad (after old part 2 of GNHPDVDCONV)

! Modifications
! -------------
! End Modifications
!------------------------------------------------------------------------------
#endif

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2   
USE YOMDYNA  , ONLY : NVDVAR   ,NPDVAR
USE YOMGEM   , ONLY : NGPTOT
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,SPW      , &
 &                    SPS      ,SPSPD    ,SPSVD    ,SPSP     ,SPUB     , &
 &                    SPVB
USE YOM_YGFL , ONLY : YQ       ,YL       ,YI

!------------------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB),INTENT(OUT) :: PU   (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PV   (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PT   (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PTL  (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PTM  (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PSPD (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PSPDL(NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PSPDM(NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PSVD (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PSP  (NGPTOT)
REAL(KIND=JPRB),INTENT(OUT) :: PSPL (NGPTOT)
REAL(KIND=JPRB),INTENT(OUT) :: PSPM (NGPTOT)
REAL(KIND=JPRB),INTENT(OUT) :: PQ   (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PQL  (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PQM  (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PL   (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PLL  (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PLM  (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PI   (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PIL  (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PIM  (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PR   (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PS   (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(OUT) :: PG   (NGPTOT,NFLEVG)

!------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV

REAL(KIND=JPRB) :: ZMEANU(1)
REAL(KIND=JPRB) :: ZMEANV(1)
REAL(KIND=JPRB) :: ZSPEC (1,NSPEC2)
REAL(KIND=JPRB) :: ZSPEC2(1,NSPEC2)
REAL(KIND=JPRB) :: ZRMOUT(NGPTOT,6,NFLEVG)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

INTERFACE
#include "einv_trans.h"
END INTERFACE

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRANSINV_NHCONV',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

!* 1. TRANSFORM SPECTRAL FIELDS TO GRID POINT SPACE
!     ---------------------------------------------


!  1.1 GMV variables

DO JLEV = 1,NFLEVG

  ! * vorticity, divergence, wind
  IF ( NVDVAR == 4 ) THEN

    ZSPEC (1,1:NSPEC2)=SPVOR(JLEV,1:NSPEC2)
    ZSPEC2(1,1:NSPEC2)=SPDIV(JLEV,1:NSPEC2)

    ZMEANU(1)=SPUB(JLEV)
    ZMEANV(1)=SPVB(JLEV)
    CALL EINV_TRANS(PSPVOR=ZSPEC,PSPDIV=ZSPEC2,PGP=ZRMOUT, &
     & LDVORGP=.TRUE.,LDDIVGP=.TRUE.,LDUVDER=.TRUE., &
     & PMEANU=ZMEANU,PMEANV=ZMEANV,KPROMA=NGPTOT)  
    PU  (1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,3,1)
    PV  (1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,4,1)

  ENDIF ! NVDVAR

  ! * temperature
  ZSPEC(1,1:NSPEC2)=SPT(JLEV,1:NSPEC2)
  CALL EINV_TRANS(PSPSCALAR=ZSPEC,PGP=ZRMOUT,LDSCDERS=.TRUE.,&
   & KPROMA=NGPTOT)  
  PT (1:NGPTOT,JLEV) = ZRMOUT(1:NGPTOT,1,1)
  PTM(1:NGPTOT,JLEV) = ZRMOUT(1:NGPTOT,2,1)
  PTL(1:NGPTOT,JLEV) = ZRMOUT(1:NGPTOT,3,1)

  ! * NH pressure departure variable
  ZSPEC(1,1:NSPEC2)=SPSPD(JLEV,1:NSPEC2)
  CALL EINV_TRANS(PSPSCALAR=ZSPEC,PGP=ZRMOUT,LDSCDERS=.TRUE.,KPROMA=NGPTOT)
  PSPD (1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,1,1)
  PSPDM(1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,2,1)
  PSPDL(1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,3,1)

  ! * NH vertical divergence variable
  ZSPEC(1,1:NSPEC2)=SPSVD(JLEV,1:NSPEC2)
  CALL EINV_TRANS(PSPSCALAR=ZSPEC,PGP=ZRMOUT,LDSCDERS=.FALSE.,KPROMA=NGPTOT)
  PSVD(1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,1,1)

ENDDO ! JLEV = 1,NFLEVG


!  1.2 GMVS variables

IF ( NPDVAR == 2 ) THEN

  ! * surface pressure
  ZSPEC(1,1:NSPEC2)=SPSP(1:NSPEC2)
  CALL EINV_TRANS(PSPSCALAR=ZSPEC,PGP=ZRMOUT,LDSCDERS=.TRUE.,KPROMA=NGPTOT)
  PSP (1:NGPTOT)=ZRMOUT(1:NGPTOT,1,1)
  PSPM(1:NGPTOT)=ZRMOUT(1:NGPTOT,2,1)
  PSPL(1:NGPTOT)=ZRMOUT(1:NGPTOT,3,1)

ENDIF


!  1.3 GFL variables

! remark: this part has to be rewritten in the future with
!  "global treatment of GFL".

DO JLEV = 1,NFLEVG

  IF ( NVDVAR == 4 ) THEN

    ! * specific humidity
    IF (YQ%LSP) THEN
      ZSPEC(1,1:NSPEC2)=SPQ(JLEV,1:NSPEC2)
      CALL EINV_TRANS(PSPSCALAR=ZSPEC,PGP=ZRMOUT,LDSCDERS=.TRUE., &
       & KPROMA=NGPTOT)
      PQ (1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,1,1)
      PQM(1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,2,1)
      PQL(1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,3,1)
    ELSE
      PQ (1:NGPTOT,JLEV)=0.0_JPRB
      PQM(1:NGPTOT,JLEV)=0.0_JPRB
      PQL(1:NGPTOT,JLEV)=0.0_JPRB
    ENDIF

    ! * specific mass of liquid
    IF (YL%LSP) THEN
      ZSPEC(1,1:NSPEC2)=SPW(JLEV,1:NSPEC2)
      CALL EINV_TRANS(PSPSCALAR=ZSPEC,PGP=ZRMOUT,LDSCDERS=.TRUE., &
       & KPROMA=NGPTOT)
      PL (1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,1,1)
      PLM(1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,2,1)
      PLL(1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,3,1)
    ELSE
      PL (1:NGPTOT,JLEV)=0.0_JPRB
      PLM(1:NGPTOT,JLEV)=0.0_JPRB
      PLL(1:NGPTOT,JLEV)=0.0_JPRB
    ENDIF

    ! * specific mass of ice
    IF (YI%LSP) THEN
      ZSPEC(1,1:NSPEC2)=SPS(JLEV,1:NSPEC2)
      CALL EINV_TRANS(PSPSCALAR=ZSPEC,PGP=ZRMOUT,LDSCDERS=.TRUE., &
       & KPROMA=NGPTOT)
      PI (1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,1,1)
      PIM(1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,2,1)
      PIL(1:NGPTOT,JLEV)=ZRMOUT(1:NGPTOT,3,1)
    ELSE
      PI (1:NGPTOT,JLEV)=0.0_JPRB
      PIM(1:NGPTOT,JLEV)=0.0_JPRB
      PIL(1:NGPTOT,JLEV)=0.0_JPRB
    ENDIF

    ! * Rain, graupel and snow for AROME
    PR(1:NGPTOT,JLEV) =0.0_JPRB
    PS(1:NGPTOT,JLEV) =0.0_JPRB
    PG(1:NGPTOT,JLEV) =0.0_JPRB

  ENDIF ! NVDVAR

ENDDO ! JLEV = 1,NFLEVG

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRANSINV_NHCONV',1,ZHOOK_HANDLE)

END SUBROUTINE ETRANSINV_NHCONV

