SUBROUTINE ETRANSDIR_NHCONV(LDMODEL_TO_FILE,PSPD,PSVD,PSVDAUX)

#ifdef DOC
!* ETRANSDIR_NHCONV - Conversion of NH variables (model to file and vice-versa)
!                     Direct spectral transforms (ALADIN)

! Purpose
! -------

! Interface
! ---------
!  * INPUT: 
!    LDMODEL_TO_FILE : switch for model to file / file to model conversion
!    PSPD            : NH pressure departure variable
!    PSVD            : NH vertical divergence variable
!    PSVDAUX         : NH auxiliary vertical divergence variable

! Externals
! ---------

! Method
! ------
!   See documentation

! Reference
! ---------

! Author
! ------
!   27-Jan-2005 K. Yessad (after old part 5 of GNHPDVDCONV)

! Modifications
! -------------
! End Modifications
!------------------------------------------------------------------------------
#endif

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMAUX   , ONLY : SPVDAUX
USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2
USE YOMDYNA  , ONLY : NVDVAR
USE YOMGEM   , ONLY : NGPTOT
USE YOMSP    , ONLY : SPSPD    ,SPSVD

!------------------------------------------------------------------------------

IMPLICIT NONE

LOGICAL,INTENT(IN)         :: LDMODEL_TO_FILE 
REAL(KIND=JPRB),INTENT(IN) :: PSPD   (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(IN) :: PSVD   (NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(IN) :: PSVDAUX(NGPTOT,NFLEVG)

!------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JLEV
REAL(KIND=JPRB) :: ZSPEC (1,NSPEC2)
REAL(KIND=JPRB) :: ZRM   (NGPTOT,1,1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

INTERFACE
#include "edir_trans.h"
END INTERFACE

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRANSDIR_NHCONV',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

!* 1. TRANSFORM NH FIELDS BACK TO SPECTRAL SPACE
!     ------------------------------------------

DO JLEV=1,NFLEVG

  ! * pressure departure variable
  ZRM(1:NGPTOT,1,1)=PSPD(1:NGPTOT,JLEV)
  CALL EDIR_TRANS(PSPSCALAR=ZSPEC,PGP=ZRM,KPROMA=NGPTOT)
  SPSPD(JLEV,1:NSPEC2)=ZSPEC(1,1:NSPEC2)

  ! pseudo vertical divergence variable
  ZRM(1:NGPTOT,1,1)=PSVD(1:NGPTOT,JLEV)
  CALL EDIR_TRANS(PSPSCALAR=ZSPEC,PGP=ZRM,KPROMA=NGPTOT)
  SPSVD(JLEV,1:NSPEC2)=ZSPEC(1,1:NSPEC2)

  ! transform only if transformation
  ! from file to model (to initialize AUX variable)
  IF ( (NVDVAR == 4).AND.(.NOT.LDMODEL_TO_FILE) ) THEN
    ! auxiliary pseudo vertical divergence
    ZRM(1:NGPTOT,1,1)=PSVDAUX(1:NGPTOT,JLEV)
    CALL EDIR_TRANS(PSPSCALAR=ZSPEC,PGP=ZRM,KPROMA=NGPTOT)
    SPVDAUX(JLEV,1:NSPEC2)=ZSPEC(1,1:NSPEC2)
  ENDIF

ENDDO

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRANSDIR_NHCONV',1,ZHOOK_HANDLE)

END SUBROUTINE ETRANSDIR_NHCONV

