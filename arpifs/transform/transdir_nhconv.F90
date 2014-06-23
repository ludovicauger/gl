!OCL NOEVAL
SUBROUTINE TRANSDIR_NHCONV(LDMODEL_TO_FILE,PSPD,PSVD,PSNHX)

!* TRANSDIR_NHCONV - Conversion of NH variables (model to file and vice-versa)
!                    Direct spectral transforms.

! Purpose
! -------

! Interface
! ---------
!  * INPUT: 
!    LDMODEL_TO_FILE : switch for model to file / file to model conversion
!    PSPD            : NH pressure departure variable
!    PSVD            : NH vertical divergence variable
!    PSNHX           : NH "X" part of the total divergence.     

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
!   18-Jul-2005 R. Brozkova: old VDAUX => "X" term         
!   13-Oct-2005 K. Yessad  : B-level parallelisation.
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYNA  , ONLY : LNHX
USE YOMGEM   , ONLY : YRGEM
USE YOMSP    , ONLY : SPA3
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!------------------------------------------------------------------------------

IMPLICIT NONE

LOGICAL,INTENT(IN)         :: LDMODEL_TO_FILE 
REAL(KIND=JPRB),INTENT(IN) :: PSPD(YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(IN) :: PSVD(YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(IN) :: PSNHX(YRGEM%NGPTOT,YRDIMV%NFLEVG)

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "reespe.intfb.h"

!------------------------------------------------------------------------------

ASSOCIATE(NFLSUR=>YRDIMV%NFLSUR, NFLEVG=>YRDIMV%NFLEVG, &
 & NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('TRANSDIR_NHCONV',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

!* 1. TRANSFORM NH FIELDS BACK TO SPECTRAL SPACE
!     ------------------------------------------

! * pressure departure variable
CALL REESPE(NFLSUR,NFLEVG,SPA3%SPD,PSPD)

! * pseudo vertical divergence variable
CALL REESPE(NFLSUR,NFLEVG,SPA3%SVD,PSVD)

! * transform only if transformation
!   from file to model (to initialize NHX variable)
IF ( LNHX.AND.(.NOT.LDMODEL_TO_FILE) ) THEN
  ! "X" part of the total divergence
  CALL REESPE(NFLSUR,NFLEVG,SPA3%NHX,PSNHX)
ENDIF

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('TRANSDIR_NHCONV',1,ZHOOK_HANDLE)

END ASSOCIATE
END SUBROUTINE TRANSDIR_NHCONV

