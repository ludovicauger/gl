!OCL NOEVAL
SUBROUTINE ETRANSDIR_NHCONV(LDMODEL_TO_FILE,PSPD,PSVD,PSNHX)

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
!    PSNHX           : NH "X" part of the total divergence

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
!   17-Jul-2005 R. Brozkova     : old VDAUX => "X" term variable
!   13-Oct-2005 K. Yessad       : B-level parallelisation.
! End Modifications
!------------------------------------------------------------------------------
#endif

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMDIM   , ONLY : NFLSUR   ,NFLEVG
USE YOMDYNA  , ONLY : NVDVAR   ,LGWADV
USE YOMGEM   , ONLY : NGPTOT
USE YOMSP    , ONLY : SPSPD    ,SPSVD    ,SPNHX

USE YOMLUN   , ONLY : NULOUT

!------------------------------------------------------------------------------

IMPLICIT NONE

LOGICAL,INTENT(IN)         :: LDMODEL_TO_FILE 
REAL(KIND=JPRB),INTENT(IN) :: PSPD(NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(IN) :: PSVD(NGPTOT,NFLEVG)
REAL(KIND=JPRB),INTENT(IN) :: PSNHX(NGPTOT,NFLEVG)

!------------------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "ereespe.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRANSDIR_NHCONV',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

!* 1. TRANSFORM NH FIELDS BACK TO SPECTRAL SPACE
!     ------------------------------------------

write (nulout,*)
write (nulout,*) ' Entering ETRANSDIR_NHCONV '
write (nulout,*)
call flush(nulout)

! * pressure departure variable
CALL EREESPE(NFLSUR,NFLEVG,SPSPD,PSPD)
                                                                                
! * pseudo vertical divergence variable
CALL EREESPE(NFLSUR,NFLEVG,SPSVD,PSVD)
 
! * transform only if transformation
!   from file to model (to initialize NHX variable)
IF ( (NVDVAR == 4).AND.(.NOT.LGWADV).AND.(.NOT.LDMODEL_TO_FILE) ) THEN
  ! "X" part of the total divergence
  CALL EREESPE(NFLSUR,NFLEVG,SPNHX,PSNHX)
ENDIF

write (nulout,*)
write (nulout,*) ' Exiting ETRANSDIR_NHCONV '
write (nulout,*)
call flush(nulout)

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('ETRANSDIR_NHCONV',1,ZHOOK_HANDLE)

END SUBROUTINE ETRANSDIR_NHCONV

