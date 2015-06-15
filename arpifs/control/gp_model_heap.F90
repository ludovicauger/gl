SUBROUTINE GP_MODEL_HEAP(YDFIELDS,CDCONF,LD_DFISTEP,PTRAJEC)
!****-------------------------------------------------------------------
!**** *GP_MODEL_HEAP* - Grid-point model
!****-------------------------------------------------------------------
!     Purpose.   gp_model driver using memory on heap for large arrays
!     --------

!**   Interface.
!     ----------
!        *CALL* *GP_MODEL_HEAP (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   See includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R. El Khatib *Meteo-France* 02-Oct-2014

! Modifications
! O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! -------------
! End Modifications
!-------------------------------------------------------------------------------

USE FIELDS_MOD , ONLY : FIELDS
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE PTRSLB1 , ONLY  :YRPTRSLB1
USE PTRSLB2 , ONLY  :YRPTRSLB2
USE EINT_MOD , ONLY : YRSL
USE INTDYNSL_MOD,ONLY : YYTLSCAW
USE YOMTRAJ  , ONLY : TRAJ_TYPE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(FIELDS), INTENT(INOUT)      :: YDFIELDS
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF
LOGICAL           ,INTENT(IN)    :: LD_DFISTEP
TYPE(TRAJ_TYPE)   ,INTENT(INOUT) :: PTRAJEC
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM), ALLOCATABLE :: IL0(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZLSCAW(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZSLBUF1(:,:), ZSLBUF2(:,:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "gp_model.intfb.h"

IF (LHOOK) CALL DR_HOOK('GP_MODEL_HEAP',0,ZHOOK_HANDLE)

ALLOCATE(IL0(YRDIM%NPROMA,YRDIMV%NFLEVG,0:3,YRDIM%NGPBLKS))
ALLOCATE(ZLSCAW(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTLSCAW%NDIM,YRDIM%NGPBLKS))
ALLOCATE(ZSLBUF1(YRSL%NASLB1,YRPTRSLB1%NFLDSLB1))
ALLOCATE(ZSLBUF2(YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2,YRDIM%NGPBLKS))
CALL GP_MODEL(YDFIELDS,CDCONF,LD_DFISTEP,PTRAJEC,IL0,ZLSCAW,ZSLBUF1,ZSLBUF2)
DEALLOCATE(ZSLBUF2)
DEALLOCATE(ZSLBUF1)
DEALLOCATE(ZLSCAW)
DEALLOCATE(IL0)

IF (LHOOK) CALL DR_HOOK('GP_MODEL_HEAP',1,ZHOOK_HANDLE)

END SUBROUTINE GP_MODEL_HEAP
