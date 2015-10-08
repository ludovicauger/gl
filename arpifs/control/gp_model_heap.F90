SUBROUTINE GP_MODEL_HEAP(YDGEOMETRY,YDFIELDS,CDCONF,LD_DFISTEP,PTRAJEC)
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
! O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! -------------
! End Modifications
!-------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

USE PTRSLB1 , ONLY  :YRPTRSLB1
USE PTRSLB2 , ONLY  :YRPTRSLB2
USE EINT_MOD , ONLY : YRSL
USE INTDYNSL_MOD,ONLY : YYTLSCAW
USE YOMTRAJ  , ONLY : TRAJ_TYPE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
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

ALLOCATE(IL0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,0:3,YDGEOMETRY%YRDIM%NGPBLKS))
ALLOCATE(ZLSCAW(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG,YYTLSCAW%NDIM,YDGEOMETRY%YRDIM%NGPBLKS))
ALLOCATE(ZSLBUF1(YRSL%NASLB1,YRPTRSLB1%NFLDSLB1))
ALLOCATE(ZSLBUF2(YDGEOMETRY%YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2,YDGEOMETRY%YRDIM%NGPBLKS))
CALL GP_MODEL(YDGEOMETRY,YDFIELDS,CDCONF,LD_DFISTEP,PTRAJEC,IL0,ZLSCAW,ZSLBUF1,ZSLBUF2)
DEALLOCATE(ZSLBUF2)
DEALLOCATE(ZSLBUF1)
DEALLOCATE(ZLSCAW)
DEALLOCATE(IL0)

IF (LHOOK) CALL DR_HOOK('GP_MODEL_HEAP',1,ZHOOK_HANDLE)

END SUBROUTINE GP_MODEL_HEAP
