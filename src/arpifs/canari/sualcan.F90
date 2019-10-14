SUBROUTINE SUALCAN(YDGEOMETRY)
!****-------------------------------------------------------------------
!**** *SUALCAN* - Allocate additional space for analysis grid.
!****  -------  - Allocate space for diagnostic fields.
!****           - Compute the absolute address for each field
!****-------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIMO  , ONLY : NOBTOT
USE YOMLUN   , ONLY : NULOUT
USE QALORI   , ONLY : QCAGUE  
USE QAGPSF   , ONLY : RSGHUM   ,RSGPHI

IMPLICIT NONE

!**---------------------------------------------------------------------
!**      1.    ALLOCATE SPACE FOR ARRAYS.
!**            -------------------------

TYPE(GEOMETRY), INTENT(IN) :: YDGEOMETRY
REAL(KIND=JPRB) :: ZHOOK_HANDLE
CHARACTER :: CLFORM*50
#ifdef __INTEL_COMPILER
INTRINSIC :: SHAPE ! Fails with Intel compiler as it thinks we use ATLAS shape function
#endif


IF (LHOOK) CALL DR_HOOK('SUALCAN',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT)
ALLOCATE(QCAGUE(2,NGPTOT))
ALLOCATE(RSGPHI(NFLEVG,NGPTOT))
ALLOCATE(RSGHUM(NFLEVG,NGPTOT))

CLFORM="(1X,'ARRAY ',A10,' ALLOCATED ',8I8)"
WRITE(NULOUT,CLFORM)'QCAGUE    ',SIZE(QCAGUE    ),SHAPE(QCAGUE    )
WRITE(NULOUT,CLFORM)'RSGPHI    ',SIZE(RSGPHI    ),SHAPE(RSGPHI    )
WRITE(NULOUT,CLFORM)'RSGHUM    ',SIZE(RSGHUM    ),SHAPE(RSGHUM    )

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALCAN',1,ZHOOK_HANDLE)
END SUBROUTINE SUALCAN
