SUBROUTINE SUALCLIA(YDGEOMETRY)

!     PURPOSE.
!     --------

!       This routine allocates space for arrays in PTRSPOR
!       (used in the computation of spectral orography)

!**   INTERFACE.
!     ----------

!     CALL SUALCLIA

!     METHOD.
!     -------

!       The working space is shared and pointers are calculated.

!     EXTERNALS.
!     ----------

!     AUTHORS.
!     --------
!      M. DEQUE  1 FEB 91.

!     MODIFICATIONS.
!     --------------
!      Modified : 01-03-08 S. Alexandru  Add XEXT for the extension zone
!      Modified : 03-01-13 D. Giard      Add XPDL for spectral smoothing
!      Modified : 05-04-04 D. Giard      Remove semi-envelope
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV     ,XPDS     ,XEXT     ,XPDL       

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)   :: YDGEOMETRY
LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
#ifdef __INTEL_COMPILER
INTRINSIC :: SHAPE ! Fails with Intel compiler as it thinks we use ATLAS shape function 
#endif


!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUALCLIA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGLG=>YDDIM%NDGLG, NDLON=>YDDIM%NDLON, NSEFRE=>YDDIM%NSEFRE, &
 & NGPTOT=>YDGEM%NGPTOT)
!     ------------------------------------------------------------------
!*
!     1. PROCESSING.
!        -----------

LLP = NPRINTLEV >= 1 .OR. LALLOPR

ALLOCATE ( XRNM(NSEFRE) )
ALLOCATE ( XSNM(NSEFRE) )
ALLOCATE ( XPDL(NSEFRE) )
ALLOCATE ( XREV(NGPTOT) )
ALLOCATE ( XPDS(NGPTOT) )
ALLOCATE ( XEXT(NDLON,NDGLG) )

IF (LLP) THEN
  WRITE(NULOUT,9) 'XRNM      ',SIZE(XRNM     ),SHAPE(XRNM     )
  WRITE(NULOUT,9) 'XSNM      ',SIZE(XSNM     ),SHAPE(XSNM     )
  WRITE(NULOUT,9) 'XPDL      ',SIZE(XPDL     ),SHAPE(XPDL     )
  WRITE(NULOUT,9) 'XREV      ',SIZE(XREV     ),SHAPE(XREV     )
  WRITE(NULOUT,9) 'XPDS      ',SIZE(XPDS     ),SHAPE(XPDS     )
  WRITE(NULOUT,9) 'XEXT      ',SIZE(XEXT     ),SHAPE(XEXT     )
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALCLIA',1,ZHOOK_HANDLE)
END SUBROUTINE SUALCLIA
