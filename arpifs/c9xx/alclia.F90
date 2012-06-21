SUBROUTINE ALCLIA

!     PURPOSE.
!     --------

!       This routine allocates space for arrays in PTRSPOR
!       (used in the computation of spectral orography)

!**   INTERFACE.
!     ----------

!     CALL ALCLIA

!     METHOD.
!     -------

!       The working space is shared and pointers are calculated.

!     EXTERNALS.
!     ----------

!     AUTHORS.
!     --------

!        M. DEQUE  1 FEB 91.
!     Modified by R. EL Khatib : 94-03-08 comdeck PTRSPOR
!     Modified : 95-12-22 M.Hamrud    Change of XREV,XPDS layout
!     Modified : 99-06-22 P.Marguinaud,Y.Moudden modified envelope 
!     Modified : 99-07-21 D. Giard  Add diagnostic array 
!     Modified : 99-09-21 V. Ivanovici  Add diagnostic array for ALADIN 
!     Modified : 01-03-08 S. Alexandru  Add XEXT for the extension zone

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPRINTLEV,LALLOPR  ,LELAM
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NSEFRE   ,NSMAX    ,NMSMAX   ,NDLON    ,NDGLG
USE YOMGEM   , ONLY : NGPTOT
USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV     ,XPDS     ,&
 & XENM     ,XPDE     ,XDIA     ,XDIAN    ,XDIAM    ,XEXT  

IMPLICIT NONE

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
!*
!     1. PROCESSING.
!        -----------

IF (LHOOK) CALL DR_HOOK('ALCLIA',0,ZHOOK_HANDLE)
LLP = NPRINTLEV >= 1 .OR. LALLOPR

ALLOCATE ( XRNM(NSEFRE) )
ALLOCATE ( XSNM(NSEFRE) )
ALLOCATE ( XREV(NGPTOT) )
ALLOCATE ( XPDS(NGPTOT) )
ALLOCATE ( XENM(NSEFRE) )
ALLOCATE ( XPDE(NSEFRE) )
ALLOCATE ( XDIA(0:NSMAX) )
ALLOCATE ( XEXT(NDLON,NDGLG) )
IF (LELAM) THEN
  ALLOCATE ( XDIAN(0:NSMAX) )
  ALLOCATE ( XDIAM(0:NMSMAX) )
ENDIF

IF (LLP) THEN
  WRITE(NULOUT,9) 'XRNM      ',SIZE(XRNM     ),SHAPE(XRNM     )
  WRITE(NULOUT,9) 'XSNM      ',SIZE(XSNM     ),SHAPE(XSNM     )
  WRITE(NULOUT,9) 'XREV      ',SIZE(XREV     ),SHAPE(XREV     )
  WRITE(NULOUT,9) 'XPDS      ',SIZE(XPDS     ),SHAPE(XPDS     )
  WRITE(NULOUT,9) 'XENM      ',SIZE(XENM     ),SHAPE(XENM     )
  WRITE(NULOUT,9) 'XPDE      ',SIZE(XPDE     ),SHAPE(XPDE     )
  WRITE(NULOUT,9) 'XDIA      ',SIZE(XDIA     ),SHAPE(XDIA     )
  WRITE(NULOUT,9) 'XEXT      ',SIZE(XEXT     ),SHAPE(XEXT     )
  IF (LELAM) THEN
    WRITE(NULOUT,9) 'XDIAN     ',SIZE(XDIAN    ),SHAPE(XDIAN    )
    WRITE(NULOUT,9) 'XDIAM     ',SIZE(XDIAM    ),SHAPE(XDIAM    )
  ENDIF
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (LHOOK) CALL DR_HOOK('ALCLIA',1,ZHOOK_HANDLE)
END SUBROUTINE ALCLIA
