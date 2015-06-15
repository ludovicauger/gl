SUBROUTINE SUSC2C(YDGFL,YDGMV,YDGMV5,YDSURF)

!**** *SUSC2C*  Allocate fields in gridpoint space

!     Purpose.
!     -------
!        Extracted allocations from SUSC2B which belong to the OOPS
!        fieldset object.

!     Interface.
!     ---------
!        *CALL*  *SUSC2C*

!        Explicit arguments : None
!        ------------------

!        Implicit arguments : see above "USE MODULE"
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        ALLO_SURF, SETUP_GMV

!     Author.
!     ------
!        Tomas Wilhelmsson  * ECMWF *
!        Original  : 11-08-30

!     Modifications.
!     -------------
!      K. Yessad (July 2014): Move some variables.
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE SURFACE_FIELDS_MIX , ONLY : TSURF, ALLO_SURF
USE YOMGFL   , ONLY : TGFL
USE YOMGMV   , ONLY : TGMV
USE YOMGMV5  , ONLY : TGMV5
USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOM_YGFL , ONLY : YGFL
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LALLOPR
USE GMV_SUBS_MOD , ONLY : SETUP_GMV

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(TGMV5), INTENT(INOUT) :: YDGMV5
TYPE(TSURF), INTENT(INOUT) :: YDSURF
LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUSC2C',0,ZHOOK_HANDLE)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIMPC=>YGFL%NDIMPC, NDIMPT=>YGFL%NDIMPT, &
 & NDIMSLP=>YGFL%NDIMSLP, &
 & NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, &
 & NFLEVG=>YRDIMV%NFLEVG)
!    -------------------------------------------------------------------

CALL GSTATS(1939,0)

LLP = NPRINTLEV >= 1.OR. LALLOPR

!*        1.  BUFFER ALLOCATIONS.
!         -----------------------

!         1.1   SETUP GMV STRUCTURE

CALL SETUP_GMV(YDGMV,YDGMV5)

!*        1.2   SURFACE FIELDS

CALL ALLO_SURF(YDSURF)

!*        1.3   ALLOCATE GFL ARRAYS

ALLOCATE(YDGFL%GFL(NPROMA,NFLEVG,NDIM,NGPBLKS))
IF (LLP) WRITE(NULOUT,9) 'GFL      ',SIZE(YDGFL%GFL),SHAPE(YDGFL%GFL)

ALLOCATE(YDGFL%GFLSLP(NPROMA,NFLEVG,NDIMSLP,NGPBLKS))
IF (LLP) WRITE(NULOUT,9) 'GFLSLP   ',SIZE(YDGFL%GFLSLP),SHAPE(YDGFL%GFLSLP)

WRITE(NULOUT,*)'NDIMPT=',NDIMPT
ALLOCATE(YDGFL%GFLPT(NPROMA,NFLEVG,NDIMPT,NGPBLKS))
IF (LLP) WRITE(NULOUT,9) 'GFLPT    ',SIZE(YDGFL%GFLPT),SHAPE(YDGFL%GFLPT)

WRITE(NULOUT,*)'NDIMPC=',NDIMPC
ALLOCATE(YDGFL%GFLPC(NPROMA,NFLEVG,NDIMPC,NGPBLKS))
IF (LLP) WRITE(NULOUT,9) 'GFLPC    ',SIZE(YDGFL%GFLPC),SHAPE(YDGFL%GFLPC)

!    -------------------------------------------------------------------

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

CALL GSTATS(1939,1)
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSC2C',1,ZHOOK_HANDLE)
END SUBROUTINE SUSC2C
