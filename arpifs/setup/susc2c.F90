SUBROUTINE SUSC2C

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOM_YGFL , ONLY : YGFL
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LALLOPR, LFPART2
USE YOMGFL   , ONLY : YRGFL
USE GMV_SUBS_MOD , ONLY : SETUP_GMV
USE SURFACE_FIELDS_MIX , ONLY : YRSURF, ALLO_SURF

!     ------------------------------------------------------------------

IMPLICIT NONE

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

CALL SETUP_GMV

!*        1.2   SURFACE FIELDS

CALL ALLO_SURF(YRSURF)

!*        1.3   ALLOCATE GFL ARRAYS

IF(LFPART2) DEALLOCATE(YRGFL%GFL)
ALLOCATE(YRGFL%GFL(NPROMA,NFLEVG,NDIM,NGPBLKS))
IF (LLP) WRITE(NULOUT,9) 'GFL      ',SIZE(YRGFL%GFL),SHAPE(YRGFL%GFL)

IF(LFPART2) DEALLOCATE(YRGFL%GFLSLP)
ALLOCATE(YRGFL%GFLSLP(NPROMA,NFLEVG,NDIMSLP,NGPBLKS))
IF (LLP) WRITE(NULOUT,9) 'GFLSLP   ',SIZE(YRGFL%GFLSLP),SHAPE(YRGFL%GFLSLP)

WRITE(NULOUT,*)'NDIMPT=',NDIMPT
IF(LFPART2) DEALLOCATE(YRGFL%GFLPT)
ALLOCATE(YRGFL%GFLPT(NPROMA,NFLEVG,NDIMPT,NGPBLKS))
IF (LLP) WRITE(NULOUT,9) 'GFLPT    ',SIZE(YRGFL%GFLPT),SHAPE(YRGFL%GFLPT)

WRITE(NULOUT,*)'NDIMPC=',NDIMPC
IF(LFPART2) DEALLOCATE(YRGFL%GFLPC)
ALLOCATE(YRGFL%GFLPC(NPROMA,NFLEVG,NDIMPC,NGPBLKS))
IF (LLP) WRITE(NULOUT,9) 'GFLPC    ',SIZE(YRGFL%GFLPC),SHAPE(YRGFL%GFLPC)

!    -------------------------------------------------------------------

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

CALL GSTATS(1939,1)
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSC2C',1,ZHOOK_HANDLE)
END SUBROUTINE SUSC2C
