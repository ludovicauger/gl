SUBROUTINE SUSC2C

USE PARKIND1 , ONLY : JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOM_YGFL , ONLY : YGFL
USE YOMCT0   , ONLY : LALLOPR, NPRINTLEV, LFPART2
USE YOMGFL   , ONLY : YRGFL
USE GMV_SUBS_MOD , ONLY : SETUP_GMV
USE SURFACE_FIELDS_MIX , ONLY : YRSURF, ALLO_SURF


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

!     Modifications.
!     -------------
!        Original  : 11-08-30
!     ------------------------------------------------------------------

IMPLICIT NONE

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------
ASSOCIATE(&
 & NPROMA=>YRDIM%NPROMA, NGPBLKS=>YRDIM%NGPBLKS, &
 & NFLEVG=>YRDIMV%NFLEVG)
IF (LHOOK) CALL DR_HOOK('SUSC2C',0,ZHOOK_HANDLE)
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
ALLOCATE(YRGFL%GFL(NPROMA,NFLEVG,YGFL%NDIM,NGPBLKS))
IF (LLP) WRITE(NULOUT,9) 'GFL      ',SIZE(YRGFL%GFL),SHAPE(YRGFL%GFL)

IF(LFPART2) DEALLOCATE(YRGFL%GFLSLP)
ALLOCATE(YRGFL%GFLSLP(NPROMA,NFLEVG,YGFL%NDIMSLP,NGPBLKS))
IF (LLP) WRITE(NULOUT,9) 'GFLSLP   ',SIZE(YRGFL%GFLSLP),SHAPE(YRGFL%GFLSLP)

WRITE(NULOUT,*)'YGFL%NDIMPT=',YGFL%NDIMPT
IF(LFPART2) DEALLOCATE(YRGFL%GFLPT)
ALLOCATE(YRGFL%GFLPT(NPROMA,NFLEVG,YGFL%NDIMPT,NGPBLKS))
IF (LLP) WRITE(NULOUT,9) 'GFLPT    ',SIZE(YRGFL%GFLPT),SHAPE(YRGFL%GFLPT)

WRITE(NULOUT,*)'YGFL%NDIMPC=',YGFL%NDIMPC
IF(LFPART2) DEALLOCATE(YRGFL%GFLPC)
ALLOCATE(YRGFL%GFLPC(NPROMA,NFLEVG,YGFL%NDIMPC,NGPBLKS))
IF (LLP) WRITE(NULOUT,9) 'GFLPC    ',SIZE(YRGFL%GFLPC),SHAPE(YRGFL%GFLPC)

!    -------------------------------------------------------------------

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

CALL GSTATS(1939,1)
IF (LHOOK) CALL DR_HOOK('SUSC2C',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUSC2C
