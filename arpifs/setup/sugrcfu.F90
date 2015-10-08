SUBROUTINE SUGRCFU(YDGEOMETRY,KFILE)

!**** *SUGRCFU*  - Initialize the cumulative fluxes from *FA*

!     Purpose.
!     --------
!           Initialize the cumulative fluxes fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRCFU(....)*

!        Explicit arguments : KFILE - indicator for which file is to be read
!        ------------------

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!            OPENFA

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!      R. El Khatib  *METEO-FRANCE*
!      Original : 97-12-05

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      P. Marguinaud  (Oct 2014)  Use IOFU_MOD
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE IOFU_MOD, ONLY : NIOFUACT_READ,&
                   & IOFU_COUNT,&
                   & IOFU_SELECTD,&
                   & IOFU_SELECTF


USE IOFLDDESC_MOD, ONLY : IOFLDDESC

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT)      :: YDGEOMETRY
INTEGER (KIND=JPIM), INTENT(IN)    :: KFILE 

#include "rdfa2gp.intfb.h"

TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:)
REAL (KIND=JPRB), ALLOCATABLE :: ZBUFL (:,:)
INTEGER (KIND=JPIM) :: IFILE
INTEGER (KIND=JPIM) :: IFNUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUGRCFU',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT)
IF (KFILE == 6) THEN
  IFILE = 30
ELSE
  IFILE = KFILE
ENDIF

IFNUM = 0
CALL IOFU_COUNT (NIOFUACT_READ, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM), ZBUFL (NGPTOT, IFNUM))

  CALL IOFU_SELECTD(YDGEOMETRY,NIOFUACT_READ, YLFLDSC)

! read & distribute in local buffers
  CALL RDFA2GP(YDGEOMETRY,IFNUM, ZBUFL, YLFLDSC, KFILE=IFILE)

! fill model variables
  CALL IOFU_SELECTF(YDGEOMETRY,NIOFUACT_READ, ZBUFL, YLFLDSC)
  
  DEALLOCATE (YLFLDSC, ZBUFL)

ENDIF 


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGRCFU',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRCFU
