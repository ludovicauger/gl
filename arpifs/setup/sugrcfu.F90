SUBROUTINE SUGRCFU(KFILE)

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
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMGEM   , ONLY : YRGEM
USE IOFU_MOD, ONLY : NIOFUACT_READ, &
                   & IOFU_COUNT,    &
                   & IOFU_SELECTD,  &
                   & IOFU_SELECTF


USE IOFLDDESC_MOD, ONLY : IOFLDDESC

IMPLICIT NONE
INTEGER (KIND=JPIM), INTENT(IN)    :: KFILE 

#include "rdfa2gp.intfb.h"

TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:)
REAL (KIND=JPRB), ALLOCATABLE :: ZBUFL (:,:)
INTEGER (KIND=JPIM) :: IFILE
INTEGER (KIND=JPIM) :: IFNUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

ASSOCIATE(NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('SUGRCFU',0,ZHOOK_HANDLE)

IF (KFILE == 6) THEN
  IFILE = 30
ELSE
  IFILE = KFILE
ENDIF

IFNUM = 0
CALL IOFU_COUNT (NIOFUACT_READ, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM), ZBUFL (NGPTOT, IFNUM))

  CALL IOFU_SELECTD (NIOFUACT_READ, YLFLDSC)

! read & distribute in local buffers
  CALL RDFA2GP (IFNUM, ZBUFL, YLFLDSC, KFILE=IFILE)

! fill model variables
  CALL IOFU_SELECTF (NIOFUACT_READ, ZBUFL, YLFLDSC)
  
  DEALLOCATE (YLFLDSC, ZBUFL)

ENDIF 


IF (LHOOK) CALL DR_HOOK('SUGRCFU',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUGRCFU

