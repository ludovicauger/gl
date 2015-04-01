SUBROUTINE SUGRXFU(KFILE)

!**** *SUGRXFU*  - Initialize the instantaneous fluxes from *FA*

!     Purpose.
!     --------
!           Initialize the instantaneous fluxes fields of the model from FA.

!**   Interface.
!     ----------
!        *CALL* *SUGRXFU(....)*

!        Explicit arguments : KFILE - indicator for which file is to be read
!        ------------------   

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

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
!      T. Wilhelmsson (Sept 2014) Geometry and setup refactoring.
!      P. Marguinaud  (Oct 2014)  Use IOXFU_MOD
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMGEM   , ONLY : YRGEM
USE IOXFU_MOD, ONLY : NIOXFUACT_READ, &
                    & IOXFU_COUNT,    &
                    & IOXFU_SELECTD,  &
                    & IOXFU_SELECTF

USE IOFLDDESC_MOD, ONLY : IOFLDDESC

IMPLICIT NONE

INTEGER (KIND=JPIM), INTENT (IN) :: KFILE 

#include "rdfa2gp.intfb.h"

TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:)
REAL (KIND=JPRB), ALLOCATABLE :: ZBUFL (:,:)
INTEGER (KIND=JPIM) :: IFILE
INTEGER (KIND=JPIM) :: IFNUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUGRXFU',0,ZHOOK_HANDLE)
ASSOCIATE(NGPTOT=>YRGEM%NGPTOT)

IF (KFILE == 7) THEN
  IFILE = 40
ELSE
  IFILE= KFILE
ENDIF

IFNUM = 0
CALL IOXFU_COUNT (NIOXFUACT_READ, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM), ZBUFL (NGPTOT, IFNUM))

  CALL IOXFU_SELECTD (NIOXFUACT_READ, YLFLDSC)

! read & distribute in local buffers
  CALL RDFA2GP (IFNUM, ZBUFL, YLFLDSC, KFILE=IFILE)

! fill model variables
  CALL IOXFU_SELECTF (NIOXFUACT_READ, ZBUFL, YLFLDSC)
  
  DEALLOCATE (YLFLDSC, ZBUFL)

ENDIF 

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGRXFU',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRXFU
