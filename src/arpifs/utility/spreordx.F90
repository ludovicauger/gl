SUBROUTINE SPREORDX(PSPFILE,PSPBUF,LD_FILE_TO_MODEL,LDELAM,&
                   &KNSMAX,KNMSMAX,KNCPL4M,KNISMAX)
!**** *SPREORDX*  - Reorder spectral data from old to new (grib-like) ordering
!                   or the reverse.

!     Purpose.
!     --------
!           Reorder spectral data structure from file ordering to model ordering 
!           or vice-versa.
!           SM : model ordering is the global spectrum ordering used in the model.

!**   Interface.
!     ----------
!        *CALL* *SPREORDX

!        Explicit arguments :
!        --------------------
!        PSPFILE          : Spectral array ready to be used for file
!        PSPBUF           : Spectral (buffer) array ready to be used in model
!        LD_FILE_TO_MODEL : .TRUE. to order from file to model data structure

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-06-10
!        R. El Khatib : 98-02-13 : direct and reverse order ; DM aspect.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib : 30-Mar-2010 : Optimisation (reverse arrays ordering)
!        P. Marguinaud : 01-Jan-2011 : Created from SPREORD
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

REAL (KIND=JPRB),    INTENT (INOUT) :: PSPFILE(:) 
REAL (KIND=JPRB),    INTENT (INOUT) :: PSPBUF(:) 
LOGICAL,             INTENT (IN)    :: LD_FILE_TO_MODEL 
LOGICAL,             INTENT (IN)    :: LDELAM
INTEGER (KIND=JPIM), INTENT (IN)    :: KNSMAX
INTEGER (KIND=JPIM), INTENT (IN), OPTIONAL :: KNMSMAX
INTEGER (KIND=JPIM), INTENT (IN), OPTIONAL :: KNCPL4M (0:)
INTEGER (KIND=JPIM), INTENT (IN), OPTIONAL :: KNISMAX (0:)


REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "espareordx.intfb.h"
#include "spareordx.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPREORDX',0,ZHOOK_HANDLE)

IF (LDELAM) THEN
  CALL ESPAREORDX(PSPFILE,PSPBUF,LD_FILE_TO_MODEL,KNSMAX,KNMSMAX,KNCPL4M,KNISMAX)
ELSE
  CALL SPAREORDX(PSPFILE,PSPBUF,LD_FILE_TO_MODEL,KNSMAX)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPREORDX',1,ZHOOK_HANDLE)
END SUBROUTINE SPREORDX
