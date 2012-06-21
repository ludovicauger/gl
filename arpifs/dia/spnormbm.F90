SUBROUTINE SPNORMBM(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR,LDNWAVE)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NSPEC2   ,NUMP     ,NSPECG
USE YOMCT0   , ONLY : LELAM
USE YOMGSTATS, ONLY : LSYNCSTATS

#ifdef DOC

!**** *SPNORMBM* - Compute norms in spectral space, multitasking interface

!     Purpose.
!     --------
!        Compute the norm in spectral space for a given level and
!        a given n (and m)

!**   Interface.
!     ----------
!        *CALL* *SPNORMBM(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR,LDNWAVE)

!        Explicit arguments :
!        --------------------
!        PX      : Input array
!        PSN     : spectrum at constant n
!        PSM     : spectrum at constant m
!        KLEV    : number of levels of computation
!        PMET    : Metric
!        KFLEV   : first dimensioning of output arrays.
!        KFLSUR  : first dimensioning of input array.
!        LDNWAVE : .TRUE. to compute spectrum at constant n

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!      Calls SPNORMB.
!      Called by SPNORMBE and SPNORMBL.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-12-20
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!      R. El Khatib 99-02-09 LDNWAVE ; overdimension NSPECG for PMET ; case LELAM
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLSUR 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PX(KFLSUR,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSN(KFLEV,NUMP) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSM(KFLEV,NUMP) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMET(NSPECG) 
LOGICAL           ,INTENT(IN)    :: LDNWAVE 
INTEGER(KIND=JPIM) ::   IMAX, JN, JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "espnormb.intfb.h"
#include "spnormb.intfb.h"

!     ------------------------------------------------------------------

!*       1.    CALL SPNORMB.
!              -------------

IF (LHOOK) CALL DR_HOOK('SPNORMBM',0,ZHOOK_HANDLE)
IMAX=KLEV*NUMP

IF (.NOT.LSYNCSTATS) CALL GSTATS(1048,0)
!$OMP PARALLEL DO SCHEDULE(STATIC,1)  PRIVATE(JN,JLEV)
DO JN=1,NUMP
  DO JLEV=1,KLEV
    IF (.NOT.LELAM) THEN
      CALL SPNORMB(PX,JLEV,JN,PSN,PSM,PMET,KFLEV,KFLSUR,LDNWAVE)
    ELSE
      CALL ESPNORMB(PX,JLEV,JN,PSN,PSM,PMET,KFLEV,KFLSUR,LDNWAVE)
    ENDIF
  ENDDO
ENDDO
!$OMP END PARALLEL DO
IF (.NOT.LSYNCSTATS) CALL GSTATS(1048,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SPNORMBM',1,ZHOOK_HANDLE)
END SUBROUTINE SPNORMBM
