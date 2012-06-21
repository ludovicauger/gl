SUBROUTINE SPNORMBM(PX,PSN,PSM,KLEV,PMET,KFLEV,KFLSUR,LDNWAVE)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSPEC2   ,NUMP     ,NSPECG
USE YOMCT0   , ONLY : LELAM    ,LMLTSK
USE YOMMUL   , ONLY : M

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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: INCINT



INTEGER_M, INTENT(IN)  :: KLEV, KFLEV, KFLSUR
LOGICAL, INTENT(IN)  :: LDNWAVE
REAL_B, INTENT   (IN)  :: PX(KFLSUR,NSPEC2), PMET(NSPECG)
REAL_B, INTENT   (OUT) :: PSN(KFLEV,NUMP), PSM(KFLEV,NUMP)

!     LOCAL INTEGER SCALARS
INTEGER_M :: J, IL, ILEVLOC, IMAX, INMLOC, JN, JLEV


!     ------------------------------------------------------------------

!*       1.    CALL SPNORMB.
!              -------------

IMAX=KLEV*NUMP

IF( LMLTSK )THEN

  DO
    IL=INCINT(M,1)
    IF (IL > IMAX) EXIT
    ILEVLOC=1+(IL-1)/NUMP
    INMLOC=MOD(IL-1,NUMP)+1
    IF (.NOT.LELAM) THEN
      CALL SPNORMB(PX,ILEVLOC,INMLOC,PSN,PSM,PMET,KFLEV,KFLSUR,LDNWAVE)
    ELSE
      CALL ESPNORMB(PX,ILEVLOC,INMLOC,PSN,PSM,PMET,KFLEV,KFLSUR,LDNWAVE)
    ENDIF
  ENDDO

ELSE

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

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SPNORMBM
