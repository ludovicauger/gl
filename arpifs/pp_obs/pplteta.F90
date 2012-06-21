SUBROUTINE PPLTETA(KPROMA,KSTART,KPROF,KFLEV,PRPRESF,PTETA,&
                   &PXTETA,PRPRES,PRLNPRES)

#ifdef DOC

!**** *PPLTETA*    Compute the pressures of the THETA level

!      PURPOSE.
!      --------
!           COMPUTE THE PRESSURES OF THE THETA LEVEL

!**    INTERFACE.
!      ----------
!           *CALL* PPLTETA( ... )

!           EXPLICITE ARGUMENTS.
!           --------------------
!           KPROMA      : horizontal dimension.                     (INPUT)
!           KSTART      : start of work.                            (INPUT)
!           KPROF       : depth of work.                            (INPUT)
!           KFLEV       : number of input pressure levels.          (INPUT)
!           PRPRESF(kproma,kflev) : model full level pressures.     (INPUT)
!           PTETA(kproma,kflev)   : THETA at full levels            (INPUT)
!           PXTETA      : value of the THETA level                  (INPUT)
!           PRPRES(kproma)    : pressures of the TETA level.        (OUTPUT)
!           PRLNPRES(kproma)  : ln-pressure of the TETA level.      (OUTPUT)

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!      EXTERNALS.
!      ----------
!           NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!      AUTHOR.
!      -------
!           C. PERIARD, Klaus Von Der Emde, Ryad El Khatib

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!      -----------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART

!     DUMMY REAL SCALARS
REAL_B :: PXTETA


REAL_B :: PRPRESF(KPROMA,KFLEV)
REAL_B :: PTETA(KPROMA,KFLEV)
REAL_B :: PRPRES(KPROMA)
REAL_B :: PRLNPRES(KPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILEV, JL, JSS

!     LOCAL REAL SCALARS
REAL_B :: ZQNN, ZSECUR

!     ------------------------------------------------------------------

!*       1.    COMPUTE PRESSURES
!              -----------------

ZSECUR=1.E-10_JPRB

DO JL=KSTART,KPROF
!        Find nearest model level above the post-processing level
  ILEV=KFLEV
  DO JSS=KFLEV,1,-1
    IF (PTETA(JL,JSS) < PXTETA) THEN
      ILEV=JSS
    ENDIF
  ENDDO
!        Interpolation
  IF (ILEV == KFLEV) THEN
    PRPRES(JL)  =PRPRESF(JL,KFLEV)
    PRLNPRES(JL)=LOG(PRPRES(JL))
  ELSEIF(ILEV == 1) THEN
    PRPRES(JL)  =PRPRESF(JL,1)
    PRLNPRES(JL)=LOG(PRPRES(JL))
  ELSE
    ZQNN=PTETA(JL,ILEV-1)-PTETA(JL,ILEV)
    IF (ABS(ZQNN) > ZSECUR) THEN
      PRPRES(JL)=(PRPRESF(JL,ILEV-1)-PRPRESF(JL,ILEV))*&
       &(PXTETA-PTETA(JL,ILEV))/ZQNN &
       &+ PRPRESF(JL,ILEV)
    ELSE
      PRPRES(JL)=PRPRESF(JL,ILEV)
    ENDIF
    PRLNPRES(JL)=LOG(PRPRES(JL))
  ENDIF
ENDDO

!     -----------------------------------------------------------------

RETURN
END SUBROUTINE PPLTETA



