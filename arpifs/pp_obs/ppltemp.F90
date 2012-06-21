SUBROUTINE PPLTEMP(KPROMA,KST,KND,KFLEV,PRESF,PT,PXTEMP,PSURF,PTSURF,LDTOP,&
 &PXPRES)

#ifdef DOC

!**** *PPLTEMP* Compute the pressure value for a given temperature in a vertical profile

!      PURPOSE.
!      --------
!           COMPUTE THE PRESSURE OF A GIVEN TEMPERATURE

!**    INTERFACE.
!      ----------
!           *CALL* PPLTEMP( ... )

!           EXPLICITE ARGUMENTS.
!           --------------------
!           KPROMA   : horizontal dimension.                  (INPUT)
!           KST      : start of work.                         (INPUT)
!           KND      : depth of work.                         (INPUT)
!           KFLEV    : number of input model levels.          (INPUT)
!           PRESF    : model full level pressures.            (INPUT)
!           PT       : temperature at full levels             (INPUT)
!           PXTEMP   : value of the given temperature         (INPUT)
!           PSURF    : surface pressure                       (INPUT)
!           PTSURF   : surface temperature                    (INPUT)
!           LDTOP    : search from the top ; else from bottom (INPUT) 
!           PXPRES   : pressure of the given temperature      (OUTPUT)

!     METHOD.
!     -------
!        SEE DOCUMENTATION
!        Vertical interpolation : linear in pressure.
!        If no level is found, the outut value is the surface.

!      EXTERNALS.
!      ----------
!           NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!      AUTHOR.
!      -------
!           Ryad El Khatib

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2000-12-04
!      -----------------------------------------------------------------
#endif


#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, INTENT(IN)  :: KST, KND, KPROMA, KFLEV 
LOGICAL,   INTENT(IN)  :: LDTOP
REAL_B,    INTENT(IN)  :: PXTEMP
REAL_B,    INTENT(IN)  :: PT(KPROMA,KFLEV)
REAL_B,    INTENT(IN)  :: PRESF(KPROMA,KFLEV)
REAL_B,    INTENT(IN)  :: PSURF(KPROMA), PTSURF(KPROMA)
REAL_B,    INTENT(OUT) :: PXPRES(KPROMA)

INTEGER_M :: ILEVT(KPROMA), ILEVB(KPROMA)

INTEGER_M :: JROF, JLEV, ISTLEV, IENDLEV, IINCLEV

REAL_B :: ZT(KPROMA,KFLEV+1)   ! overdimensionned array for T and Ts
REAL_B :: ZPRES(KPROMA,KFLEV+1) ! overdimensionned array for P

REAL_B :: ZDT, ZSECUR, ZDIFF, ZDP, ZINCT

LOGICAL :: LLDONE(KPROMA)

!     ------------------------------------------------------------------


!*       1.    PREPARE FOR INTERPOLATIONS BETWEEN LAST LEVEL AND SURFACE
!              ---------------------------------------------------------

ZT   (KST:KND,1:KFLEV)=PT    (KST:KND,1:KFLEV)
ZPRES(KST:KND,1:KFLEV)=PRESF (KST:KND,1:KFLEV)

ZT   (KST:KND,KFLEV+1)=PTSURF(KST:KND)
ZPRES(KST:KND,KFLEV+1)=PSURF (KST:KND)


!*       2.    COMPUTE LEVELS SURROUNDING THE SEARCHED VALUE
!              ---------------------------------------------

ILEVT(KST:KND)=KFLEV+1
ILEVB(KST:KND)=KFLEV+1
LLDONE(KST:KND)=.FALSE.

IF (LDTOP) THEN
  ISTLEV=2
  IENDLEV=KFLEV+1
  IINCLEV=1
ELSE
  ISTLEV=KFLEV+1
  IENDLEV=2
  IINCLEV=-1
ENDIF

ZSECUR=EPSILON(_ONE_)*1000._JPRB
DO JLEV=ISTLEV,IENDLEV,IINCLEV
  DO JROF=KST,KND
    IF (.NOT.LLDONE(JROF)) THEN
      ZDIFF=(ZT(JROF,JLEV)-PXTEMP)*(PXTEMP-ZT(JROF,JLEV-1))
      IF (ZDIFF > -ZSECUR) THEN
        ILEVT(JROF)=JLEV-1
        ILEVB(JROF)=JLEV
        LLDONE(JROF)=.TRUE.
      ENDIF
    ENDIF
  ENDDO
ENDDO


!*       3.    INTERPOLATIONS
!              --------------

DO JROF=KST,KND
  ZDT=ZT(JROF,ILEVT(JROF))-ZT(JROF,ILEVB(JROF))
  ZDP=ZPRES(JROF,ILEVT(JROF))-ZPRES(JROF,ILEVB(JROF))
  ZINCT=PXTEMP-ZT(JROF,ILEVB(JROF))
  IF (ABS(ZDT) < ZSECUR) THEN
    ZINCT=_ZERO_
    ZDT=_ONE_
  ENDIF
  PXPRES(JROF)=ZPRES(JROF,ILEVB(JROF))+ZINCT*ZDP/ZDT
ENDDO
!     -----------------------------------------------------------------

RETURN
END SUBROUTINE PPLTEMP
