SUBROUTINE SUEMPLATB(KDGSA,KDGL,KPROCA,KLOENG,LDSPLIT,&
                     &KMEDIAP,KRESTM,KINDIC,KLAST)

!**** *SUEMPLATB * - Routine to initialize parallel environment

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *SUEMPLATB *

!     Explicit arguments - input :
!     --------------------
!                          KDGSA      -first latitude (grid-space)
!                                      (may be different from NDGSAG)
!                          KDGL       -last  latitude
!                          KPROCA     -number of processors in A direction
!                          KLOENG     -actual number of longitudes per latitude.
!                          LDSPLIT    -true for latitudes shared between sets

!     Explicit arguments - output:
!     --------------------
!                          KMEDIAP    -mean number of grid points per PE
!                          KRESTM     -number of PEs with one extra point
!                          KINDIC     -intermediate quantity for 'sumplat'
!                          KLAST      -intermediate quantity for 'sumplat'

!        Implicit arguments :
!        --------------------


!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. YESSAD (after old version of suemplat.F).

!     Modifications.
!     --------------
!        Original : 98-12-07
!        J.Vivoda   00-04-12 cleaning,optimization,bug correction of KRESTM
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGUXG
USE YOMLUN   , ONLY : NULOUT, NULNAM


IMPLICIT NONE

!     * DUMMY:
INTEGER_M,INTENT(IN)  :: KDGSA
INTEGER_M,INTENT(IN)  :: KDGL
INTEGER_M,INTENT(IN)  :: KPROCA
INTEGER_M,INTENT(IN)  :: KLOENG(KDGSA:KDGL)
LOGICAL,INTENT(IN)  :: LDSPLIT
INTEGER_M,INTENT(OUT)  :: KMEDIAP
INTEGER_M,INTENT(OUT)  :: KRESTM
INTEGER_M,INTENT(OUT)  :: KINDIC(KPROCA)
INTEGER_M,INTENT(OUT)  :: KLAST(KPROCA)

!     * LOCAL:
INTEGER_M :: IPP(KPROCA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICOMP, IGL, IMEDIA, IPROCA, IRESTML, JA, JGL

!     LOCAL REAL SCALARS
REAL_B :: TCDIS

#include "nempar.h"

!      -----------------------------------------------------------------

!*       1.    COMPUTATION OF KMEDIAP, KRESTM, KINDIC, KLAST.
!              ----------------------------------------------

!     * Computation of KMEDIAP and KRESTM.

!     !??? TCDIS does not seem DOCTOR!!
TCDIS=_HALF_
CALL POSNAM(NULNAM,'NEMPAR')
READ(NULNAM,NEMPAR)
!
! * C+I
!
IMEDIA = 0
DO JGL=KDGSA,NDGUXG
  IMEDIA = IMEDIA + KLOENG(JGL)
ENDDO
!
! * E
!
DO JGL=NDGUXG+1,KDGL
  IMEDIA = IMEDIA + TCDIS*KLOENG(JGL)
ENDDO

KMEDIAP = IMEDIA / KPROCA

! * number of procesor with one extra point

KRESTM = IMEDIA -KMEDIAP*KPROCA

!     * Computation of intermediate quantities KINDIC and KLAST.

IGL=KDGSA
DO JA=1,KPROCA
  KLAST(JA) = 0
  IPP(JA) = 0
  KINDIC(JA) = 0
ENDDO

IF (LDSPLIT) THEN

  IF (KRESTM /= 0) IRESTML=1
  DO JA=1,KPROCA
    IF (KRESTM /= 0.AND.IRESTML /= 0) THEN
      IRESTML=KRESTM-1
      ICOMP=1
    ELSE
      ICOMP=0
    ENDIF
    462 IF (IPP(JA) < KMEDIAP+ICOMP) THEN
      IPP(JA) = IPP(JA) + KLOENG(IGL)
      IGL = IGL + 1
      IF (IGL  ==  NDGUXG+1) GO TO 471
    ELSE
      IPP(JA+1)= IPP(JA)-(KMEDIAP+ICOMP)
      IF (IPP(JA+1) /= 0) KINDIC(JA)=IGL-1
      KLAST(JA)=IGL-1
      GO TO 441
    ENDIF
    GO TO 462
    441 CONTINUE
  ENDDO
  471 IPROCA=JA

ELSE

  DO JA=1,KPROCA
    551 IF (IPP(JA) < KMEDIAP) THEN
      IPP(JA) = IPP(JA) + KLOENG(IGL)
      IGL = IGL + 1
      IF (IGL==NDGUXG+1) GO TO 561
    ELSE
      IPP(JA+1)= IPP(JA) - KMEDIAP
      KLAST(JA)=IGL-1
      GO TO 542
    ENDIF
    GO TO 551
    542 CONTINUE
  ENDDO
  561 IPROCA=JA

ENDIF

IF (IPROCA == KPROCA) THEN
   KLAST(IPROCA)=KDGL
ELSE
  WRITE(NULOUT,*)'this configuration is not yet implemented'
  WRITE(NULOUT,*)'the E zone is splitted!!!!'
  CALL ABOR1 ('SUEMPLATB: EZONE NOT SPLITTED')
ENDIF

RETURN
END SUBROUTINE SUEMPLATB
