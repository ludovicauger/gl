module suemplatb_mod
contains 
SUBROUTINE SUEMPLATB(KDGSA,KDGL,KPROCA,KLOENG,LDSPLIT,&
                     &KMEDIAP,KRESTM,KINDIC,KLAST,KDGUX)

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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE TPM_GEN

IMPLICIT NONE

#include "nempar.h"

!     * DUMMY:
INTEGER_M,INTENT(IN)  :: KDGSA
INTEGER_M,INTENT(IN)  :: KDGL
INTEGER_M,INTENT(IN)  :: KPROCA
INTEGER_M,INTENT(IN)  :: KLOENG(KDGSA:KDGL)
LOGICAL,INTENT(IN)  :: LDSPLIT
INTEGER_M,INTENT(IN)  :: KDGUX
INTEGER_M,INTENT(OUT)  :: KMEDIAP
INTEGER_M,INTENT(OUT)  :: KRESTM
INTEGER_M,INTENT(OUT)  :: KINDIC(KPROCA)
INTEGER_M,INTENT(OUT)  :: KLAST(KPROCA)

!     * LOCAL:
INTEGER_M :: IPP(KPROCA)
INTEGER_M :: IFIRST(KPROCA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICOMP, IGL, IMEDIA, IPROCA, IRESTML, ITOT, JA, JGL

!     LOCAL REAL SCALARS
REAL_B :: TCDIS


!      -----------------------------------------------------------------

!*       1.    COMPUTATION OF KMEDIAP, KRESTM, KINDIC, KLAST.
!              ----------------------------------------------

!     * Computation of KMEDIAP and KRESTM.

!     !??? TCDIS does not seem DOCTOR!!
TCDIS=_HALF_
!rgCALL POSNAM(NULNAM,'NEMPAR')
!rgREAD(NULNAM,NEMPAR)

IMEDIA = 0
DO JGL=KDGSA,KDGUX
  IMEDIA = IMEDIA + KLOENG(JGL)
ENDDO
DO JGL=KDGUX+1,KDGL
  IMEDIA = IMEDIA + TCDIS*KLOENG(JGL)
ENDDO
KMEDIAP = IMEDIA / KPROCA
!     !??? IMEDIA -KMEDIAP/KPROCA or IMEDIA -KMEDIAP*KPROCA as in sumplatb ?
KRESTM = IMEDIA -KMEDIAP/KPROCA

!     * Computation of intermediate quantities KINDIC and KLAST.

IF (LDSPLIT) THEN

  IGL = KDGSA
  DO JA=1,KPROCA
    KLAST(JA) = 0
    IPP(JA) = 0
    IFIRST(JA) = 0
    KINDIC(JA) = 0
  ENDDO
  IFIRST(1)=1
  ITOT = 0
  IF (KRESTM /= 0) IRESTML=1
  DO JA=1,KPROCA
    IF (KRESTM /= 0.AND.IRESTML /= 0) THEN
      IRESTML=KRESTM-1
      ICOMP=1
    ELSE
      ICOMP=0
    ENDIF
    IF (IPP(JA) < KLOENG(IGL-1).AND.JA /= 1) THEN
      IF (KINDIC(JA-1) == 0) IFIRST(JA)=IGL
      IF (KINDIC(JA-1) /= 0) IFIRST(JA)=IGL-1
    ENDIF
    462 IF (IPP(JA) < KMEDIAP+ICOMP) THEN
      IPP(JA) = IPP(JA) + KLOENG(IGL)
      IGL = IGL + 1
      IF (IGL  ==  KDGUX+1) GO TO 471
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
  IF (IPROCA == KPROCA) THEN
    DO JGL=KDGUX+1,KDGL
      IPP(IPROCA) = IPP(IPROCA) + KLOENG(JGL)
    ENDDO
    KLAST(IPROCA)=KDGL
  ELSE
    WRITE(NOUT,*)'this configuration is not yet implemented'
    WRITE(NOUT,*)'the E zone is splitted!!!!'
    CALL ABOR1 ('SUEMPLATB: EZONE NOT SPLITTED')
  ENDIF

ELSE

  IGL=KDGSA
  DO JA=1,KPROCA
    KLAST(JA) = 0
    IPP(JA) = 0
    IFIRST(JA) = 0
    KINDIC(JA) = 0
  ENDDO
  IFIRST(1)=1
  DO JA=1,KPROCA
    IF (JA /= 1) THEN
      IF (IPP(JA) < KLOENG(IGL-1)) IFIRST(JA)=IGL
    ENDIF
    551 IF (IPP(JA) < KMEDIAP) THEN
      IPP(JA) = IPP(JA) + KLOENG(IGL)
      IGL = IGL + 1
      IF (IGL  ==  KDGUX+1) GO TO 561
    ELSE
      IPP(JA+1)= IPP(JA)-KMEDIAP
      KLAST(JA)=IGL-1
      GO TO 542
    ENDIF
    GO TO 551
    542 CONTINUE
  ENDDO
  561 IPROCA=JA
  IF (IPROCA == KPROCA) THEN
    DO JGL=KDGUX+1,KDGL
      IPP(IPROCA) = IPP(IPROCA) + KLOENG(JGL)
    ENDDO
    KLAST(IPROCA)=KDGL
  ELSE
    WRITE(NOUT,*)'this configuration is not yet implemented'
    WRITE(NOUT,*)'the E zone is splitted!!!!'
    CALL ABOR1 ('SUEMPLATB: EZONE NOT SPLITTED')
  ENDIF

ENDIF

RETURN
END SUBROUTINE SUEMPLATB
end module suemplatb_mod
