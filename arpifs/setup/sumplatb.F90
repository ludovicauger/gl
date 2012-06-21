SUBROUTINE SUMPLATB(KDGSA,KDGL,KPROCA,KLOENG,LDSPLIT,&
                    &KMEDIAP,KRESTM,KINDIC,KLAST)

!**** *SUMPLATB * - Routine to initialize parallel environment

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *SUMPLATB *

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
!        K. YESSAD (after old version of sumplat.F).

!     Modifications.
!     --------------
!        Original : 98-12-07
!     ------------------------------------------------------------------


#include "tsmbkind.h"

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
INTEGER_M :: IPP1(KPROCA),ILAST1(KPROCA)
INTEGER_M :: IPP(KPROCA), IBRAKE(KPROCA)
INTEGER_M :: IFIRST(KPROCA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICOMP, IGL, IMAXI, IMAXIOL, IMEDIA, IND, ITOT, JA, JGL


!      -----------------------------------------------------------------

!*       1.    COMPUTATION OF KMEDIAP, KRESTM, KINDIC, KLAST.
!              ----------------------------------------------

!     * Computation of KMEDIAP and KRESTM.

IMEDIA = 0
DO JGL=KDGSA,KDGL
  IMEDIA = IMEDIA + KLOENG(JGL)
ENDDO
KMEDIAP = IMEDIA / KPROCA
IF (KMEDIAP  <  KLOENG(KDGL/2)) THEN
  CALL ABOR1 ('SUMPLATB: KPROCA TOO BIG FOR THIS RESOLUTION')
ENDIF
KRESTM = IMEDIA - KMEDIAP * KPROCA
IF (KRESTM  >  0) KMEDIAP = KMEDIAP + 1

!     * Computation of intermediate quantities KINDIC and KLAST

IF (LDSPLIT) THEN

  IGL = KDGSA
  DO JA=1,KPROCA
    ILAST1(JA) = 0
    IPP1(JA) = 0
    KINDIC(JA) = 0
  ENDDO
  ITOT = 0
  ICOMP = 0
  DO JA=1,KPROCA
    IF (JA  <=  KRESTM .OR. KRESTM  ==  0) THEN
      ICOMP = ICOMP + KMEDIAP
    ELSE
      ICOMP = ICOMP + KMEDIAP - 1
    ENDIF
    450 IF (ITOT+KLOENG(IGL) < ICOMP) THEN
      IPP1(JA) = IPP1(JA) + KLOENG(IGL)
      ITOT = ITOT + KLOENG(IGL)
      IGL = IGL + 1
      IF (IGL  >  KDGL) THEN
        ILAST1(JA) = IGL - 1
        GO TO 460
      ENDIF
    ELSE
      IF (ITOT+KLOENG(IGL) == ICOMP) THEN
        IBRAKE(JA) = 0
        KINDIC(JA) = 0
        IPP1(JA) = IPP1(JA) + KLOENG(IGL)
        ILAST1(JA) = IGL
      ELSE
        IBRAKE(JA) = KLOENG(IGL)
        KINDIC(JA) = IGL
        ILAST1(JA) = IGL - 1
      ENDIF
      ITOT = ITOT + KLOENG(IGL)
      IGL = IGL + 1
      IF (IGL  >  KDGL) GO TO 460
      GO TO 440
    ENDIF
    GO TO 450
    440 CONTINUE
  ENDDO
  460 IMAXI = KMEDIAP
  530 CONTINUE
  DO JA=1,KPROCA
    IPP(JA) = IPP1(JA)
    KLAST(JA) = ILAST1(JA)
  ENDDO
  DO JA=1,KPROCA-1
    IF (IPP(JA)+IBRAKE(JA) <= IMAXI) THEN
      IPP(JA) = IPP(JA) + IBRAKE(JA)
      IF (KINDIC(JA)  /=  0) KLAST(JA) = KINDIC(JA)
    ELSEIF (IPP(JA+1)+IBRAKE(JA) <= IMAXI) THEN
      IPP(JA+1) = IPP(JA+1) + IBRAKE(JA)
    ELSE
      IMAXI = IMAXI + 1
      GO TO 530
    ENDIF
  ENDDO

ELSE

  IGL = KDGL
  DO JA=1,KPROCA
    KLAST(JA) = 0
    IPP(JA) = 0
    IPP1(JA) = 0
    ILAST1(JA) = 0
    KINDIC(JA) = 0
  ENDDO
  IMAXI = 0
  DO JA=KPROCA,1,-1
    451 IF (IPP(JA) < KMEDIAP-1) THEN
      IPP(JA) = IPP(JA) + KLOENG(IGL)
      IF(KLAST(JA)  ==  0) KLAST(JA) = IGL
      IMAXI = MAX (IMAXI,IPP(JA))
      IGL = IGL - 1
      IF (IGL  ==  0) GO TO 461
    ELSE
      GO TO 442
    ENDIF
    GO TO 451
    442 CONTINUE
  ENDDO
  461 IMAXIOL = IMAXI
  IND = 0
  531 IF (IMAXI  >=  IMAXIOL .AND. IND  ==  1) GO TO 481
  IND = 1
  IMAXIOL = IMAXI
  IMAXI = 0
  IGL = KDGL
  DO JA=KPROCA,1,-1
    511 IF (IPP1(JA)+KLOENG(IGL)  >=  IMAXIOL) GO TO 508
    IPP1(JA) = IPP1(JA) + KLOENG(IGL)
    IF(ILAST1(JA)  ==  0) ILAST1(JA) = IGL
    IMAXI = MAX(IMAXI,IPP1(JA))
    IGL = IGL - 1
    IF (IGL  ==  0) GO TO 521
    GO TO 511
    508 CONTINUE
  ENDDO
  521 CONTINUE
  IF (IGL == 0) THEN
    DO JA=1,KPROCA
      IPP(JA) = IPP1(JA)
      IPP1(JA) = 0
      KLAST(JA) = ILAST1(JA)
      ILAST1(JA) = 0
    ENDDO
  ELSE
    DO JGL= IGL,1,-1
      IPP1(1) = IPP1(1) + KLOENG(JGL)
      IF(ILAST1(1)  ==  0) ILAST1(1) = JGL
    ENDDO
    IMAXI = MAX(IMAXI,IPP1(1))
  ENDIF
  GO TO 531
  481 CONTINUE

!       make the distribution more uniform
!       ----------------------------------

  IFIRST(1) = 0
  IF (KLAST(1) > 0) IFIRST(1) = 1
  DO JA=2,KPROCA
    IF (IPP(JA) > 0) THEN
      IFIRST(JA) = KLAST(JA-1)+1
    ELSE
      IFIRST(JA) = 0
    ENDIF
  ENDDO
  IND = 0
  603 CONTINUE
  IF (IND == 1) GO TO 601
  IND  = 1
  DO JA=1,KPROCA-1
    IF (IPP(JA) > IPP(JA+1)) THEN
      IF (IPP(JA)-IPP(JA+1)  >  IPP(JA+1) + 2 *&
       &KLOENG(KLAST(JA)) -IPP(JA) ) THEN
        IPP(JA) = IPP(JA) - KLOENG(KLAST(JA))
        IPP(JA+1) = IPP(JA+1) + KLOENG(KLAST(JA))
        IF (KLAST(JA+1)  ==  0) KLAST(JA+1) = KLAST(JA)
        IFIRST(JA+1) = KLAST(JA)
        KLAST(JA) = KLAST(JA) - 1
        IF (KLAST(JA) == 0) IFIRST(JA) = 0
        IND = 0
      ENDIF
    ELSE
      IF( IFIRST(JA+1) > 0 )THEN
        IF (IPP(JA+1)-IPP(JA)  >=  IPP(JA) + 2 *&
         &KLOENG(IFIRST(JA+1)) -IPP(JA+1) ) THEN
          IPP(JA) = IPP(JA) + KLOENG(IFIRST(JA+1))
          IPP(JA+1) = IPP(JA+1) - KLOENG(IFIRST(JA+1))
          KLAST(JA) = IFIRST(JA+1)
          IF (IFIRST(JA) == 0) IFIRST(JA) = KLAST(JA)
          IF (KLAST(JA+1)  ==  KLAST(JA)) THEN
            KLAST(JA+1) = 0
            IFIRST(JA+1) = 0
          ELSE
            IFIRST(JA+1) = IFIRST(JA+1) + 1
          ENDIF
          IND = 0
        ENDIF
      ENDIF
    ENDIF
  ENDDO
  GO TO 603
  601 CONTINUE

ENDIF

RETURN
END SUBROUTINE SUMPLATB
