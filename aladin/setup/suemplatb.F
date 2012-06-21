      SUBROUTINE SUEMPLATB(KDGSA,KDGL,KPROCA,KLOENG,LDSPLIT,
     &                     KMEDIAP,KRESTM,KINDIC,KLAST)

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

      USE YOMDIM   , ONLY : NDGUXG
      USE YOMLUN   , ONLY : NULOUT, NULNAM

      IMPLICIT LOGICAL (L)
#include "nempar.h"

!     * DUMMY:
      INTEGER,INTENT(IN)  :: KDGSA
      INTEGER,INTENT(IN)  :: KDGL
      INTEGER,INTENT(IN)  :: KPROCA
      INTEGER,INTENT(IN)  :: KLOENG(KDGSA:KDGL)
      LOGICAL,INTENT(IN)  :: LDSPLIT
      INTEGER,INTENT(OUT)  :: KMEDIAP
      INTEGER,INTENT(OUT)  :: KRESTM
      INTEGER,INTENT(OUT)  :: KINDIC(KPROCA)
      INTEGER,INTENT(OUT)  :: KLAST(KPROCA)

!     * LOCAL:
      INTEGER IPP(KPROCA)
      INTEGER IFIRST(KPROCA)

!      -----------------------------------------------------------------

!*       1.    COMPUTATION OF KMEDIAP, KRESTM, KINDIC, KLAST.
!              ----------------------------------------------

!     * Computation of KMEDIAP and KRESTM.

!     !??? TCDIS does not seem DOCTOR!!
      TCDIS=0.5
      CALL POSNAM(NULNAM,'NEMPAR')
      READ(NULNAM,NEMPAR)

      IMEDIA = 0
      DO JGL=KDGSA,NDGUXG
        IMEDIA = IMEDIA + KLOENG(JGL)
      ENDDO
      DO JGL=NDGUXG+1,KDGL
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
        IF (KRESTM.NE.0) IRESTML=1
        DO JA=1,KPROCA
          IF (KRESTM.NE.0.AND.IRESTML.NE.0) THEN
            IRESTML=KRESTM-1
            ICOMP=1
          ELSE
            ICOMP=0
          ENDIF
          IF (IPP(JA).LT.KLOENG(IGL-1).AND.JA.NE.1) THEN
            IF (KINDIC(JA-1).EQ.0) IFIRST(JA)=IGL
            IF (KINDIC(JA-1).NE.0) IFIRST(JA)=IGL-1
          ENDIF
  462     IF (IPP(JA).LT.KMEDIAP+ICOMP) THEN
            IPP(JA) = IPP(JA) + KLOENG(IGL)
            IGL = IGL + 1
            IF (IGL .EQ. NDGUXG+1) GO TO 471
          ELSE
            IPP(JA+1)= IPP(JA)-(KMEDIAP+ICOMP)
            IF (IPP(JA+1).NE.0) KINDIC(JA)=IGL-1
            KLAST(JA)=IGL-1
            GO TO 441
          ENDIF
          GO TO 462
  441     CONTINUE
        ENDDO
  471   IPROCA=JA
        IF (IPROCA.EQ.KPROCA) THEN
          DO JGL=NDGUXG+1,KDGL
            IPP(IPROCA) = IPP(IPROCA) + KLOENG(JGL)
          ENDDO
          KLAST(IPROCA)=KDGL
        ELSE
          WRITE(NULOUT,*)'this configuration is not yet implemented'
          WRITE(NULOUT,*)'the E zone is splitted!!!!'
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
          IF (JA.NE.1) THEN
            IF (IPP(JA).LT.KLOENG(IGL-1)) IFIRST(JA)=IGL
          ENDIF
  551     IF (IPP(JA).LT.KMEDIAP) THEN
            IPP(JA) = IPP(JA) + KLOENG(IGL)
            IGL = IGL + 1
            IF (IGL .EQ. NDGUXG+1) GO TO 561
          ELSE
            IPP(JA+1)= IPP(JA)-KMEDIAP
            KLAST(JA)=IGL-1
            GO TO 542
          ENDIF
          GO TO 551
  542     CONTINUE
        ENDDO
  561   IPROCA=JA
        IF (IPROCA.EQ.KPROCA) THEN
          DO JGL=NDGUXG+1,KDGL
            IPP(IPROCA) = IPP(IPROCA) + KLOENG(JGL)
          ENDDO
          KLAST(IPROCA)=KDGL
        ELSE
          WRITE(NULOUT,*)'this configuration is not yet implemented'
          WRITE(NULOUT,*)'the E zone is splitted!!!!'
          CALL ABOR1 ('SUEMPLATB: EZONE NOT SPLITTED')
        ENDIF

      ENDIF

      RETURN
      END SUBROUTINE SUEMPLATB
