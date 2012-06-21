      SUBROUTINE GPUVH(KPROMA,KSTART,KPROF,PUT0,PVT0,
     &                 PLNPR,PALPH,PLHU,PLHV)

!**GPUVH*
!     Purpose.
!     --------
! Calculate the Horizontal Wind in between-levels

!**   Interface.
!     ----------

!        Explicit arguments :  PLHU, PLHV (Output)
!        --------------------


!        Implicit arguments : none.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        J.Boutahar   *MAROC-METEO*

!     Modifications.
!     --------------
!        Original : 97-06-05
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVG

      IMPLICIT LOGICAL (L)
      CHARACTER*1 CDCONF


!     ------------------------------------------------------------------

!*       0.    ARGUMENTS.
!              ----------
      REAL PUT0  (KPROMA,NFLEVG), PVT0  (KPROMA,NFLEVG)
      REAL PLNPR (KPROMA,NFLEVG), PALPH (KPROMA,NFLEVG)
      REAL PLHU (KPROMA,0:NFLEVG), PLHV(KPROMA,0:NFLEVG)


!*       1.    X - Term
!              -----------------------------


!*       1.1 Calculate half-level winds without the boundaries

      DO JROF=KSTART,KPROF
        DO JLEV=2, NFLEVG - 1

          ZWL1U=(PLNPR(JROF,JLEV+1)-PALPH(JROF,JLEV+1))/(PLNPR(JROF,
     &     JLEV+1)
     &     -PALPH(JROF,JLEV+1)+PALPH(JROF,JLEV))
          PLHU(JROF,JLEV) = ZWL1U*PUT0(JROF,JLEV)+(1.-ZWL1U)
     &     *PUT0(JROF,JLEV+1)
          PLHV(JROF,JLEV) = ZWL1U*PVT0(JROF,JLEV)+(1.-ZWL1U)
     &     *PVT0(JROF,JLEV+1)

        ENDDO
      ENDDO

      DO JROF=KSTART,KPROF

!* Top half levels: wind

        ZWL1U=(PLNPR(JROF,2)-PALPH(JROF,2))/(PLNPR(JROF,2)-PALPH(JROF,2)
     &   +PALPH(JROF,1))

        PLHU(JROF,1) = ZWL1U*PUT0(JROF,1)+(1.-ZWL1U)*PUT0(JROF,2)
        PLHV(JROF,1) = ZWL1U*PVT0(JROF,1)+(1.-ZWL1U)*PVT0(JROF,2)

!* 3:

        PLHU(JROF,3)=(2.*PLHU(JROF,3)+PLHU(JROF,2))/3.
        PLHV(JROF,3)=(2.*PLHV(JROF,3)+PLHV(JROF,2))/3.

!* 2:

        PLHU(JROF,2)=(2.*PLHU(JROF,1)+PLHU(JROF,2))/3.
        PLHV(JROF,2)=(2.*PLHV(JROF,1)+PLHV(JROF,2))/3.

!* 1:

        PLHU(JROF,1) = PUT0(JROF,1)
        PLHV(JROF,1) = PVT0(JROF,1)

!* 0:

        PLHU(JROF,0) = PUT0(JROF,1)
        PLHV(JROF,0) = PVT0(JROF,1)

!* Bottom half levels: wind


!* NFLEV-3:

        PLHU(JROF,NFLEVG-3)=(2.*PLHU(JROF,NFLEVG-3)+PLHU(JROF,NFLEVG-
     &   2))/3.
        PLHV(JROF,NFLEVG-3)=(2.*PLHV(JROF,NFLEVG-3)+PLHV(JROF,NFLEVG-
     &   2))/3.

!* NFLEV-2:

        PLHU(JROF,NFLEVG-2)=(2.*PLHU(JROF,NFLEVG-1)+PLHU(JROF,NFLEVG-
     &   2))/3.
        PLHV(JROF,NFLEVG-2)=(2.*PLHV(JROF,NFLEVG-1)+PLHV(JROF,NFLEVG-
     &   2))/3.

!* NFLEV-1:

        PLHU(JROF,NFLEVG-1) = PUT0(JROF,NFLEVG)
        PLHV(JROF,NFLEVG-1) = PVT0(JROF,NFLEVG)

!* NFLEV:

        PLHU(JROF,NFLEVG) = PLHU(JROF,NFLEVG-1)
        PLHV(JROF,NFLEVG) = PLHV(JROF,NFLEVG-1)

      ENDDO

      RETURN
      END SUBROUTINE GPUVH
