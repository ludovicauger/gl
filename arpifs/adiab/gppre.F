      SUBROUTINE GPPRE(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH,PRESH,PRESF)

!**** *GPPRE* - Computes half and full level pressure

!     Purpose.
!     --------
!           Computes pressures at half and full model levels.

!**   Interface.
!     ----------
!        *CALL* *GPPRE(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH,PRESH,PRESF)

!        Explicit arguments :
!        --------------------
!                              KPROMA :  dimensioning
!                              KSTART :  start of work
!                              KPROF  :  depth of work
!                              KFLEV     : vert. dimensioning
!                              PRESH(KPROMA,0:KFLEV) - HALF LEVEL PRESSURE
!                              PRESF(KPROMA,KFLEV)   - FULL LEVEL PRESSURE
!                              PVAH(KFLEV),PVBH(KFLEV)- vertical coordinate
!        Implicit arguments :  NONE.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!     Half level P:     PHk = Ak + Bk * Ps

!                                PHk*ln(PHk) - PHk-1*ln(PHk-1)
!     Full level P: ln(PFk) = [ ------------------------------- - 1. ]
!                                        PHk - PHk-1

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-04
!     Erik Andersson  920326: Altered computation of full level pressure
!     Erik Andersson  930225: Use GPPREH/F.
!     ------------------------------------------------------------------


      USE YOMGEM   , ONLY : VC       ,VDELB

      IMPLICIT LOGICAL(L)

      REAL PRESH(KPROMA,0:KFLEV)
      REAL PRESF(KPROMA,KFLEV)
      REAL PVAH(0:KFLEV),PVBH(0:KFLEV)

      REAL    ZLNPR(KPROMA,KFLEV) ,  ZALPH (KPROMA,KFLEV)
      REAL    ZDELP(KPROMA,KFLEV) ,  ZRDELP(KPROMA,KFLEV)
      REAL    ZRTGR(KPROMA,KFLEV) ,  ZRPRES(KPROMA,KFLEV)
      REAL    ZRPP (KPROMA,KFLEV)

!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF AND FULL LEVEL PRESSURES
!              --------------------------------------

      CALL GPPREH(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH,PRESH)
      CALL GPXYB(KPROMA,KSTART,KPROF,KFLEV,VDELB,VC,PRESH,ZDELP,
     &           ZRDELP,ZLNPR,ZALPH,ZRTGR,ZRPRES,ZRPP)
      CALL GPPREF(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH,ZALPH,PRESH,PRESF)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPPRE
