      SUBROUTINE GPPREHTL(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH,PRESH)

!**** *GPPREHTL* - Computes half level pressure, tangent linear

!     Purpose.
!     --------
!           Computes pressures at half model levels - T.L.

!**   Interface.
!     ----------
!        *CALL* *GPPREHTL(KPROMA,KSTART,KPROF,KFLEV,PVAH,PVBH,PRESH)

!        Explicit arguments :
!        --------------------
!                              KPROMA    : DIMENSIONING
!                              KSTART    : START OF THE PACKET.
!                              KPROF     : DEPTH OF WORK
!                              KFLEV     : VERT. DIMENSIONING
!                              PRESH(KPROMA,0:KFLEV) - HALF LEVEL PRESSURE
!                              PVAH(KFLEV),PVBH(KFLEV)- VERTICAL COORDINATE

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!        See documentation
!     Half level P:     PHk = Ak + Bk * Ps

!     Externals.  None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Erik Andersson and Jean-Noel THEPAUT

!     Modifications.
!     --------------
!        Original : 92-11-23
!     ------------------------------------------------------------------


      IMPLICIT LOGICAL (L)

      REAL PRESH(KPROMA,0:KFLEV)
      REAL PVAH(0:KFLEV),PVBH(0:KFLEV)

!     ------------------------------------------------------------------

!*       1.    COMPUTES HALF LEVEL PRESSURES.
!              ------------------------------

      DO JLEV=0,KFLEV-1
        DO JLON=KSTART,KPROF
          PRESH(JLON,JLEV)=PVBH(JLEV)*PRESH(JLON,KFLEV)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE GPPREHTL

