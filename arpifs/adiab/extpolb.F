      SUBROUTINE EXTPOLB(KX,KY,KPROMA,KFIELD,KSTABUF,KDLON,PX,PY,PMUL)

!**** *EXTPOLB* - Extend fields over the poles

!     Purpose.
!     --------
!                Extend fields over the poles for subsequent interpolations
!**   Interface.
!     ----------

!        Explicit arguments :  KX    : row to copy from
!        --------------------  KY    : row to copy to
!                              KPROMA: dimension
!                              KFIELD: number of fields to copy
!                              KSTABUF: start adress in buffer array
!                              KDLON : number of points in row
!                              PX    : input array
!                              PY    : output array
!                              PMUL  : parity array

!        Implicit arguments :  none.
!        --------------------

!     Method.
!     -------
!             simple copy

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-09-26
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGSA    ,NDGEN

      IMPLICIT LOGICAL (L)


      INTEGER KSTABUF(NDGSA:NDGEN)
      REAL PX(KPROMA,KFIELD)
      REAL PY(KPROMA,KFIELD)
      REAL PMUL(KFIELD)
!     ------------------------------------------------------------------

!     1. Realizes transfer.
!     ---------------------
      ISTAX=KSTABUF(KX)
      ISTAY=KSTABUF(KY)
      DO JFIE=1,KFIELD
        DO JLON=1,KDLON/2
          PY(ISTAY+JLON,JFIE)=PX(ISTAX+JLON+KDLON/2,JFIE)*PMUL(JFIE)
        ENDDO
        DO JLON=KDLON/2+1,KDLON
          PY(ISTAY+JLON,JFIE)=PX(ISTAX+JLON-KDLON/2,JFIE)*PMUL(JFIE)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EXTPOLB


