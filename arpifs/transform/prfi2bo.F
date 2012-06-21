      SUBROUTINE PRFI2BO(KFIELD,KM,PAIA,PSIA,PREEL)

!**** *PRFI2B* - Prepare input work arrays for direct transform

!     Purpose.
!     --------
!        To extract the Fourier fields for a specific zonal wavenumber
!        and put them in an order suitable for the direct Legendre
!        tranforms, i.e. split into symmetric and anti-symmetric part.

!**   Interface.
!     ----------
!     *CALL* *PRFI2B(..)*

!        Explicit arguments : 
!        -------------------   KFIELD - number of fields
!                              KM - zonal wavenumber
!                              PAOA - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PSOA - symmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PREEL - gridpoint array


!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-07-01
!        Modified : 95-12-22 M.Hamrud    Change of PREEL layout
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NLED1
      USE YOMGEM   , ONLY : NDGLU    ,NSTAGP   ,NBDYSZ

      IMPLICIT LOGICAL (L)
      REAL PSIA(0:NLED1,2*KFIELD),   PAIA(0:NLED1,2*KFIELD)
      REAL PREEL(NBDYSZ,KFIELD)

!     ------------------------------------------------------------------

!*       1.    EXTRACT SYM./ANTISYM. FIELDS FROM FOURIER ARRAY.
!              ------------------------------------------------

      IR=2*KM
      II=2*KM+1
      ISL=MAX(NDGNH-NDGLU(KM)+1,1)

      DO JF=1,KFIELD
        IJR=2*(JF-1)+1
        IJI=IJR+1
!DIR$ IVDEP
!OCL NOVREC
        DO JGL=ISL,NDGNH
          IGLS=NDGL+1-JGL
          PAIA(JGL,IJR)=PREEL(2*KM+1+NSTAGP(JGL ),JF)-
     &     PREEL(2*KM+1+NSTAGP(IGLS),JF)
          PAIA(JGL,IJI)=PREEL(2*KM+2+NSTAGP(JGL ),JF)-
     &     PREEL(2*KM+2+NSTAGP(IGLS),JF)
          PSIA(JGL,IJR)=PREEL(2*KM+1+NSTAGP(JGL ),JF)+
     &     PREEL(2*KM+1+NSTAGP(IGLS),JF)
          PSIA(JGL,IJI)=PREEL(2*KM+2+NSTAGP(JGL ),JF)+
     &     PREEL(2*KM+2+NSTAGP(IGLS),JF)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PRFI2BO

