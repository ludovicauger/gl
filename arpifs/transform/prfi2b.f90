      SUBROUTINE PRFI2B(LDIO,KFIELD,KSTAB,KLENB,KLENGPB,KM,KMLOC,
     &                  PAIA,PSIA,PGPB,PBUF)

!**** *PRFI2B* - Prepare input work arrays for direct transform

!     Purpose.
!     --------
!        To extract the Fourier fields for a specific zonal wavenumber
!        and put them in an order suitable for the direct Legendre
!        tranforms, i.e. split into symmetric and anti-symmetric part.

!**   Interface.
!     ----------
!     *CALL* *PRFI2B(..)

!        Explicit arguments :  LDIO - IO scheme or not
!        -------------------   KFIELD - number of fields
!                              KSTAB  - addresse for rows in Fourier buffer
!                              KLENB  - first dimension of IO buffer
!                              KLENGPB - length of Fourier buffer
!                              KM - zonal wavenumber
!                              KMLOC - local zonal wavenumber
!                              PAOA - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PSOA - symmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PGPB - Fourier buffer
!                              PBUF  - IO buffer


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
!        MPP Group: 95-10-01 Support for Distributed Memory version
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDGNH    ,NLED1    ,NLED2    ,
     &            NSTALB   ,NSTAUB
      USE YOMGEM   , ONLY : NDGLU
      USE YOMCT0   , ONLY : LMESSP
      USE YOMMP    , ONLY : NPROCL
      USE YOMGT0B  , ONLY : NSTAGT1B ,NPNTGTB1

      IMPLICIT LOGICAL (L)
      LOGICAL,INTENT(IN)  :: LDIO
      INTEGER,INTENT(IN)  :: KFIELD,KLENB,KLENGPB,KM,KMLOC
      INTEGER,INTENT(IN)  :: KSTAB(NSTALB:NSTAUB)
      REAL   ,INTENT(OUT) :: PAIA(0:NLED1,NLED2),PSIA(0:NLED1,NLED2)
      REAL   ,INTENT(IN)  :: PGPB(:)
      REAL   ,INTENT(IN)  :: PBUF(:,:)
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

!*       1.    EXTRACT SYM./ANTISYM. FIELDS FROM FOURIER ARRAY.
!              ------------------------------------------------

      ISL=MAX(NDGNH-NDGLU(KM)+1,1)
      IOFF=KLENB*KM

      DO JGL=ISL,NDGNH
        IGLS=NDGLG+1-JGL
        IF (LMESSP) THEN
          ISTAN=(NSTAGT1B(NPROCL(JGL) )+NPNTGTB1(KMLOC,JGL ))*2*KFIELD
          ISTAS=(NSTAGT1B(NPROCL(IGLS))+NPNTGTB1(KMLOC,IGLS))*2*KFIELD
        ENDIF
!DIR$ IVDEP
!OCL    NOVREC
        DO JF=1,KFIELD
          IJR=2*(JF-1)+1
          IJI=IJR+1
          IF(LDIO) THEN
            PAIA(JGL,IJR)=PBUF(IJR,JGL )-PBUF(IJR,IGLS)
            PAIA(JGL,IJI)=PBUF(IJI,JGL )-PBUF(IJI,IGLS)
            PSIA(JGL,IJR)=PBUF(IJR,JGL )+PBUF(IJR,IGLS)
            PSIA(JGL,IJI)=PBUF(IJI,JGL )+PBUF(IJI,IGLS)
          ELSEIF (.NOT.LMESSP) THEN
            PAIA(JGL,IJR)=PGPB(KSTAB(JGL) +IOFF+IJR)-
     &                    PGPB(KSTAB(IGLS)+IOFF+IJR)
            PAIA(JGL,IJI)=PGPB(KSTAB(JGL) +IOFF+IJI)-
     &                    PGPB(KSTAB(IGLS)+IOFF+IJI)
            PSIA(JGL,IJR)=PGPB(KSTAB(JGL) +IOFF+IJR)+
     &                    PGPB(KSTAB(IGLS)+IOFF+IJR)
            PSIA(JGL,IJI)=PGPB(KSTAB(JGL) +IOFF+IJI)+
     &                    PGPB(KSTAB(IGLS)+IOFF+IJI)
          ELSE
            PAIA(JGL,IJR)=PGPB(ISTAN+IJR)-PGPB(ISTAS+IJR)
            PAIA(JGL,IJI)=PGPB(ISTAN+IJI)-PGPB(ISTAS+IJI)
            PSIA(JGL,IJR)=PGPB(ISTAN+IJR)+PGPB(ISTAS+IJR)
            PSIA(JGL,IJI)=PGPB(ISTAN+IJI)+PGPB(ISTAS+IJI)
          ENDIF
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PRFI2B
