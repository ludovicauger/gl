      SUBROUTINE PRFITC2B(KM,LDIO,KFIELD,KNDGL,KNDGNH,KNDGSA,KNDGEN
     &                   ,KNDGLU,KNLED1,KNLED2,KSTAB,KLENB,KLENGPB
     &                   ,PGPB,PBUF,PAIA,PSIA)

#ifdef DOC

!**** *PRFITC2B* - Prepare input work arrays for direct Legendre transform.
!                  Version of PRFI2B without common blocks, can be used
!                  for a geometry different from the model geometry.

!     Purpose.
!     --------
!        To extract the Fourier fields for a specific zonal wavenumber
!        and put them in an order suitable for the direct Legendre
!        tranforms, i.e. split into symmetric and anti-symmetric part.

!**   Interface.
!     ----------
!     *CALL* *PRFITC2B(..)

!        Explicit arguments :
!        --------------------
!          INPUT:
!            KM          - zonal wavenumber.
!            LDIO        - IO scheme or not. 
!            KFIELD      - number of fields.
!            KNDGL       - number of Gaussian/Lobatto latitudes,
!                          extra-polar latitudes excluded.
!            KNDGNH      - KNDGL/2 if KNDGL is even.
!                          KNDGL/2 + 1 if KNDGL is odd.
!            KNDGSA      - lower bound for Gaussian/Lobatto latitudes.
!                          KNDGSA < or = 1.
!            KNDGEN      - upper bound for Gaussian/Lobatto latitudes.
!                          KNDGEN > or = KNDGL.
!            KNDGLU      - number of "north hemisphere" Gaussian/Lobatto
!                          latitudes where the zonal wavenumber KM is
!                          represented.
!            KNLED1      - first dimension for PAIA and PSIA.
!                          currently equal to kndgnh+(kndgnh,2).
!            KNLED2      - second dimension for PAIA and PSIA.
!                          KNLED2 is > or = KFIELD.
!            KSTAB       - start adresses in fourier buffer.
!            KLENB       - first dimension of IO buffer.
!            KLENGPB     - length of fourier buffer.
!            PGPB        - fourier buffer.
!            PBUF        - IO buffer.

!          OUTPUT:
!            PAIA        - antisymmetric part of Fourier
!                          fields for zonal wavenumber KM.
!            PSIA        - symmetric part of Fourier
!                          fields for zonal wavenumber KM.

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------
!       Called by PRFITC2.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-07-01
!        Modified : AUGUST 96 by K. YESSAD:
!          - provisional duplication into PRFITC2B.
!          - put all necessary common variables into dummy arguments
!            to allow use of this routine with a truncation different
!            from the model one.
!          - rewriting according to F90 norms.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of obsolete comments about poles.
!     ------------------------------------------------------------------
#endif
#
      IMPLICIT LOGICAL (L)
!     INPUT:
      INTEGER,INTENT(IN) :: KM
      LOGICAL,INTENT(IN) :: LDIO
      INTEGER,INTENT(IN) :: KFIELD
      INTEGER,INTENT(IN) :: KNDGL
      INTEGER,INTENT(IN) :: KNDGNH
      INTEGER,INTENT(IN) :: KNDGSA
      INTEGER,INTENT(IN) :: KNDGEN
      INTEGER,INTENT(IN) :: KNDGLU
      INTEGER,INTENT(IN) :: KNLED1
      INTEGER,INTENT(IN) :: KNLED2
      INTEGER,INTENT(IN) :: KSTAB(KNDGSA:KNDGEN)
      INTEGER,INTENT(IN) :: KLENB
      INTEGER,INTENT(IN) :: KLENGPB
      REAL,INTENT(IN) :: PGPB(KLENGPB)
      REAL,INTENT(IN) :: PBUF(KLENB,KNDGL)
!     OUTPUT:
      REAL,INTENT(OUT) :: PAIA(0:KNLED1,KNLED2)
      REAL,INTENT(OUT) :: PSIA(0:KNLED1,KNLED2)
!     Interface not yet coded.

!     ------------------------------------------------------------------

!*       1.    EXTRACT SYM./ANTISYM. FIELDS FROM FOURIER ARRAY.
!              ------------------------------------------------

      ISL=MAX(KNDGNH-KNDGLU+1,1)
      IOFF=KLENB*KM

      DO JGL=ISL,KNDGNH
        IGLS=KNDGL+1-JGL
!DIR$ IVDEP
        DO JF=1,KFIELD
          IJR=2*(JF-1)+1
          IJI=IJR+1
          IF(LDIO) THEN
            PAIA(JGL,IJR)=PBUF(IJR,JGL )-PBUF(IJR,IGLS)
            PAIA(JGL,IJI)=PBUF(IJI,JGL )-PBUF(IJI,IGLS)
            PSIA(JGL,IJR)=PBUF(IJR,JGL )+PBUF(IJR,IGLS)
            PSIA(JGL,IJI)=PBUF(IJI,JGL )+PBUF(IJI,IGLS)
          ELSE
            PAIA(JGL,IJR)=PGPB(KSTAB(JGL) +IOFF+IJR)-
     &       PGPB(KSTAB(IGLS)+IOFF+IJR)
            PAIA(JGL,IJI)=PGPB(KSTAB(JGL) +IOFF+IJI)-
     &       PGPB(KSTAB(IGLS)+IOFF+IJI)
            PSIA(JGL,IJR)=PGPB(KSTAB(JGL) +IOFF+IJR)+
     &       PGPB(KSTAB(IGLS)+IOFF+IJR)
            PSIA(JGL,IJI)=PGPB(KSTAB(JGL) +IOFF+IJI)+
     &       PGPB(KSTAB(IGLS)+IOFF+IJI)
          ENDIF
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PRFITC2B


