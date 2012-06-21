      SUBROUTINE UPDSPTCB(KM,KNTMAX,KNXMAX,KNXPEC2,KNLED4
     &                   ,KFIRST,KLAST,KLASTSUR,KNLTN
     &                   ,KNAXM0,POA,PSPEC)

#ifdef DOC

!**** *UPDSPTCB* - Update spectral arrays after direct Legendre transform
!                  Version of UPDSPB without common blocks, can be used
!                  for a geometry different from the model geometry.
!                  Can be used with spectral arrays corresponding to
!                  truncation KNXMAX=KNTMAX or KNXMAX=nsmax, where
!                  KNTMAX is an overdimensioned truncation for "nsmax".
!                  Can replace UPDSPB and UPDSPB1 for KNXMAX=nsmax.
!                  Can replace UPDSPTB and UPDSPTB1 for KNXMAX=KNTMAX.

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!        from values in POA.

!**   Interface.
!     ----------
!        CALL UPDSPTCB(....)

!        Explicit arguments :
!        --------------------
!          INPUT:
!            KM          - zonal wavenumber.
!            KNTMAX      - overdimensioned truncation for "nsmax".
!            KNXMAX      - "nsmax" or KNTMAX ad libitum.
!            KNXPEC2     - number of spectral coefficients corresponding to
!                          truncation KNXMAX.
!            KNLED4      - first dimension of input array POA.
!            KFIRST      - first field.
!            KLAST       - last field.
!            KLASTSUR    - dimension > or = KLAST.
!            KNLTN       - for a given total wave number JN, KNLTN(JN) is the
!                          number of zonal wave numbers available in POA,
!                          corresponding to overdimensioned truncation KNTMAX.
!            KNAXM0      - KNAXM0(KM) is the position in spectral arrays of
!                          truncation KNXMAX,
!                          of the real part of spectral coefficient (n=KM,m=KM).
!            POA         - spectral components for transform.

!          OUTPUT:
!            PSPEC       - spectral array.

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!       Called by UPDSPTC.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-02
!        D. Giard : 93-03-19 truncations NSMAX and NTMAX (see NOTE)
!        R. El Khatib : 94-08-02 Replace number of fields by indexes of the
!                       first and last field
!        L. Isaksen : 95-06-06 Reordering of spectral arrays
!        Modified : AUGUST 96 by K. YESSAD:
!          - provisional duplication into UPDSPTCB.
!          - put all necessary common variables into dummy arguments
!            to allow use of this routine with a truncation different
!            from the model one.
!          - rewriting according to F90 norms.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
!     INPUT:
      INTEGER,INTENT(IN) :: KM,KNTMAX,KNXMAX,KNXPEC2,KNLED4
      INTEGER,INTENT(IN) :: KFIRST,KLAST,KLASTSUR
      INTEGER,INTENT(IN) :: KNLTN(-1:KNTMAX+2)
      INTEGER,INTENT(IN) :: KNAXM0(0:KNXMAX)
      REAL,INTENT(IN) :: POA(KNLED4,2*(KLAST-KFIRST+1))
!     OUTPUT:
      REAL,INTENT(OUT) :: PSPEC(KFIRST:KLASTSUR,KNXPEC2)
!     Interface not yet done.

!*       1.    UPDATE SPECTRAL FIELDS.
!              -----------------------

      IF(KM.EQ.0) THEN

!*       1.1   KM=0

        DO JN=KNLTN(KNXMAX),KNLTN(KM)
          INM=KNAXM0(KM)+KNLTN(JN)*2
!DIR$ IVDEP
          DO JFLD=KFIRST,KLAST
            IR=2*(JFLD-KFIRST)+1
            PSPEC(JFLD,INM)  =POA(JN,IR)
            PSPEC(JFLD,INM+1)=0.0
          ENDDO
        ENDDO

      ELSE

!*       1.2   KM>0

        DO JN=KNLTN(KNXMAX),KNLTN(KM)
          INM=KNAXM0(KM)+(KNLTN(JN)-KM)*2
!DIR$ IVDEP
          DO JFLD=KFIRST,KLAST
            IR=2*(JFLD-KFIRST)+1
            II=IR+1
            PSPEC(JFLD,INM)  =POA(JN,IR)
            PSPEC(JFLD,INM+1)=POA(JN,II)
          ENDDO
        ENDDO

      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE UPDSPTCB


