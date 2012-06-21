      SUBROUTINE PRFITC1B(KM,KNSMAX,KNSPEC2,KNLEI1
     &                   ,KFIRST,KLAST,KLASTSUR,KNLCM
     &                   ,KNASM0,PSPEC,PIA)
#ifdef DOC

!**** *PRFITC1B* - Prepare spectral fields for inverse Legendre transform
!                  Version of PRFI1B without common blocks, can be used
!                  for a geometry different from the model geometry.

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!        and put them in an order suitable for the inverse Legendre
!        tranforms. The ordering is from KNSMAX to KM for better conditioning.
!        Elements 1,2 and KNLCM(KM)+1 are zeroed in preparation for computing
!        first order horizontal derivatives in spectral space.

!**   Interface.
!     ----------
!        *CALL* *PRFITC1B(...)*

!        Explicit arguments :
!        -------------------- 

!          INPUT:
!            KM          - zonal wavenumber.
!            KNSMAX      - truncation.
!            KNSPEC2     - number of spectral coefficients.
!            KNLEI1      - first dimension of output array PIA.
!            KFIRST      - first field.
!            KLAST       - last field.
!            KLASTSUR    - dimension > or = KLAST.
!            KNLCM       - for a given zonal wave number KM, KNLCM(KM) is the
!                          number of total wave numbers represented.
!            KNASM0      - KNASM0(KM) is the position in spectral arrays
!                          of the real part of spectral coefficient (n=KM,m=KM).
!            PSPEC       - spectral array.

!          OUTPUT:
!            PIA         - spectral components for transform.


!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------
!       Called by PRFITC1.

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-25
!        Modified : 91-01-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        R. El Khatib : 94-08-02 Replace number of fields by indexes of the
!                       first and last field
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : AUGUST 96 by K. YESSAD:
!          - provisional duplication into PRFITC1B.
!          - put all necessary common variables into dummy arguments
!            to allow use of this routine with a truncation different
!            from the model one.
!          - rewriting according to F90 norms.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
!     INPUT:
      INTEGER,INTENT(IN) :: KM,KNSMAX,KNSPEC2,KNLEI1
      INTEGER,INTENT(IN) :: KFIRST,KLAST,KLASTSUR
      INTEGER,INTENT(IN) :: KNLCM(0:KNSMAX)
      INTEGER,INTENT(IN) :: KNASM0(0:KNSMAX)
      REAL,INTENT(IN) :: PSPEC(KFIRST:KLASTSUR,KNSPEC2)
!     OUTPUT:
      REAL,INTENT(OUT) :: PIA(KNLEI1,2*(KLAST-KFIRST+1))
!     Interface not yet done.

!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS.
!              ------------------------------------

      DO JJ=1,KNLCM(KM)
        INM=KNASM0(KM)+(KNLCM(KM)-JJ)*2
!DIR$ IVDEP
        DO JFLD=KFIRST,KLAST
          IR=2*(JFLD-KFIRST)+1
          II=IR+1
          PIA(JJ+2,IR)=PSPEC(JFLD,INM  )
          PIA(JJ+2,II)=PSPEC(JFLD,INM+1)
        ENDDO
      ENDDO

      DO JK=1,2*(KLAST-KFIRST+1)
        PIA(1,JK)=0.0
        PIA(2,JK)=0.0
        PIA(KNLCM(KM)+3,JK)=0.0
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE PRFITC1B


