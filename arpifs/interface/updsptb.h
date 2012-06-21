      SUBROUTINE UPDSPTB(KM,KFIELD,POA,PSPEC)

      USE YOMDIM   , ONLY : NLED4
      USE YOMLAP   , ONLY : NLTN     ,NATM0

#ifdef DOC

!**** *UPDSPTB* - Update spectral tendencies after direct Legendre transform

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!        from values in POA (tendencies--> truncation NTMAX)

!**   Interface.
!     ----------
!        CALL UPDSPTB(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  KFLSUR - first dimension of PSPEC
!                              KFIELD - number of fields
!                              POA - work array
!                              PSPEC - spectral array

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        D. Giard * METEO-FRANCE * , from UPDSPB

!     Modifications.
!     --------------
!        Original : 93-03-19
!        Modified : 95-08-?? REK : f90
!        Modified : 95-06-06 L. Isaksen - Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN)  :: KM,KFIELD
      REAL   ,INTENT(IN)  :: POA(NLED4,2*KFIELD)
      REAL   ,INTENT(OUT) :: PSPEC(:,:)
      END SUBROUTINE UPDSPTB
