      SUBROUTINE EUPDSPB0(KM,KFIRST,KLAST,POA,PSPEC)
!ifdef DOC
!
!**** *EUPDSPB* - Update spectral arrays after direct meridional FFT
!
!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.
!
!**   Interface.
!     ----------
!        CALL UPDSPB(....)
!
!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  KFLSUR - first dimension of PSPEC
!                              KFIRST - first field
!                              KLAST  - last field
!                              POA - work array
!                              PSPEC - spectral array
!
!        Implicit arguments :  None
!        --------------------
!
!     Method.
!     -------
!
!     Externals.
!     ----------
!
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!
!     Author.
!     -------
!        Patrick Le Moigne, CNRM/GMAP: from UPDSPB of Arpege/IFS
!
!     Modifications.
!     --------------
!        Original : 96-05-20
!     ------------------------------------------------------------------
!endif
!
      USE YEMDIM   , ONLY : NDGLSUR
!
      INTEGER,INTENT(IN)  :: KM,KFIRST,KLAST
      REAL   ,INTENT(IN)  :: POA(NDGLSUR,2*(KLAST-KFIRST+1))
      REAL   ,INTENT(OUT) :: PSPEC(:,:)
!
      END SUBROUTINE EUPDSPB0
