      SUBROUTINE EUPDSPBAD(KM,KFIRST,KLAST,POA,PSPEC)
!ifdef DOC
!
!**** *EUPDSPBAD* - Update spectral arrays after direct meridional FFT--adjoint
!
!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.
!
!**   Interface.
!     ----------
!        CALL EUPDSPBAD(KM,KFIRST,KLAST,POA,PSPEC)
!
!        Explicit arguments :  
!        --------------------  KM - zonal wavenumber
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
!        ARPEGE/ALADIN documentation on TL and AD
!
!     Author.
!     -------
!        Andras Horanyi, CNRM/GMAP/EXT: from EUPDSPB of ALADIN
!
!     Modifications.
!     --------------
!        Original : 96-08-12
!     ------------------------------------------------------------------
!endif
!
      USE YEMDIM   , ONLY : NDGLSUR
!
      INTEGER,INTENT(IN)   :: KM,KFIRST,KLAST
      REAL   ,INTENT(IN)   :: PSPEC(:,:)
      REAL   ,INTENT(OUT)  :: POA(NDGLSUR,2*(KLAST-KFIRST+1))
!
! === END OF INTERFACE BLOCK ===
      END SUBROUTINE EUPDSPBAD
