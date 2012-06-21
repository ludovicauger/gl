      SUBROUTINE EPRFI1BAD(KM,PFFT,PSPEC,KFIRST,KLAST)
!ifdef DOC
!
!**** *EPRFI1BAD* Prepare spectral fields for inverse meridional FFT - adjoint
!
!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!
!**   Interface.
!     ----------
!        *CALL* *EPRFI1BAD(...)*
!
!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PFFT   - spectral components for transform
!                              PSPEC  - spectral array
!                              KFIRST - first field
!                              KLAST  - last field
!
!
!        Implicit arguments :  None.
!        --------------------
!
!     Method.
!     -------
!
!     Externals.   None.
!     ----------
!
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD
!
!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT: from eprfi1b of ALADIN
!
!     Modifications.
!     --------------
!           Original: 96-08-12
!     ------------------------------------------------------------------
!endif
!
      USE YEMDIM   , ONLY : NDGLSUR
!
      INTEGER,INTENT(IN) :: KM,KFIRST,KLAST
      REAL PFFT(NDGLSUR,2*(KLAST-KFIRST+1))
      REAL PSPEC(:,:)
!
! === END OF INTERFACE BLOCK ===
      END SUBROUTINE EPRFI1BAD
