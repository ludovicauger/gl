      SUBROUTINE EPRFI1B0(KM,PFFT,PSPEC,KFIRST,KLAST)
!ifdef DOC
!
!**** *EPRFI1B* - Prepare spectral fields for inverse meridional FFT
!
!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!
!**   Interface.
!     ----------
!        *CALL* *EPRFI1B(...)*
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
!        ECMWF Research Department documentation of the IFS
!
!     Author.
!     -------
!        Patrick Le Moigne: from prfi1b of Arpege/IFS. CNRM/GMAP/EXT
!
!     Modifications.
!     --------------
!     ------------------------------------------------------------------
!endif
!
      USE YEMDIM   , ONLY : NDGLSUR
!
      INTEGER,INTENT(IN) :: KM,KFIRST,KLAST
      REAL PFFT((NDGLSUR),2*(KLAST-KFIRST+1))
      REAL PSPEC(:,:)
!
! === END OF INTERFACE BLOCK ===
!
      END SUBROUTINE EPRFI1B0
