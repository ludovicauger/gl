      SUBROUTINE EPRFI1B1(KM,PFFT,PSPEC)

      USE YEMDIM   , ONLY : NDGLSUR
      USE YEMLAP   , ONLY : NCPL2M   ,NESM0

#ifdef DOC

!**** *EPRFI1B* - Prepare spectral fields for inverse meridional FFT

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber

!**   Interface.
!     ----------
!        *CALL* *EPRFI1B1(...)*

!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PFFT   - spectral components for transform
!                              PSPEC  - spectral array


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
!        Patrick Le Moigne: CNRM/GMAP. from prfi1b of Arpege/IFS

!     Modifications.
!     --------------
!        Original : 96-05-20
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN) :: KM
      REAL PFFT(NDGLSUR,2)
      REAL PSPEC(:)
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS.
!              --------------------------------------------------


      IR=1
      II=IR+1
      DO JN=1,NCPL2M(KM),2
        INM=NESM0(KM)+2*(JN-1)
        PFFT(JN  ,IR) = PSPEC(INM  )
        PFFT(JN+1,IR) = PSPEC(INM+1)
        PFFT(JN  ,II) = PSPEC(INM+2)
        PFFT(JN+1,II) = PSPEC(INM+3)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EPRFI1B1
