      SUBROUTINE EPRFI1B1AD(KM,PFFT,PSPEC)

      USE YEMDIM   , ONLY : NDGLSUR
      USE YEMLAP   , ONLY : NCPL2M   ,NESM0

#ifdef DOC

!**** *EPRFI1BAD* - Prepare spectral fields for inverse meridional FFT - adjoint

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber

!**   Interface.
!     ----------
!        *CALL* *EPRFI1B1AD(KM,PFFT,PSPEC)*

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
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT: from EPRFI1B of ALADIN

!     Modifications.
!     --------------
!        Original : 96-08-12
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
        PSPEC(INM  ) =  PFFT(JN  ,IR)
        PSPEC(INM+1) =  PFFT(JN+1,IR)
        PSPEC(INM+2) =  PFFT(JN  ,II)
        PSPEC(INM+3) =  PFFT(JN+1,II) 
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EPRFI1B1AD
