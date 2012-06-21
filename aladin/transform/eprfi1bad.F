      SUBROUTINE EPRFI1BAD(KM,PFFT,PSPEC,KFIRST,KLAST)

      USE YEMDIM   , ONLY : NDGLSUR
      USE YEMLAP   , ONLY : NCPL2M   ,NESM0

#ifdef DOC

!**** *EPRFI1BAD* Prepare spectral fields for inverse meridional FFT - adjoint

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber

!**   Interface.
!     ----------
!        *CALL* *EPRFI1BAD(...)*

!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PFFT   - spectral components for transform
!                              PSPEC  - spectral array
!                              KFIRST - first field
!                              KLAST  - last field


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
!        Andras Horanyi CNRM/GMAP/EXT: from eprfi1b of ALADIN

!     Modifications.
!     --------------
!           Original: 96-08-12
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN) :: KM,KFIRST,KLAST
      REAL PFFT(NDGLSUR,2*(KLAST-KFIRST+1))
      REAL PSPEC(:,:)
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS.
!              --------------------------------------------------


      DO JN=1,NCPL2M(KM),2
        INM=NESM0(KM)+2*(JN-1)
!DIR$ IVDEP
        DO JFLD=KFIRST,KLAST
          IR=2*(JFLD-KFIRST)+1
          II=IR+1
          PSPEC(JFLD,INM  ) =  PFFT(JN  ,IR)
          PSPEC(JFLD,INM+1) =  PFFT(JN+1,IR)
          PSPEC(JFLD,INM+2) =  PFFT(JN  ,II) 
          PSPEC(JFLD,INM+3) =  PFFT(JN+1,II) 
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EPRFI1BAD
