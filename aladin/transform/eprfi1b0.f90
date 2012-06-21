      SUBROUTINE EPRFI1B0(KM,PFFT,PSPEC,KFIRST,KLAST)

      USE YEMDIM   , ONLY : NDGLSUR
      USE YEMLAP   , ONLY : NCPL2M  ,NESM0G

#ifdef DOC

!**** *EPRFI1B* - Prepare spectral fields for inverse meridional FFT

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber

!**   Interface.
!     ----------
!        *CALL* *EPRFI1B(...)*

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
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Patrick Le Moigne: from prfi1b of Arpege/IFS. CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Modified : 98-11-21 R. El Khatib Replace NCPL2MG by NCPL2M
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
        INM=NESM0G(KM)+2*(JN-1)
        DO JFLD=KFIRST,KLAST
          IR=2*(JFLD-KFIRST)+1
          II=IR+1
          PFFT(JN  ,IR)  =  PSPEC(JFLD,INM  )
          PFFT(JN+1,IR)  =  PSPEC(JFLD,INM+1)
          PFFT(JN  ,II)  =  PSPEC(JFLD,INM+2)
          PFFT(JN+1,II)  =  PSPEC(JFLD,INM+3)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EPRFI1B0
