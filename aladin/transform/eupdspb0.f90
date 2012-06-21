      SUBROUTINE EUPDSPB0(KM,KFIRST,KLAST,POA,PSPEC)

      USE YOMDIM   , ONLY : NSPEC2G
      USE YEMDIM   , ONLY : NDGLSUR
      USE YEMLAP   , ONLY : NCPL2M   ,NESM0G

#ifdef DOC

!**** *EUPDSPB0* - Update spectral arrays after direct FFT transform

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.

!**   Interface.
!     ----------
!        CALL EUPDSPB(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  KFLSUR - first dimension of PSPEC
!                              KFIRST - first field
!                              KLAST  - last field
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
!        Patrick Le Moigne, CNRM/GMAP: from UPDSPB of Arpege/IFS

!     Modifications.
!     --------------
!        Original : 96-05-20
!        Modified : 98-11-21 R. El Khatib Replace NCPL2MG by NCPL2M
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN)  :: KM,KFIRST,KLAST
      REAL   ,INTENT(IN)  :: POA(NDGLSUR,2*(KLAST-KFIRST+1))
      REAL   ,INTENT(OUT) :: PSPEC(KLAST-KFIRST+1,NSPEC2G)
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

!*       0.    NOTE.
!              -----


!*       1.    UPDATE SPECTRAL FIELDS.


      DO JN=1,NCPL2M(KM),2
        INM=NESM0G(KM)+(JN-1)*2
!DIR$ IVDEP
        DO JFLD=KFIRST,KLAST
          IR=2*(JFLD-KFIRST)+1
          II=IR+1
          PSPEC(JFLD,INM)    =POA(JN,IR)
          PSPEC(JFLD,INM+1)  =POA(JN+1,IR)
          PSPEC(JFLD,INM+2)  =POA(JN,II)
          PSPEC(JFLD,INM+3)  =POA(JN+1,II)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EUPDSPB0
