      SUBROUTINE EUPDSPBAD(KM,KFIRST,KLAST,POA,PSPEC)

      USE YEMDIM   , ONLY : NDGLSUR
      USE YEMLAP   , ONLY : NCPL2M   ,NESM0

#ifdef DOC

!**** *EUPDSPBAD* - Update spectral arrays after direct meridional FFT--adjoint

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.

!**   Interface.
!     ----------
!        CALL EUPDSPBAD(KM,KFIRST,KLAST,POA,PSPEC)

!        Explicit arguments :  
!        --------------------  KM - zonal wavenumber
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
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi, CNRM/GMAP/EXT: from EUPDSPB of ALADIN

!     Modifications.
!     --------------
!        Original : 96-08-12
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN)  :: KM,KFIRST,KLAST
      REAL   ,INTENT(IN)  :: PSPEC(:,:)
      REAL   ,INTENT(OUT) :: POA(NDGLSUR,2*(KLAST-KFIRST+1))
! === END OF INTERFACE BLOCK ===
!PLMHA  NDGLL ---> NDGL also in the interface eupdspb.h and eupdspb1.h

!     ------------------------------------------------------------------

!*       0.    NOTE.
!              -----

! The following transfer reads :
! SPEC(k,NESM0(m)+NCPL2M(n)*2)  =POA(nn,2*k-1) (real part)
! SPEC(k,NESM0(m)+NCPL2M(n)*2+1)=POA(nn,2*k  ) (imaginary part)
! with n from m to NSMAX
! and nn=NTMAX+2-n from NTMAX+2-m to NTMAX+2-NSMAX.
! NLTN(m)=NTMAX+2-m : n=NLTN(nn),nn=NLTN(n)
! nn is the loop index.

!*       1.    UPDATE SPECTRAL FIELDS.
!              -----------------------

      DO JN=1,NCPL2M(KM),2
        INM=NESM0(KM)+(JN-1)*2
!DIR$ IVDEP
!OCL NOVREC
        DO JFLD=KFIRST,KLAST
          IR=2*(JFLD-KFIRST)+1
          II=IR+1
          POA(JN  ,IR) = PSPEC(JFLD,INM  )
          POA(JN+1,IR) = PSPEC(JFLD,INM+1)
          POA(JN  ,II) = PSPEC(JFLD,INM+2)
          POA(JN+1,II) = PSPEC(JFLD,INM+3)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EUPDSPBAD
