      SUBROUTINE EUPDSPB1AD(KM,POA,PSPEC)

      USE YEMDIM   , ONLY : NDGLSUR
      USE YEMLAP   , ONLY : NCPL2M   ,NESM0

#ifdef DOC

!**** *EUPDSPB1* - Update spectral arrays after direct meridional FFT

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.

!**   Interface.
!     ----------
!        CALL EUPDSPB(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  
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
!        Patrick Le Moigne, CNRM/GMAP: from UPDSPB1 of Arpege/IFS

!     Modifications.
!     --------------
!        Original : 96-05-20
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN)    :: KM
      REAL   ,INTENT(OUT)   :: POA(NDGLSUR,2)
      REAL   ,INTENT(IN)    :: PSPEC(:)
! === END OF INTERFACE BLOCK ===

!     ------------------------------------------------------------------

!*       0.    NOTE.
!              -----

! The following transfer reads :
! SPEC(k,NASM0(m)+(NLTN(n)-m)*2)) =POA(nn,2*k-1) (real part)
! SPEC(k,NASM0(m)+(NLTN(n)-m)*2+1)=POA(nn,2*k  ) (imaginary part)
! with n from m to NSMAX
! and nn=NTMAX+2-n from NTMAX+2-m to NTMAX+2-NSMAX.
! NLTN(m)=NTMAX+2-m : n=NLTN(nn),nn=NLTN(n)
! nn is the loop index.

! The previous form was :
! SPEC(k,NASNO(m+NLCM(m)-nx)+m)=POA(nx+1,2*k-1) (real part)
! SPEC(k,NASNO(m+NLCM(m)-nx)-m)=POA(nx+1,2*k  ) (imaginary part)
! with nx=nn-1 as loop index (from 1 to NLCM(m))
! and NLCM(m)=NSMAX+1-m .


!*       1.    UPDATE SPECTRAL FIELDS.
!              -----------------------

      DO JN=1,NCPL2M(KM),2
        INM=NESM0(KM)+(JN-1)*2
        IR=1
        II=IR+1
        POA(JN,IR)  = PSPEC(INM)  
        POA(JN+1,IR)= PSPEC(INM+1)
        POA(JN,II)  = PSPEC(INM+2)
        POA(JN+1,II)= PSPEC(INM+3)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EUPDSPB1AD
