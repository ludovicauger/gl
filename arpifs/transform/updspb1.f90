      SUBROUTINE UPDSPB1(KM,POA,PSPEC)

      USE YOMDIM   , ONLY : NSMAX    ,NLED4
      USE YOMLAP   , ONLY : NLTN     ,NASM0

#ifdef DOC

!**** *UPDSPB1* - Update spectral arrays after direct Legendre transform

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.

!**   Interface.
!     ----------
!        CALL UPDSPB(....)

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-02
!        D. Giard : 93-03-19 truncations NSMAX and NTMAX (see NOTE)
!        R. El Khatib : 94-08-02 Replace number of fields by indexes of the
!                       first and last field
!        L. Isaksen : 95-06-06 Reordering of spectral arrays
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)
      INTEGER,INTENT(IN)    :: KM
      REAL   ,INTENT(IN)    :: POA(NLED4,2)
      REAL   ,INTENT(OUT)   :: PSPEC(:)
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


!*       1.1   KM=0

      IF(KM.EQ.0) THEN
        DO JN=NLTN(NSMAX),NLTN(KM)
          INM=NASM0(KM)+NLTN(JN)*2
          IR=1
          PSPEC(INM)  =POA(JN,IR)
          PSPEC(INM+1)=0.0
        ENDDO

!*       1.2   KM!=0

      ELSE
        DO JN=NLTN(NSMAX),NLTN(KM)
          INM=NASM0(KM)+(NLTN(JN)-KM)*2
          IR=1
          II=IR+1
          PSPEC(INM)  =POA(JN,IR)
          PSPEC(INM+1)=POA(JN,II)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE UPDSPB1
