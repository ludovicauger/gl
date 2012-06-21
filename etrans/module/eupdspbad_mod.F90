MODULE EUPDSPBAD_MOD
CONTAINS
SUBROUTINE EUPDSPBAD(KM,KFIELD,POA,PSPEC,KFLDPTR)


!**** *EUPDSPBAD* - Update spectral arrays after direct Legendre transform

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.

!**   Interface.
!     ----------
!        CALL EUPDSPBAD(....)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  KFIELD  - number of fields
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

#include "tsmbkind.h"

USE TPM_DIM
USE TPM_FIELDS
USE TPM_DISTR

USE TPMALD_DISTR

IMPLICIT NONE

INTEGER_M,INTENT(IN)    :: KM,KFIELD
REAL_B   ,INTENT(OUT)   :: POA(:,:)
REAL_B   ,INTENT(INOUT) :: PSPEC(:,:)
INTEGER_M,INTENT(IN),OPTIONAL :: KFLDPTR(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, INM, IR, JFLD, JN, ISMAX, ITMAX, IASM0,IFLD


!     ------------------------------------------------------------------

!*       0.    NOTE.
!              -----

! The following transfer reads :
! SPEC(k,NASM0(m)+NLTN(n)*2)  =POA(nn,2*k-1) (real part)
! SPEC(k,NASM0(m)+NLTN(n)*2+1)=POA(nn,2*k  ) (imaginary part)
! with n from m to NSMAX
! and nn=NTMAX+2-n from NTMAX+2-m to NTMAX+2-NSMAX.
! NLTN(m)=NTMAX+2-m : n=NLTN(nn),nn=NLTN(n)
! nn is the loop index.

!     ------------------------------------------------------------------

POA(:,:) = _ZERO_
  
IF(PRESENT(KFLDPTR)) THEN

  DO JFLD=1,KFIELD
    IR= 2*JFLD-1
    II=IR+1
    IFLD = KFLDPTR(JFLD)
!DIR$ IVDEP
!OCL NOVREC
    DO JN=1,DALD%NCPL2M(KM),2
      INM=DALD%NESM0(KM)+(JN-1)*2
      POA(JN,IR)   = PSPEC(IFLD,INM)
      POA(JN+1,IR) = PSPEC(IFLD,INM+1)
      POA(JN,II)   = PSPEC(IFLD,INM+2)
      POA(JN+1,II) = PSPEC(IFLD,INM+3)
      PSPEC(IFLD,INM  )= _ZERO_
      PSPEC(IFLD,INM+1)= _ZERO_
      PSPEC(IFLD,INM+2)= _ZERO_
      PSPEC(IFLD,INM+3)= _ZERO_
    ENDDO
  ENDDO

ELSE

  DO JN=1,DALD%NCPL2M(KM),2
    INM=DALD%NESM0(KM)+(JN-1)*2
!DIR$ IVDEP
!OCL NOVREC
    DO JFLD=1,KFIELD
      IR= 2*JFLD-1
      II=IR+1
      POA(JN,IR)   = PSPEC(JFLD,INM)
      POA(JN+1,IR) = PSPEC(JFLD,INM+1)
      POA(JN,II)   = PSPEC(JFLD,INM+2)
      POA(JN+1,II) = PSPEC(JFLD,INM+3)
      PSPEC(JFLD,INM  )= _ZERO_
      PSPEC(JFLD,INM+1)= _ZERO_
      PSPEC(JFLD,INM+2)= _ZERO_
      PSPEC(JFLD,INM+3)= _ZERO_
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

END SUBROUTINE EUPDSPBAD
END MODULE EUPDSPBAD_MOD
