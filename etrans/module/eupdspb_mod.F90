MODULE EUPDSPB_MOD
CONTAINS
SUBROUTINE EUPDSPB(KM,KFIELD,POA,PSPEC,KFLDPTR)


!**** *EUPDSPB* - Update spectral arrays after direct Legendre transform

!     Purpose.
!     --------
!        To update spectral arrays for a fixed zonal wave-number
!         from values in POA.

!**   Interface.
!     ----------
!        CALL EUPDSPB(....)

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

INTEGER_M,INTENT(IN)  :: KM,KFIELD
REAL_B   ,INTENT(IN)  :: POA(:,:)
REAL_B   ,INTENT(OUT) :: PSPEC(:,:)
INTEGER_M,INTENT(IN),OPTIONAL :: KFLDPTR(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, INM, IR, JFLD, JN, ISMAX, ITMAX, IASM0,IFLD


!     ------------------------------------------------------------------



!*       1.    UPDATE SPECTRAL FIELDS.
!              -----------------------
IF(PRESENT(KFLDPTR)) THEN
 DO JN=1,DALD%NCPL2M(KM),2
  INM=DALD%NESM0(KM)+(JN-1)*2
  DO JFLD=1,KFIELD
    IR= 2*JFLD-1
    II=IR+1
    IFLD = KFLDPTR(JFLD)
    PSPEC(IFLD,INM)    =POA(JN,IR)
    PSPEC(IFLD,INM+1)  =POA(JN+1,IR)
    PSPEC(IFLD,INM+2)  =POA(JN,II)
    PSPEC(IFLD,INM+3)  =POA(JN+1,II)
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
    PSPEC(JFLD,INM)    =POA(JN,IR)
    PSPEC(JFLD,INM+1)  =POA(JN+1,IR)
    PSPEC(JFLD,INM+2)  =POA(JN,II)
    PSPEC(JFLD,INM+3)  =POA(JN+1,II)
  ENDDO
 ENDDO
ENDIF

END SUBROUTINE EUPDSPB
END MODULE EUPDSPB_MOD
