MODULE EPRFI1B_MOD
CONTAINS
SUBROUTINE EPRFI1B(KM,PIA,PSPEC,KFIELDS,KFLDPTR)

#include "tsmbkind.h"

USE TPM_DIM
USE TPM_DISTR
USE TPMALD_DISTR
#ifdef DOC

!**** *PRFI1* - Prepare spectral fields for inverse Legendre transform

!     Purpose.
!     --------
!        To extract the spectral fields for a specific zonal wavenumber
!        and put them in an order suitable for the inverse Legendre           .
!        tranforms.The ordering is from NSMAX to KM for better conditioning.
!        Elements 1,2 and NLCM(KM)+1 are zeroed in preparation for computing
!        u,v and derivatives in spectral space.

!**   Interface.
!     ----------
!        *CALL* *PRFI1B(...)*

!        Explicit arguments :  KM     - zonal wavenumber
!        ------------------    PIA    - spectral components for transform
!                              PSPEC  - spectral array
!                              KFIELDS  - number of fields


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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-02-01 From PRFI1B in IFS CY22R1

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M,INTENT(IN)   :: KM,KFIELDS
REAL_B   ,INTENT(IN)   :: PSPEC(:,:)
REAL_B   ,INTENT(OUT)  :: PIA(:,:)
INTEGER_M,INTENT(IN),OPTIONAL :: KFLDPTR(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: II, INM, IR, J, JFLD, ILCM, IOFF,IFLD


!     ------------------------------------------------------------------

!*       1.    EXTRACT FIELDS FROM SPECTRAL ARRAYS.
!              --------------------------------------------------


ILCM = DALD%NCPL2M(KM) 
IOFF = DALD%NESM0(KM)

IF(PRESENT(KFLDPTR)) THEN
  DO JFLD=1,KFIELDS
    IR = 2*(JFLD-1)+1
    II = IR+1
    IFLD = KFLDPTR(JFLD)
    DO J=1,ILCM,2
      INM = IOFF+(J-1)*2
      PIA(J  ,IR) = PSPEC(IFLD,INM  )
      PIA(J+1,IR) = PSPEC(IFLD,INM+1)
      PIA(J  ,II) = PSPEC(IFLD,INM+2)
      PIA(J+1,II) = PSPEC(IFLD,INM+3)
    ENDDO
  ENDDO

ELSE
  DO J=1,ILCM,2
    INM = IOFF+(J-1)*2
    !DIR$ IVDEP
    !OCL NOVREC
    DO JFLD=1,KFIELDS
      IR = 2*(JFLD-1)+1
      II = IR+1
      PIA(J  ,IR) = PSPEC(JFLD,INM  )
      PIA(J+1,IR) = PSPEC(JFLD,INM+1)
      PIA(J  ,II) = PSPEC(JFLD,INM+2)
      PIA(J+1,II) = PSPEC(JFLD,INM+3)
    ENDDO
  ENDDO

ENDIF

!     ------------------------------------------------------------------

END SUBROUTINE EPRFI1B
END MODULE EPRFI1B_MOD
