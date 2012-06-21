MODULE EASRE1BAD_MOD
CONTAINS
SUBROUTINE EASRE1BAD(KFIELD,KM,KMLOC,PIA)

#include "tsmbkind.h"

USE TPM_DIM
USE TPM_TRANS
USE TPM_GEOMETRY
USE TPM_DISTR


!**** *EASRE1BAD* - Recombine antisymmetric and symmetric parts - adjoint

!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays and update the correct parts of the state
!        variables.

!**   Interface.
!     ----------
!        *CALL* *EASRE1BAD(..)

!        Explicit arguments :  
!        -------------------   KFIELD - number of fields (input-c)
!                              KM - zonal wavenumber(input-c) 
!                              KMLOC - local version of KM (input-c)
!                              PAOA - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM (input)
!                              PSOA - symmetric part of Fourier
!                              fields for zonal wavenumber KM (input)

!        Implicit arguments :  FOUBUF_IN - output buffer (output)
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
!        Original : 00-02-01 From ASRE1BAD in IFS CY22R1

!     ------------------------------------------------------------------


IMPLICIT NONE

INTEGER_M, INTENT(IN)  :: KFIELD,KM,KMLOC

REAL_B, INTENT(OUT)    :: PIA(:,:)

!     LOCAL INTEGERS
INTEGER_M :: ISL, IGLS, JFLD, JGL ,IPROC, IPROCS, IDGNH
INTEGER_M :: ISTAN(R%NDGNH),ISTAS(R%NDGNH)

INTEGER_M :: IISTAN

!     ------------------------------------------------------------------

!*       1.    RECOMBINATION  OF SYMMETRIC AND ANTSYMMETRIC PARTS.
!              ---------------------------------------------------

DO JFLD  =1,2*KFIELD
DO JGL=1,R%NDGL
  IPROC=D%NPROCL(JGL)
   IISTAN=(D%NSTAGT0B(IPROC) + D%NPNTGTB1(KMLOC,JGL))*2*KFIELD
   PIA(JGL,JFLD)=FOUBUF_IN(IISTAN+JFLD)
ENDDO
ENDDO

!     ------------------------------------------------------------------

END SUBROUTINE EASRE1BAD
END MODULE EASRE1BAD_MOD

