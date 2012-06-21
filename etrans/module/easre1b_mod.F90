MODULE EASRE1B_MOD
CONTAINS
SUBROUTINE EASRE1B(KFIELD,KM,KMLOC,PIA)

#include "tsmbkind.h"

USE TPM_DIM
USE TPM_TRANS
USE TPM_GEOMETRY
USE TPM_DISTR


!**** *ASRE1B* - Recombine antisymmetric and symmetric parts

!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays and update the correct parts of the state
!        variables.

!**   Interface.
!     ----------
!        *CALL* *ASRE1B(..)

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
!        Original : 00-02-01 From ASRE1B in IFS CY22R1

!     ------------------------------------------------------------------


IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KFIELD,KM,KMLOC
REAL_B, INTENT(IN)    :: PIA(:,:)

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
   FOUBUF_IN(IISTAN+JFLD)=PIA(JGL,JFLD)
ENDDO
ENDDO
!     ------------------------------------------------------------------

END SUBROUTINE EASRE1B
END MODULE EASRE1B_MOD
