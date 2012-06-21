MODULE EFTDIRAD_MOD
CONTAINS
SUBROUTINE EFTDIRAD(PREEL,KFIELDS)


!**** *EFTDIRAD - Direct Fourier transform

!     Purpose. Routine for Grid-point to Fourier transform - adjoint
!     --------

!**   Interface.
!     ----------
!        CALL EFTDIRAD(..)

!        Explicit arguments :  PREEL   - Fourier/grid-point array
!        --------------------  KFIELDS - number of fields

!     Method.
!     -------

!     Externals.  FFT992 - FFT routine
!     ----------  
!                 

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-03-03

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE TPM_DISTR
USE TPM_TRANS
USE TPM_GEOMETRY
USE TPM_FFT

IMPLICIT NONE

INTEGER_M,INTENT(IN)  :: KFIELDS
REAL_B, INTENT(INOUT) :: PREEL(:,:)

INTEGER_M :: JGL,IGLG,IST,ILEN,IJUMP,JJ,JF,ILOEN,IOFF

REAL_B ZNORM
!     ------------------------------------------------------------------

IJUMP = 1
#ifndef HLOMP

!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JGL,IGLG,ILOEN,IST,ILEN,IOFF,JJ,JF)
#endif
DO JGL=1,D%NDGL_FS
  IGLG = D%NPTRLS(MYSETW)+JGL-1
  ILOEN = G%NLOEN(IGLG)
  IST  = 2*(G%NMEN(IGLG)+1)+1
  ILEN = ILOEN+3-IST
  IOFF  = D%NSTAGTF(JGL)
  
  DO JJ=1,ILEN
    DO JF=1,KFIELDS
      PREEL(JF,IST+IOFF+JJ-1) = _ZERO_
    ENDDO
  ENDDO

  DO JJ=1,1
    DO JF=1,KFIELDS
      PREEL(JF,IOFF+JJ) = _TWO_ * PREEL(JF,IOFF+JJ)
    ENDDO
  ENDDO
!ha

  CALL FFT992(PREEL(1,IOFF+1),T%TRIGS(1,JGL),&
   &T%NFAX(1,JGL),KFIELDS,IJUMP,ILOEN,KFIELDS,1)

  ! Change of metric (not in forward routine)

  ZNORM=_ONE_/(_TWO_*REAL(ILOEN,JPRB))
  DO JJ=1,ILOEN
    DO JF=1,KFIELDS
      PREEL(JF,IOFF+JJ) = ZNORM * PREEL(JF,IOFF+JJ)
    ENDDO
  ENDDO 

ENDDO
#ifndef HLOMP
!$OMP END PARALLEL DO
#endif

!     ------------------------------------------------------------------

END SUBROUTINE EFTDIRAD
END MODULE EFTDIRAD_MOD
