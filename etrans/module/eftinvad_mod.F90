MODULE EFTINVAD_MOD
CONTAINS
SUBROUTINE EFTINVAD(PREEL,KFIELDS)


!**** *EFTINVAD - Inverse Fourier transform - adjoint

!     Purpose. Routine for Fourier to Grid-point transform
!     --------

!**   Interface.
!     ----------
!        CALL EFTINVAD(..)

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

INTEGER_M,INTENT(IN) :: KFIELDS
REAL_B, INTENT(OUT)  :: PREEL(:,:)

INTEGER_M :: JGL,IGLG,IST,ILEN,IJUMP,JJ,JF,ILOEN,IOFF

REAL_B ZNORM

!     ------------------------------------------------------------------

IJUMP = 1

#ifndef HLOMP
!$OMP PARALLEL DO SCHEDULE(STATIC,1) PRIVATE(JGL,IGLG,ILOEN,IST,ILEN,IOFF,JJ,JF)
#endif
DO JGL=1,D%NDGL_FS
  IGLG  = D%NPTRLS(MYSETW)+JGL-1
  ILOEN = G%NLOEN(IGLG)
  IST   = 2*(G%NMEN(IGLG)+1)+1
  ILEN  = ILOEN+3-IST
  IOFF  = D%NSTAGTF(JGL)

!  ! Change of metric (not in forward routine)
  
  CALL FFT992(PREEL(1,IOFF+1),T%TRIGS(1,JGL),&
   &T%NFAX(1,JGL),KFIELDS,IJUMP,ILOEN,KFIELDS,-1)

ZNORM=_TWO_*REAL(ILOEN,JPRB)
  DO JJ=1,1
    DO JF=1,KFIELDS
      PREEL(JF,IOFF+JJ) = (ZNORM/_TWO_) * PREEL(JF,IOFF+JJ)
    ENDDO
  ENDDO

  DO JJ=3,ILOEN+1
    DO JF=1,KFIELDS
      PREEL(JF,IOFF+JJ) = ZNORM * PREEL(JF,IOFF+JJ)
    ENDDO
  ENDDO

  DO JJ=1,ILEN
    DO JF=1,KFIELDS
      PREEL(JF,IST+IOFF+JJ-1) = _ZERO_
    ENDDO
  ENDDO
ENDDO

#ifndef HLOMP
!$OMP END PARALLEL DO
#endif

!     ------------------------------------------------------------------

END SUBROUTINE EFTINVAD
END MODULE EFTINVAD_MOD
