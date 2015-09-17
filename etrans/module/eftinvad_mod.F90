MODULE EFTINVAD_MOD
CONTAINS
SUBROUTINE EFTINVAD(PREEL,KFIELDS,KGL)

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

!     Author.
!     -------
!        Mats Hamrud *ECMWF*

!     Modifications.
!     --------------
!        Original : 00-03-03
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        D. Degrauwe  (Feb 2012): Alternative extension zone (E')
!        R. El Khatib 01-Sep-2015 support for FFTW transforms

!     ------------------------------------------------------------------

USE, INTRINSIC :: ISO_C_BINDING

USE PARKIND1  ,ONLY : JPIM, JPIB, JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE TPM_DISTR       ,ONLY : D, MYSETW
USE TPM_DIM         ,ONLY : R
USE TPM_GEOMETRY    ,ONLY : G
USE TPM_FFT         ,ONLY : T
#ifdef WITH_FFTW
USE TPM_FFTW        ,ONLY : TW, CREATE_PLAN_FFTW
#endif
USE ABORT_TRANS_MOD ,ONLY : ABORT_TRANS
!

IMPLICIT NONE

#include "fftw3.f03.h"

INTEGER(KIND=JPIM),INTENT(IN) :: KFIELDS,KGL
REAL(KIND=JPRB), INTENT(OUT)  :: PREEL(:,:)

REAL(KIND=JPRB),ALLOCATABLE :: ZFFT(:,:)
INTEGER(KIND=JPIM) :: IGLG,IST,ILEN,IJUMP,JJ,JF,ILOEN
INTEGER(KIND=JPIM) :: IOFF,IRLEN,ICLEN
INTEGER(KIND=JPIB) :: IPLAN_R2C

REAL(KIND=JPRB) :: ZNORM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EFTINVAD_MOD:EFTINVAD',0,ZHOOK_HANDLE)
IJUMP = 1

IGLG  = D%NPTRLS(MYSETW)+KGL-1
ILOEN = G%NLOEN(IGLG)+R%NNOEXTZL
IST   = 2*(G%NMEN(IGLG)+1)+1
ILEN  = ILOEN+3-IST
IOFF  = D%NSTAGTF(KGL)

!  ! Change of metric (not in forward routine)
  
IF( T%LFFT992 )THEN
  CALL FFT992(PREEL(1,IOFF+1),T%TRIGS(1,KGL),&
   &T%NFAX(1,KGL),KFIELDS,IJUMP,ILOEN,KFIELDS,-1)
#ifdef WITH_FFTW
ELSEIF( TW%LFFTW )THEN
    IRLEN=G%NLOEN(IGLG)+R%NNOEXTZL
    ICLEN=(IRLEN/2+1)*2
    CALL CREATE_PLAN_FFTW(IPLAN_R2C,-1,IRLEN,KFIELDS)
    ALLOCATE(ZFFT(IOFF+1:IOFF+ICLEN,KFIELDS))
    DO JF=1,KFIELDS
      DO JJ=1,IRLEN
        ZFFT(IOFF+JJ,JF) =PREEL(JF,IOFF+JJ)
      ENDDO
    ENDDO
    CALL DFFTW_EXECUTE_DFT_R2C(IPLAN_R2C,ZFFT,ZFFT)
    DO JJ=1,ICLEN
      DO JF=1,KFIELDS
        PREEL(JF,IOFF+JJ)=ZFFT(IOFF+JJ,JF)/REAL(IRLEN,JPRB)
      ENDDO
    ENDDO
    DEALLOCATE(ZFFT)
#endif
ELSE
  CALL ABORT_TRANS('EFTINVAD_MOD:EFTINVAD: NO FFT PACKAGE SELECTED')
ENDIF

ZNORM=2.0_JPRB*REAL(ILOEN,JPRB)
DO JJ=1,1
  DO JF=1,KFIELDS
    PREEL(JF,IOFF+JJ) = (ZNORM/2.0_JPRB) * PREEL(JF,IOFF+JJ)
  ENDDO
ENDDO

DO JJ=3,ILOEN+1
  DO JF=1,KFIELDS
    PREEL(JF,IOFF+JJ) = ZNORM * PREEL(JF,IOFF+JJ)
  ENDDO
ENDDO

DO JJ=1,ILEN
  DO JF=1,KFIELDS
    PREEL(JF,IST+IOFF+JJ-1) = 0.0_JPRB
  ENDDO
ENDDO
IF (LHOOK) CALL DR_HOOK('EFTINVAD_MOD:EFTINVAD',1,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

END SUBROUTINE EFTINVAD
END MODULE EFTINVAD_MOD
