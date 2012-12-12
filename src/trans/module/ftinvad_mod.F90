MODULE FTINVAD_MOD
CONTAINS
SUBROUTINE FTINVAD(PREEL,KFIELDS,KGL)


!**** *FTINVAD - Inverse Fourier transform - adjoint

!     Purpose. Routine for Fourier to Grid-point transform
!     --------

!**   Interface.
!     ----------
!        CALL FTINVAD(..)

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

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE TPM_DISTR       ,ONLY : D, MYSETW
USE TPM_DIM         ,ONLY : R
USE TPMALD_DIM      ,ONLY : RALD
!USE TPM_TRANS
USE TPM_GEOMETRY    ,ONLY : G
USE EXTPER_MOD      ,ONLY : EXTPER
USE TPM_FFT         ,ONLY : T
!

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KFIELDS,KGL
REAL(KIND=JPRB), INTENT(INOUT)  :: PREEL(:,:)

INTEGER(KIND=JPIM) :: IGLG,IST,ILEN,IJUMP,JJ,JF,ILOEN,IOFF
REAL(KIND=JPRB) :: ZREEL(KFIELDS,R%NDLON)
INTEGER(KIND=JPIM) :: ISTAGTF(R%NDGL)

!     ------------------------------------------------------------------

IJUMP = 1
IGLG  = D%NPTRLS(MYSETW)+KGL-1
IF(RALD%LNOEXTZ) THEN
  ILOEN=R%NDLON
ELSE
  ILOEN = G%NLOEN(IGLG)
ENDIF
IST   = 2*(G%NMEN(IGLG)+1)+1
ILEN  = ILOEN+3-IST
IOFF  = D%NSTAGTF(KGL)

  ! Change of metric (not in forward routine)
DO JJ=1,G%NLOEN(IGLG)
  DO JF=1,KFIELDS
    ZREEL(JF,JJ) = PREEL(JF,IOFF+JJ)*ILOEN
  ENDDO
ENDDO
IF(RALD%LNOEXTZ) THEN
! Periodization of fields in x direction
  DO JJ = 1,R%NDGL-KGL+1
    ISTAGTF(JJ) = D%NSTAGTF(KGL+JJ-1)
  ENDDO
  CALL EXTPER(ZREEL,R%NDLON,RALD%NDLUNG,RALD%NDLUXG,KFIELDS,&
    &D%NDGL_FS,ISTAGTF,0)
ENDIF
DO JJ = 1,ILOEN
  DO JF=1,KFIELDS
    PREEL(JF,IOFF+JJ) = ZREEL(JF,JJ)
  ENDDO
ENDDO
CALL FFT992(PREEL(1,IOFF+1),T%TRIGS(1,KGL),&
 &T%NFAX(1,KGL),KFIELDS,IJUMP,ILOEN,KFIELDS,-1)

DO JJ=1,ILEN
  DO JF=1,KFIELDS
    PREEL(JF,IST+IOFF+JJ-1) = 0.0_JPRB
  ENDDO
ENDDO

!     ------------------------------------------------------------------

END SUBROUTINE FTINVAD
END MODULE FTINVAD_MOD
