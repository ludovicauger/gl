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

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE TPM_DISTR       ,ONLY : D, MYSETW
!USE TPM_TRANS
USE TPM_DIM         ,ONLY : R
USE TPMALD_DIM      ,ONLY : RALD
USE TPM_GEOMETRY    ,ONLY : G
USE TPM_FFT         ,ONLY : T

USE EXTPER_MOD      ,ONLY : EXTPER
!

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KFIELDS,KGL
REAL(KIND=JPRB), INTENT(OUT)  :: PREEL(:,:)

INTEGER(KIND=JPIM) :: IGLG,IST,ILEN,IJUMP,JJ,JF,ILOEN,IOFF

REAL(KIND=JPRB) :: ZNORM
REAL(KIND=JPRB) :: ZREEL(KFIELDS,R%NDLON+2)
INTEGER(KIND=JPIM) :: ISTAGTF(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EFTINVAD_MOD:EFTINVAD',0,ZHOOK_HANDLE)
IJUMP = 1

IGLG  = D%NPTRLS(MYSETW)+KGL-1
ILOEN = G%NLOEN(IGLG)
IST   = 2*(G%NMEN(IGLG)+1)+1
ILEN  = ILOEN+3-IST
IOFF  = D%NSTAGTF(KGL)

IF(RALD%LNOEXTZ) THEN
  DO JJ=RALD%NDLUNG,RALD%NDLUXG
    DO JF=1,KFIELDS
      ZREEL(JF,JJ) = PREEL(JF,IOFF+JJ)
    ENDDO
  ENDDO
  ISTAGTF(1)=0
! Periodization of fields in the x direction
  CALL EXTPER(ZREEL,R%NDLON,RALD%NDLUNG,RALD%NDLUXG,KFIELDS,&
    &1,ISTAGTF,0)
  DO JJ = 1,R%NDLON
    DO JF = 1,KFIELDS
      PREEL(JF,IOFF+JJ) = ZREEL(JF,JJ)
    ENDDO
  ENDDO
ENDIF
CALL FFT992(PREEL(1,IOFF+1),T%TRIGS(1,KGL),&
 & T%NFAX(1,KGL),KFIELDS,IJUMP,ILOEN,KFIELDS,-1)

!  ! Change of metric (not in forward routine)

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
