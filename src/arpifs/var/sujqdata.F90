SUBROUTINE SUJQDATA(KLEV,KSMAX,PCOVT,PCOVV,PCOVD,K3D,PCOV3)

!     Purpose:
!     --------
!       Read model error covariance data.
!       Adapted from SUJBDAT.

!     Author.
!     -------
!       Y. Tremolet
!       Original 11-May-2004

!     Modifications.
!     --------------
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
! ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULERR, RESERVE_LUN, FREE_LUN
USE YOMMODERR, ONLY : ALPHAQ_Q,ALPHAQ_O
USE YOMMP0   , ONLY : NPROC, MYPROC

IMPLICIT NONE
INTEGER(KIND=JPIM), INTENT(IN) :: KLEV,KSMAX,K3D
REAL(KIND=JPRB), INTENT(OUT) :: PCOVT(KLEV+1,KLEV+1,0:KSMAX)
REAL(KIND=JPRB), INTENT(OUT) :: PCOVV(KLEV,KLEV,0:KSMAX)
REAL(KIND=JPRB), INTENT(OUT) :: PCOVD(KLEV,KLEV,0:KSMAX)
REAL(KIND=JPRB), INTENT(OUT) :: PCOV3(KLEV,KLEV,0:KSMAX,K3D)

CHARACTER(LEN=3)  :: CLVAR
CHARACTER(LEN=10) :: CLID
CHARACTER(LEN=72) :: CLCOM
CHARACTER(LEN=32) :: CLFILE
INTEGER(KIND=JPIM) :: IOPROC,I3D
INTEGER(KIND=JPIM) :: IULTMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "bcastcov.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJQDATA',0,ZHOOK_HANDLE)

! Read data on ioproc
! -------------------
CLFILE='moderr.cov'
WRITE(NULOUT,*)'Reading covariances from file ',clfile
IOPROC=1
CALL GSTATS(1798,0)
IF (MYPROC==IOPROC) THEN
  IULTMP = RESERVE_LUN()
  OPEN(IULTMP,FILE=CLFILE,FORM='unformatted')

! File header
! -----------
  READ(IULTMP)CLID
  READ(IULTMP)CLCOM

  WRITE(NULOUT,*)'ID=',clid
  WRITE(NULOUT,*)'Comment=',clcom

! Read covariance T-ps
! ---------------------
  READ(IULTMP)CLVAR
  WRITE(NULOUT,*)'Reading vertical ',clvar,' total covariances'
  IF (CLVAR/="TPS") CALL ABOR1('SUJQDATA: Error TPS')
  CALL READCOVAR(IULTMP,KLEV+1,KSMAX,PCOVT)

! Read covariance Vor
! -------------------
  READ(IULTMP)CLVAR
  WRITE(NULOUT,*)'Reading vertical ',clvar,' total covariances'
  IF (CLVAR/="VOR") CALL ABOR1('SUJQDATA: Error VOR')
  CALL READCOVAR(IULTMP,KLEV,KSMAX,PCOVV)

! Read covariance Div
! -------------------
  READ(IULTMP)CLVAR
  WRITE(NULOUT,*)'Reading vertical ',clvar,' total covariances'
  IF (CLVAR/="DIV") CALL ABOR1('SUJQDATA: Error DIV')
  CALL READCOVAR(IULTMP,KLEV,KSMAX,PCOVD)

! Read covariance Hum
! -------------------
  I3D=0
  IF (ALPHAQ_Q>0.0_JPRB) THEN
    I3D=I3D+1
    READ(IULTMP)CLVAR
    WRITE(NULOUT,*)'Reading vertical ',clvar,' total covariances'
    IF (CLVAR/="HUM") CALL ABOR1('SUJQDATA: Error HUM')
    CALL READCOVAR(IULTMP,KLEV,KSMAX,PCOV3(:,:,:,I3D))
  ENDIF

! Read covariance Ozn
! -------------------
  IF (ALPHAQ_O>0.0_JPRB) THEN
    I3D=I3D+1
    READ(IULTMP)CLVAR
    WRITE(NULOUT,*)'Reading vertical ',clvar,' total covariances'
    IF (CLVAR/="OZN") CALL ABOR1('SUJQDATA: Error OZN')
    CALL READCOVAR(IULTMP,KLEV,KSMAX,PCOV3(:,:,:,I3D))
  ENDIF

  CLOSE(IULTMP)
  CALL FREE_LUN(IULTMP)
ENDIF
CALL GSTATS(1798,1)

! Broadcast data on all PEs
! -------------------------
IF (NPROC>1) THEN
  CALL BCASTCOV(KLEV,KSMAX,PCOVT,PCOVV,PCOVD,K3D,PCOV3,IOPROC)
ENDIF

!mf  Security : force covariances for vor/div at n=0 to n=1 values
PCOVV(:,:,0)=PCOVV(:,:,1)
PCOVD(:,:,0)=PCOVD(:,:,1)

IF (LHOOK) CALL DR_HOOK('SUJQDATA',1,ZHOOK_HANDLE)
! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------
SUBROUTINE READCOVAR(KUIN,KLEV,KSMAX,PCOV)

IMPLICIT NONE
INTEGER(KIND=JPIM), INTENT(IN) :: KUIN,KLEV,KSMAX
REAL(KIND=JPRB), INTENT(OUT) :: PCOV(KLEV,KLEV,0:KSMAX)

INTEGER(KIND=JPIM) :: JN,II,IP,ILEV,ISMAX
REAL(KIND=JPRB) :: ZZZ(KLEV,KLEV)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUJQDATA:READCOVAR',0,ZHOOK_HANDLE)

! Read dimensions
READ(KUIN)ILEV,ISMAX
IF (ILEV/=KLEV) CALL ABOR1('SUJQDATA:READCOVAR: Error levels')
IF (ISMAX<KSMAX) CALL ABOR1('SUJQDATA:READCOVAR: Error resolution')

! Read covariances up to wavenumber KSMAX.
DO JN=0,KSMAX
  READ(KUIN)II
  IF (II/=JN) THEN
    WRITE(NULERR,*)'SUJQDATA:READCOVAR: Wrong N: ii,jn=',ii,jn
    CALL ABOR1('SUJQDATA:READCOVAR: Error N')
  ENDIF
  READ(KUIN)PCOV(:,:,JN)
ENDDO

! Advance to next variable in file
DO JN=KSMAX+1,ISMAX
  READ(KUIN)II
  IF (II/=JN) THEN
    WRITE(NULERR,*)'SUJQDATA:READCOVAR: Wrong N: ii,jn=',ii,jn
    CALL ABOR1('SUJQDATA:READCOVAR: Error N')
  ENDIF
  READ(KUIN)ZZZ(:,:)
ENDDO

! Security...
READ(KUIN)IP
IF (IP/=31415927) THEN
  WRITE(NULERR,*)'SUJQDATA:READCOVAR: Wrong Pi',ip
  CALL ABOR1('SUJQDATA:READCOVAR: Error Pi')
ENDIF

IF (LHOOK) CALL DR_HOOK('SUJQDATA:READCOVAR',1,ZHOOK_HANDLE)
END SUBROUTINE READCOVAR

! ------------------------------------------------------------------

END SUBROUTINE SUJQDATA
