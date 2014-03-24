SUBROUTINE SUJQDATA(klev,ksmax,pcovt,pcovv,pcovd,k3d,pcov3)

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
INTEGER(KIND=JPIM), INTENT(IN) :: klev,ksmax,k3d
REAL(KIND=JPRB), INTENT(OUT) :: pcovt(klev+1,klev+1,0:ksmax)
REAL(KIND=JPRB), INTENT(OUT) :: pcovv(klev,klev,0:ksmax)
REAL(KIND=JPRB), INTENT(OUT) :: pcovd(klev,klev,0:ksmax)
REAL(KIND=JPRB), INTENT(OUT) :: pcov3(klev,klev,0:ksmax,k3d)

CHARACTER(LEN=3)  :: clvar
CHARACTER(LEN=10) :: clid
CHARACTER(LEN=72) :: clcom
CHARACTER(LEN=32) :: clfile
INTEGER(KIND=JPIM) :: ioproc,i3d
INTEGER(KIND=JPIM) :: IULTMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "bcastcov.intfb.h"

! ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJQDATA',0,ZHOOK_HANDLE)

! Read data on ioproc
! -------------------
clfile='moderr.cov'
WRITE(NULOUT,*)'Reading covariances from file ',clfile
ioproc=1
CALL GSTATS(1798,0)
IF (MYPROC==ioproc) THEN
  IULTMP = RESERVE_LUN()
  OPEN(IULTMP,file=clfile,form='unformatted')

! File header
! -----------
  READ(IULTMP)clid
  READ(IULTMP)clcom

  WRITE(NULOUT,*)'ID=',clid
  WRITE(NULOUT,*)'Comment=',clcom

! Read covariance T-ps
! ---------------------
  READ(IULTMP)clvar
  WRITE(NULOUT,*)'Reading vertical ',clvar,' total covariances'
  IF (clvar/="TPS") CALL ABOR1('SUJQDATA: Error TPS')
  CALL READCOVAR(IULTMP,klev+1,ksmax,pcovt)

! Read covariance Vor
! -------------------
  READ(IULTMP)clvar
  WRITE(NULOUT,*)'Reading vertical ',clvar,' total covariances'
  IF (clvar/="VOR") CALL ABOR1('SUJQDATA: Error VOR')
  CALL READCOVAR(IULTMP,klev,ksmax,pcovv)

! Read covariance Div
! -------------------
  READ(IULTMP)clvar
  WRITE(NULOUT,*)'Reading vertical ',clvar,' total covariances'
  IF (clvar/="DIV") CALL ABOR1('SUJQDATA: Error DIV')
  CALL READCOVAR(IULTMP,klev,ksmax,pcovd)

! Read covariance Hum
! -------------------
  i3d=0
  IF (ALPHAQ_Q>0.0_JPRB) THEN
    i3d=i3d+1
    READ(IULTMP)clvar
    WRITE(NULOUT,*)'Reading vertical ',clvar,' total covariances'
    IF (clvar/="HUM") CALL ABOR1('SUJQDATA: Error HUM')
    CALL READCOVAR(IULTMP,klev,ksmax,pcov3(:,:,:,i3d))
  ENDIF

! Read covariance Ozn
! -------------------
  IF (ALPHAQ_O>0.0_JPRB) THEN
    i3d=i3d+1
    READ(IULTMP)clvar
    WRITE(NULOUT,*)'Reading vertical ',clvar,' total covariances'
    IF (clvar/="OZN") CALL ABOR1('SUJQDATA: Error OZN')
    CALL READCOVAR(IULTMP,klev,ksmax,pcov3(:,:,:,i3d))
  ENDIF

  CLOSE(IULTMP)
  CALL FREE_LUN(IULTMP)
ENDIF
CALL GSTATS(1798,1)

! Broadcast data on all PEs
! -------------------------
IF (NPROC>1) THEN
  CALL BCASTCOV(klev,ksmax,PCOVT,PCOVV,PCOVD,k3d,PCOV3,ioproc)
ENDIF

!mf  Security : force covariances for vor/div at n=0 to n=1 values
pcovv(:,:,0)=pcovv(:,:,1)
pcovd(:,:,0)=pcovd(:,:,1)

IF (LHOOK) CALL DR_HOOK('SUJQDATA',1,ZHOOK_HANDLE)
! ------------------------------------------------------------------
CONTAINS
! ------------------------------------------------------------------
SUBROUTINE READCOVAR(kuin,klev,ksmax,pcov)

IMPLICIT NONE
INTEGER(KIND=JPIM), INTENT(IN) :: kuin,klev,ksmax
REAL(KIND=JPRB), INTENT(OUT) :: pcov(klev,klev,0:ksmax)

INTEGER(KIND=JPIM) :: jn,ii,ip,ilev,ismax
REAL(KIND=JPRB) :: zzz(klev,klev)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUJQDATA:READCOVAR',0,ZHOOK_HANDLE)

! Read dimensions
READ(kuin)ilev,ismax
IF (ilev/=klev) CALL ABOR1('SUJQDATA:READCOVAR: Error levels')
IF (ismax<ksmax) CALL ABOR1('SUJQDATA:READCOVAR: Error resolution')

! Read covariances up to wavenumber KSMAX.
DO jn=0,ksmax
  READ(kuin)ii
  IF (ii/=jn) THEN
    WRITE(NULERR,*)'SUJQDATA:READCOVAR: Wrong N: ii,jn=',ii,jn
    CALL ABOR1('SUJQDATA:READCOVAR: Error N')
  ENDIF
  READ(kuin)pcov(:,:,jn)
ENDDO

! Advance to next variable in file
DO jn=ksmax+1,ismax
  READ(kuin)ii
  IF (ii/=jn) THEN
    WRITE(NULERR,*)'SUJQDATA:READCOVAR: Wrong N: ii,jn=',ii,jn
    CALL ABOR1('SUJQDATA:READCOVAR: Error N')
  ENDIF
  READ(kuin)zzz(:,:)
ENDDO

! Security...
READ(kuin)ip
IF (ip/=31415927) THEN
  WRITE(NULERR,*)'SUJQDATA:READCOVAR: Wrong Pi',ip
  CALL ABOR1('SUJQDATA:READCOVAR: Error Pi')
ENDIF

IF (LHOOK) CALL DR_HOOK('SUJQDATA:READCOVAR',1,ZHOOK_HANDLE)
END SUBROUTINE READCOVAR

! ------------------------------------------------------------------

END SUBROUTINE SUJQDATA
