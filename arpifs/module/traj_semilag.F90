MODULE TRAJ_SEMILAG

!     Purpose.
!     --------
!       Manage semi-lagrangian trajectory

!     Author.
!     -------
!        Y. Tremolet *ECMWF*

!     Modifications.
!     --------------
!        Original : 28-03-02
!        K. YESSAD 04-JAN-2002: pruning (rm obsolete NVLAG=1, PCL05, PX05)
!        Modified by C. Temperton 02-04-24 : allow TSTEP=0 (for testing).

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN , ONLY: NULOUT
USE YOMDIM , ONLY: NFLEVG, NPROMA, NGPBLKS, LGPO3, LSPO3
USE YOMDYN , ONLY: TSTEP , LADVF  , L2TLFF
USE YOMCT0 , ONLY: LIFSTRAJ
USE YOMTRSL, ONLY: NTRSLTYPE, NLENGTSLB
USE TRAJ_DATA, ONLY: TRAJ_SLAG, NTRAJSL3D, NTRAJSL2D, NTRAJSL, &
                   & NSTEPTRAJ, MSTEPTRAJW, MSTEPTRAJR

IMPLICIT NONE

PRIVATE
PUBLIC ALLOCATE_TRAJ_SLAG, DEALLOCATE_TRAJ_SLAG, &
     & STORE_TRAJ_SLAG, GET_TRAJ_SLAG

!-----------------------------------------------------------------------
CONTAINS
!-----------------------------------------------------------------------

SUBROUTINE ALLOCATE_TRAJ_SLAG

IF (NTRSLTYPE==2) THEN ! Other types handled by Clive's code
  NTRAJSL3D = 14
  NTRAJSL2D = 1
  IF (LADVF.AND.L2TLFF) NTRAJSL3D = NTRAJSL3D+2
  IF (LGPO3.OR.LSPO3)   NTRAJSL3D = NTRAJSL3D+1
  NTRAJSL = NTRAJSL3D*NFLEVG+NTRAJSL2D

  IF (LIFSTRAJ) THEN
    CALL ABOR1('Cannot interpolate SL trajectory')
  ELSE
    ALLOCATE(TRAJ_SLAG(NPROMA,NTRAJSL,NGPBLKS,nsteptraj))
  ENDIF

  WRITE(NULOUT,9)'TRAJ_SLAG ',SIZE(TRAJ_SLAG),SHAPE(TRAJ_SLAG)
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
ENDIF

RETURN
END SUBROUTINE ALLOCATE_TRAJ_SLAG

!-----------------------------------------------------------------------

SUBROUTINE DEALLOCATE_TRAJ_SLAG

IF (ALLOCATED(TRAJ_SLAG)) DEALLOCATE(TRAJ_SLAG)

RETURN
END SUBROUTINE DEALLOCATE_TRAJ_SLAG

!-----------------------------------------------------------------------

SUBROUTINE STORE_TRAJ_SLAG(PUL95,PVL95,PTL95,PQL95,PO3L95,PCL95, &
                         & PUL05,PVL05,PTL05,PUT15,PVT15,PURL05, &
                         & PVRL05,PWRL05,PURL5,PVRL5,PWRL5,PX95, &
                         & KSTEP,KBLK,KSTA,KEND)

INTEGER_M,INTENT(IN) :: KBLK,KSTEP,KSTA,KEND
REAL_B,INTENT(IN) :: PUL95 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVL95 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTL95 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PQL95 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PO3L95(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PCL95 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PUL05 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVL05 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTL05 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PUT15 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVT15 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PURL05(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVRL05(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PWRL05(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PURL5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVRL5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PWRL5 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PX95  (NPROMA)

INTEGER_M :: jj,jf,istep
REAL_B :: ZTSTEP

IF (LIFSTRAJ) CALL ABOR1('Cannot interpolate SL trajectory')

istep=MSTEPTRAJW(kstep)
IF (TSTEP == _ZERO_) THEN
  ZTSTEP=_ONE_
ELSE
  ZTSTEP=TSTEP
ENDIF

IF (istep>0) THEN
  jj=0

  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PUL95 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PVL95 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PTL95 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PQL95 (ksta:kend,jf)
  ENDDO
  IF (LGPO3.OR.LSPO3) THEN
    DO jf=1,NFLEVG
      jj=jj+1
      TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PO3L95(ksta:kend,jf)
    ENDDO
  ENDIF
! Some fields are tendencies which include a TSTEP factor which may
! be different when fields will be read in.
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PCL95 (ksta:kend,jf)/ZTSTEP
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PUL05 (ksta:kend,jf)/ZTSTEP
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PVL05 (ksta:kend,jf)/ZTSTEP
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PTL05 (ksta:kend,jf)/ZTSTEP
  ENDDO
  IF (LADVF.AND.L2TLFF) THEN
    DO jf=1,NFLEVG
      jj=jj+1
      TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PUT15 (ksta:kend,jf)
    ENDDO
    DO jf=1,NFLEVG
      jj=jj+1
      TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PVT15 (ksta:kend,jf)
    ENDDO
  ENDIF
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PURL05(ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PVRL05(ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PWRL05(ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PURL5 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PVRL5 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PWRL5 (ksta:kend,jf)
  ENDDO
  jj=jj+1
  TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PX95  (ksta:kend)
ENDIF

RETURN
END SUBROUTINE STORE_TRAJ_SLAG

!-----------------------------------------------------------------------

SUBROUTINE GET_TRAJ_SLAG(PUL95,PVL95,PTL95,PQL95,PO3L95,PCL95, &
                       & PUL05,PVL05,PTL05,PUT15,PVT15,PURL05, &
                       & PVRL05,PWRL05,PURL5,PVRL5,PWRL5,PX95, &
                       & KSTEP,KBLK,KSTA,KEND)

INTEGER_M,INTENT(IN) :: KBLK,KSTEP,KSTA,KEND
REAL_B,INTENT(OUT) :: PUL95 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PVL95 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTL95 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PQL95 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PO3L95(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PCL95 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PUL05 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PVL05 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTL05 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PUT15 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PVT15 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PURL05(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PVRL05(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PWRL05(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PURL5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PVRL5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PWRL5 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PX95  (NPROMA)
INTEGER_M :: jj,jf,istep
REAL_B :: ZTSTEP

istep=MSTEPTRAJR(kstep)
IF (TSTEP == _ZERO_) THEN
  ZTSTEP=_ONE_
ELSE
  ZTSTEP=TSTEP
ENDIF

jj=0

DO jf=1,NFLEVG
  jj=jj+1
  PUL95 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PVL95 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PTL95 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PQL95 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
IF (LGPO3.OR.LSPO3) THEN
  DO jf=1,NFLEVG
    jj=jj+1
    PO3L95(ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
  ENDDO
ENDIF
! Some fields are tendencies which include a TSTEP factor which may
! have been different when fields were written.
DO jf=1,NFLEVG
  jj=jj+1
  PCL95 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)*ZTSTEP
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PUL05 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)*ZTSTEP
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PVL05 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)*ZTSTEP
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PTL05 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)*ZTSTEP
ENDDO
IF (LADVF.AND.L2TLFF) THEN
  DO jf=1,NFLEVG
    jj=jj+1
    PUT15 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    PVT15 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
  ENDDO
ENDIF
DO jf=1,NFLEVG
  jj=jj+1
  PURL05(ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PVRL05(ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PWRL05(ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PURL5 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PVRL5 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PWRL5 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
jj=jj+1
PX95  (ksta:kend)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)

RETURN
END SUBROUTINE GET_TRAJ_SLAG

!-----------------------------------------------------------------------

END MODULE TRAJ_SEMILAG
