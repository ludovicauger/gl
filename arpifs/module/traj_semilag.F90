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

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN , ONLY : NULOUT, NULERR
USE YOMVAR , ONLY : NUPTRA
USE YOMDIM , ONLY : NFLEVG, NPROMA, NGPBLKS, LGPO3, LSPO3
USE YOMDYN , ONLY : TSTEP , LADVF  , L2TLFF
USE YOMCT0 , ONLY : LSLAG, lifstraj
USE TRAJ_UTILITY

IMPLICIT NONE
SAVE

REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_SLAG(:,:,:,:)
INTEGER_M :: NTRAJSL
INTEGER_M,ALLOCATABLE :: mtype_slag_traj(:)

PRIVATE
PUBLIC ALLOCATE_TRAJ_SLAG, DEALLOCATE_TRAJ_SLAG, &
     & STORE_TRAJ_SLAG, GET_TRAJ_SLAG, READ_TRAJ_SLAG

CONTAINS

!-----------------------------------------------------------------------

SUBROUTINE ALLOCATE_TRAJ_SLAG

USE YOMTRSL, ONLY : NTRSLTYPE, NLENGTSLB
IMPLICIT NONE

IF (LSLAG) THEN
  IF (NTRSLTYPE==2) THEN ! Other types handled by Clive's code
    NTRAJSL = 14*NFLEVG+1
    IF (LADVF.AND.L2TLFF) NTRAJSL = NTRAJSL+2*NFLEVG
    IF (LGPO3.OR.LSPO3) NTRAJSL = NTRAJSL+NFLEVG

    IF (lifstraj) THEN
      ALLOCATE(TRAJ_SLAG(NPROMA,NTRAJSL,NGPBLKS,1))
      TRAJ_SLAG(:,:,:,:)=0.0  ! Needed to copy into TRAJ_BUF
    ELSE
      ALLOCATE(TRAJ_SLAG(NPROMA,NTRAJSL,NGPBLKS,nsteptraj))
    ENDIF
    ALLOCATE(mtype_slag_traj(NTRAJSL))
    mtype_slag_traj(:)=129
    WRITE(nulout,9)'TRAJ_SLAG ',SIZE(TRAJ_SLAG),SHAPE(TRAJ_SLAG)
  ENDIF
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE ALLOCATE_TRAJ_SLAG

!-----------------------------------------------------------------------

SUBROUTINE DEALLOCATE_TRAJ_SLAG

IF (ALLOCATED(TRAJ_SLAG)) DEALLOCATE(TRAJ_SLAG)
IF (ALLOCATED(mtype_slag_traj)) DEALLOCATE(mtype_slag_traj)

RETURN
END SUBROUTINE DEALLOCATE_TRAJ_SLAG

!-----------------------------------------------------------------------

SUBROUTINE STORE_TRAJ_SLAG(PUL95,PVL95,PTL95,PQL95,PO3L95,PCL95, &
                         & PUL05,PVL05,PTL05,PUT15,PVT15,PURL05, &
                         & PVRL05,PWRL05,PURL5,PVRL5,PWRL5,PX95, &
                         & KSTEP,KBLK,KSTA,KEND)

IMPLICIT NONE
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
CHARACTER(LEN=18) :: cfile

istep=msteptraj(kstep)
IF (lifstraj) istep=min(istep,1)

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
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PCL95 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PUL05 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PVL05 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_SLAG(ksta:kend,jj,kblk,istep)=PTL05 (ksta:kend,jf)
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

  IF (lifstraj .AND. (kblk==NGPBLKS)) THEN
    ALLOCATE(TRAJ_BUF(NPROMA,NTRAJSL,NGPBLKS))

    DO jj=1,4*NFLEVG
      TRAJ_BUF(:,jj,:)=TRAJ_SLAG(:,jj,:,istep)
    ENDDO

!   Some tendency fields include a TSTEP factor which may
!   be different when field read in.
    DO jj=4*NFLEVG+1,8*NFLEVG
      TRAJ_BUF(:,jj,:)=TRAJ_SLAG(:,jj,:,istep)/TSTEP
    ENDDO

    DO jj=8*NFLEVG+1,NTRAJSL
      TRAJ_BUF(:,jj,:)=TRAJ_SLAG(:,jj,:,istep)
    ENDDO

    cfile(1:8)='trajslag'
    write(cfile( 9:12),'("_",I3.3)')nuptra
    write(cfile(13:18),'("_",I5.5)')msteptraj(kstep)
    CALL WRITE_GRID_GRIB(cfile,traj_grib,mtype_slag_traj, &
                       & 0,NTRAJSL,TRAJ_BUF,ltrajcubic)
    DEALLOCATE(TRAJ_BUF)
  ENDIF
ENDIF

RETURN
END SUBROUTINE STORE_TRAJ_SLAG

!-----------------------------------------------------------------------

SUBROUTINE GET_TRAJ_SLAG(PUL95,PVL95,PTL95,PQL95,PO3L95,PCL95, &
                       & PUL05,PVL05,PTL05,PUT15,PVT15,PURL05, &
                       & PVRL05,PWRL05,PURL5,PVRL5,PWRL5,PX95, &
                       & KSTEP,KBLK,KSTA,KEND)

IMPLICIT NONE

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

istep=ITRAJ_STEP(kstep)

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
DO jf=1,NFLEVG
  jj=jj+1
  PCL95 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PUL05 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PVL05 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
ENDDO
DO jf=1,NFLEVG
  jj=jj+1
  PTL05 (ksta:kend,jf)=TRAJ_SLAG(ksta:kend,jj,kblk,istep)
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

SUBROUTINE READ_TRAJ_SLAG

INTEGER_M :: istep, jj
CHARACTER(LEN=18) :: cfile

ALLOCATE(TRAJ_BUF(NPROMA,NTRAJSL,NGPBLKS))
TRAJ_BUF=0.0

DO istep=1,nsteptraj
  cfile(1:8)='trajslag'
  write(cfile( 9:12),'("_",I3.3)')nuptra
  write(cfile(13:18),'("_",I5.5)')istep
  CALL READ_GRID_GRIB(cfile,NTRAJSL,TRAJ_BUF)

  DO jj=1,4*NFLEVG
    TRAJ_SLAG(:,jj,:,istep)=TRAJ_BUF(:,jj,:)
  ENDDO

! Some tendency fields include a TSTEP factor which may
! be different when fields were written.
  DO jj=4*NFLEVG+1,8*NFLEVG
    TRAJ_SLAG(:,jj,:,istep)=TRAJ_BUF(:,jj,:)*TSTEP
  ENDDO

  DO jj=8*NFLEVG+1,NTRAJSL
    TRAJ_SLAG(:,jj,:,istep)=TRAJ_BUF(:,jj,:)
  ENDDO
ENDDO

DEALLOCATE(TRAJ_BUF)

RETURN
END SUBROUTINE READ_TRAJ_SLAG

!-----------------------------------------------------------------------

END MODULE TRAJ_SEMILAG
