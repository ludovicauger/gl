MODULE TRAJ_SURFACE

!     Purpose.
!     --------
!       Manage surface trajectory

!     Author.
!     -------
!        Y. Tremolet *ECMWF*

!     Modifications.
!     --------------
!        Original : 2000-11-23

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN , ONLY : NULOUT, NULERR
USE YOMDIM , ONLY : NPROMA, NGPBLKS
USE YOMDPHY, ONLY : NGP
USE YOMVAR , ONLY : NUPTRA
USE YOMCT0, ONLY : lifstraj
USE TRAJ_CONST, ONLY: MTRAJCST, GP_TRAJ_CST
USE TRAJ_UTILITY

IMPLICIT NONE
SAVE

REAL(KIND=MKINDTRAJ), ALLOCATABLE :: TRAJ_SRFC(:,:,:,:)
INTEGER_M,ALLOCATABLE :: MTRAJSFC(:)

PRIVATE
PUBLIC ALLOCATE_TRAJ_SFC, DEALLOCATE_TRAJ_SFC, &
     & STORE_TRAJ_SFC, GET_TRAJ_SFC, READ_TRAJ_SFC, &
     & MTRAJSFC

CONTAINS

!-----------------------------------------------------------------------

SUBROUTINE ALLOCATE_TRAJ_SFC

IF (lifstraj) THEN
  ALLOCATE(TRAJ_SRFC(NPROMA,NGP5,NGPBLKS,1))
  TRAJ_SRFC(:,:,:,:)=0.0   ! For copy into TRAJ_BUF
ELSE
  ALLOCATE(TRAJ_SRFC(NPROMA,NGP5,NGPBLKS,nsteptraj))
ENDIF
ALLOCATE(GP_TRAJ_CST(NPROMA,NTRAJ_CST,NGPBLKS))

WRITE(NULOUT,9)'TRAJ_SRFC ',SIZE(TRAJ_SRFC),SHAPE(TRAJ_SRFC)
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE ALLOCATE_TRAJ_SFC

!-----------------------------------------------------------------------

SUBROUTINE DEALLOCATE_TRAJ_SFC

IF (ALLOCATED(TRAJ_SRFC)) DEALLOCATE(TRAJ_SRFC)
IF (ALLOCATED(GP_TRAJ_CST)) DEALLOCATE(GP_TRAJ_CST)

RETURN
END SUBROUTINE DEALLOCATE_TRAJ_SFC

!-----------------------------------------------------------------------

SUBROUTINE STORE_TRAJ_SFC(PGPSFC,KSTEP,KBLK,KSTA,KEND)

INTEGER_M,INTENT(IN) :: KBLK,KSTEP,KSTA,KEND
REAL_B,INTENT(IN) :: PGPSFC(NPROMA,NGP)
INTEGER_M :: jf,istep
CHARACTER(LEN=18) :: cfile
LOGICAL :: llcst

istep=msteptraj(kstep)
llcst=(istep==1)
IF (lifstraj) istep=min(istep,1)

IF (istep>0) THEN
  DO jf=1,NGP5
    TRAJ_SRFC(ksta:kend,jf,kblk,istep)=PGPSFC(ksta:kend,MTRAJSFC(jf))
  ENDDO
  IF (llcst) THEN
    DO jf=1,NTRAJ_CST
      GP_TRAJ_CST(ksta:kend,jf,kblk)=PGPSFC(ksta:kend,MTRAJCST(jf))
    ENDDO
  ENDIF

  IF (lifstraj .AND. (kblk==NGPBLKS)) THEN
    cfile(1:8)='trajsurf'
    write(cfile( 9:12),'("_",I3.3)')nuptra
    write(cfile(13:18),'("_",I5.5)')msteptraj(kstep)

    ALLOCATE(TRAJ_BUF(NPROMA,NGP5,NGPBLKS))
    TRAJ_BUF(:,:,:)=TRAJ_SRFC(:,:,:,istep)
    CALL WRITE_GRID_GRIB(cfile,traj_grib,mtype_surf_traj, &
                       & 0,ngp5,TRAJ_BUF,ltrajcubic)
    DEALLOCATE(TRAJ_BUF)
  ENDIF
ENDIF

RETURN
END SUBROUTINE STORE_TRAJ_SFC

!-----------------------------------------------------------------------

SUBROUTINE GET_TRAJ_SFC(PGPSFC,PGPCST,KSTEP,KBLK,KSTA,KEND)

IMPLICIT NONE

INTEGER_M,INTENT(IN) :: KBLK,KSTEP,KSTA,KEND
REAL_B,INTENT(OUT) :: PGPSFC(NPROMA,NGP5),PGPCST(NPROMA,NTRAJ_CST)
INTEGER_M :: jf,istep

istep=ITRAJ_STEP(kstep)

DO jf=1,NGP5
  PGPSFC(ksta:kend,jf)=TRAJ_SRFC(ksta:kend,jf,kblk,istep)
ENDDO

DO jf=1,NTRAJ_CST
  PGPCST(ksta:kend,jf)=GP_TRAJ_CST(ksta:kend,jf,kblk)
ENDDO

RETURN
END SUBROUTINE GET_TRAJ_SFC

!-----------------------------------------------------------------------

SUBROUTINE READ_TRAJ_SFC

INTEGER_M :: istep
CHARACTER(LEN=18) :: cfile

ALLOCATE(TRAJ_BUF(NPROMA,NGP5,NGPBLKS))
TRAJ_BUF(:,:,:)=0.0

DO istep=1,nsteptraj
  cfile(1:8)='trajsurf'
  write(cfile( 9:12),'("_",I3.3)')nuptra
  write(cfile(13:18),'("_",I5.5)')istep

  CALL READ_GRID_GRIB(cfile,ngp5,TRAJ_BUF)
  TRAJ_SRFC(:,:,:,istep)=TRAJ_BUF(:,:,:)
ENDDO

DEALLOCATE(TRAJ_BUF)

! CALL grid_minmaxavg(ngp5,TRAJ_SRFC(:,:,:,2))

RETURN
END SUBROUTINE READ_TRAJ_SFC

!-----------------------------------------------------------------------

END MODULE TRAJ_SURFACE
