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
USE TRAJ_DATA, ONLY: NGP5, NTRAJ_CST, TRAJ_SRFC, TRAJ_CST, MTRAJSFC, MTRAJCST, &
                   & MSTEPTRAJW, MSTEPTRAJR, LTRAJSAVE_CST, TRAJ_BUF, &
                   & NSTEPTRAJ, traj_grib,mtype_surf_traj,ltrajcubic

IMPLICIT NONE

PRIVATE
PUBLIC ALLOCATE_TRAJ_SFC, DEALLOCATE_TRAJ_SFC, &
     & STORE_TRAJ_SFC, STORE_TRAJ_CST, GET_TRAJ_SFC, READ_TRAJ_SFC

!-----------------------------------------------------------------------
CONTAINS
!-----------------------------------------------------------------------

SUBROUTINE ALLOCATE_TRAJ_SFC

IF (lifstraj) THEN
  ALLOCATE(TRAJ_SRFC(NPROMA,NGP5,NGPBLKS,1))
  TRAJ_SRFC(:,:,:,:)=0.0   ! For copy into TRAJ_BUF
ELSE
  ALLOCATE(TRAJ_SRFC(NPROMA,NGP5,NGPBLKS,nsteptraj))
ENDIF
IF (LTRAJSAVE_CST) ALLOCATE(TRAJ_CST(NPROMA,NTRAJ_CST,NGPBLKS))

WRITE(NULOUT,9)'TRAJ_SRFC ',SIZE(TRAJ_SRFC),SHAPE(TRAJ_SRFC)
WRITE(NULOUT,9)'TRAJ_CST  ',SIZE(TRAJ_CST ),SHAPE(TRAJ_CST)
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE ALLOCATE_TRAJ_SFC

!-----------------------------------------------------------------------

SUBROUTINE DEALLOCATE_TRAJ_SFC

IF (ALLOCATED(TRAJ_SRFC)) DEALLOCATE(TRAJ_SRFC)
IF (ALLOCATED(TRAJ_CST )) DEALLOCATE(TRAJ_CST)

RETURN
END SUBROUTINE DEALLOCATE_TRAJ_SFC

!-----------------------------------------------------------------------

SUBROUTINE STORE_TRAJ_SFC(PGPSFC,KSTEP,KBLK,KSTA,KEND)

INTEGER_M,INTENT(IN) :: KBLK,KSTEP,KSTA,KEND
REAL_B,INTENT(IN) :: PGPSFC(NPROMA,NGP)
INTEGER_M :: jf,istep
CHARACTER(LEN=20) :: cfile

istep=MSTEPTRAJW(kstep)
IF (lifstraj) istep=min(istep,1)

IF (istep>0) THEN
  DO jf=1,NGP5
    TRAJ_SRFC(ksta:kend,jf,kblk,istep)=PGPSFC(ksta:kend,MTRAJSFC(jf))
  ENDDO

  IF (lifstraj .AND. (kblk==NGPBLKS)) THEN
    cfile(1:20)='TRAJHR00/trajsurf000'
    write(cfile( 7: 8),'(I2.2)')nuptra
    write(cfile(18:20),'(I3.3)')MSTEPTRAJW(kstep)
    write(nulout,*)'Saving surface trajectory in ',cfile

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

SUBROUTINE STORE_TRAJ_CST(PGPSFC,KSTEP,KBLK,KSTA,KEND)

INTEGER_M,INTENT(IN) :: KBLK,KSTEP,KSTA,KEND
REAL_B,INTENT(IN) :: PGPSFC(NPROMA,NGP)
INTEGER_M :: jf,istep

istep=MSTEPTRAJW(kstep)
IF (istep==1) THEN
  DO jf=1,NTRAJ_CST
    TRAJ_CST(ksta:kend,jf,kblk)=PGPSFC(ksta:kend,MTRAJCST(jf))
  ENDDO
  IF (KBLK==NGPBLKS) WRITE(nulout,*)'STORE_TRAJ_CST: constants saved'
ENDIF

RETURN
END SUBROUTINE STORE_TRAJ_CST

!-----------------------------------------------------------------------

SUBROUTINE GET_TRAJ_SFC(PGPSFC,PGPCST,KSTEP,KBLK,KSTA,KEND)

INTEGER_M,INTENT(IN) :: KBLK,KSTEP,KSTA,KEND
REAL_B,INTENT(OUT) :: PGPSFC(NPROMA,NGP5),PGPCST(NPROMA,NTRAJ_CST)
INTEGER_M :: jf,istep

istep=MSTEPTRAJR(kstep)

DO jf=1,NGP5
  PGPSFC(ksta:kend,jf)=TRAJ_SRFC(ksta:kend,jf,kblk,istep)
ENDDO

DO jf=1,NTRAJ_CST
  PGPCST(ksta:kend,jf)=TRAJ_CST(ksta:kend,jf,kblk)
ENDDO

RETURN
END SUBROUTINE GET_TRAJ_SFC

!-----------------------------------------------------------------------

SUBROUTINE READ_TRAJ_SFC(kstep)

INTEGER_M, INTENT(IN) :: kstep
CHARACTER(LEN=20) :: cfile

ALLOCATE(TRAJ_BUF(NPROMA,NGP5,NGPBLKS))
TRAJ_BUF(:,:,:)=0.0

cfile(1:20)='TRAJHR00/trajsurf000'
write(cfile( 7: 8),'(I2.2)')nuptra
write(cfile(18:20),'(I3.3)')kstep

write(nulout,*)'Reading surface trajectory from ',cfile

CALL READ_GRID_GRIB(cfile,ngp5,TRAJ_BUF)
TRAJ_SRFC(:,:,:,kstep)=TRAJ_BUF(:,:,:)

DEALLOCATE(TRAJ_BUF)

RETURN
END SUBROUTINE READ_TRAJ_SFC

!-----------------------------------------------------------------------

END MODULE TRAJ_SURFACE
