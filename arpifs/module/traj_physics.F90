MODULE TRAJ_PHYSICS

!     Purpose.
!     --------
!       Manage physics trajectory

!     Author.
!     -------
!        Y. Tremolet *ECMWF*

!     Modifications.
!     --------------
!        Original : 01-03-02

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN , ONLY: NULOUT
USE YOMDIM , ONLY: NPROMA, NGPBLKS, NFLEVG
USE YOMDPHY, ONLY: NCSS,NTILES
USE YOMCT0 , ONLY: LIFSTRAJ
USE TRAJ_DATA, ONLY: NSTEPTRAJ, NTRAJP, MSTEPTRAJW, MSTEPTRAJR, TRAJ_PHYS

IMPLICIT NONE

PRIVATE
PUBLIC ALLOCATE_TRAJ_PHYS, DEALLOCATE_TRAJ_PHYS, &
     & STORE_TRAJ_PHYS, GET_TRAJ_PHYS

!-----------------------------------------------------------------------
CONTAINS
!-----------------------------------------------------------------------

SUBROUTINE ALLOCATE_TRAJ_PHYS

NTRAJP=9*NFLEVG+2*(NFLEVG+1)+3*NCSS+5*NTILES+10

IF (LIFSTRAJ) THEN
  CALL ABOR1('Cannot interpolate physics trajectory')
ELSE
  ALLOCATE(TRAJ_PHYS(NPROMA,NTRAJP,NGPBLKS,NSTEPTRAJ))
ENDIF

WRITE(NULOUT,9)'TRAJ_PHYS ',SIZE(TRAJ_PHYS),SHAPE(TRAJ_PHYS)
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE ALLOCATE_TRAJ_PHYS

!-----------------------------------------------------------------------

SUBROUTINE DEALLOCATE_TRAJ_PHYS

IF (ALLOCATED(TRAJ_PHYS)) DEALLOCATE(TRAJ_PHYS)

RETURN
END SUBROUTINE DEALLOCATE_TRAJ_PHYS

!-----------------------------------------------------------------------

SUBROUTINE STORE_TRAJ_PHYS(PTT95,PQT95,PUT95,PVT95,PVVEL5,PSPT95,PSPT15, &
                         & PTET5,PTEQ5,PTEU5,PTEV5,PEMTED5,PTRSOL5,PWSA95, &
                         & PTSA95,PSNS95,PWL95,PTL95,PTIA95,PNTOP5,PNBAS5, &
                         & PACPR5,PGZ0M5,PLZ0H5,PUSTRTI5,PVSTRTI5,PAHFSTI5, &
                         & PEVAPTI5,PTSKTI5,KSTEP,KBLK,KSTA,KEND)

INTEGER_M,INTENT(IN) :: KBLK,KSTEP,KSTA,KEND
REAL_B,INTENT(IN) :: PTT95   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PQT95   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PUT95   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVT95   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSPT95  (NPROMA)
REAL_B,INTENT(IN) :: PSPT15  (NPROMA)
REAL_B,INTENT(IN) :: PTEQ5   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTET5   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTEU5   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTEV5   (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVVEL5  (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PEMTED5 (NPROMA,NFLEVG+1)
REAL_B,INTENT(IN) :: PTRSOL5 (NPROMA,NFLEVG+1)
REAL_B,INTENT(IN) :: PWSA95  (NPROMA,NCSS)
REAL_B,INTENT(IN) :: PTSA95  (NPROMA,NCSS)
REAL_B,INTENT(IN) :: PTIA95  (NPROMA,NCSS)
REAL_B,INTENT(IN) :: PSNS95  (NPROMA)
REAL_B,INTENT(IN) :: PWL95   (NPROMA)
REAL_B,INTENT(IN) :: PTL95   (NPROMA)
REAL_B,INTENT(IN) :: PNTOP5  (NPROMA)
REAL_B,INTENT(IN) :: PNBAS5  (NPROMA)
REAL_B,INTENT(IN) :: PACPR5  (NPROMA)
REAL_B,INTENT(IN) :: PGZ0M5  (NPROMA)
REAL_B,INTENT(IN) :: PLZ0H5  (NPROMA)
REAL_B,INTENT(IN) :: PUSTRTI5(NPROMA,NTILES)
REAL_B,INTENT(IN) :: PVSTRTI5(NPROMA,NTILES)
REAL_B,INTENT(IN) :: PAHFSTI5(NPROMA,NTILES)
REAL_B,INTENT(IN) :: PEVAPTI5(NPROMA,NTILES)
REAL_B,INTENT(IN) :: PTSKTI5 (NPROMA,NTILES)

INTEGER_M :: jj,jf,istep

IF (LIFSTRAJ) CALL ABOR1('Cannot interpolate physics trajectory')
istep=MSTEPTRAJW(kstep)

IF (istep>0) THEN
  jj=0

!       1.      UPPER AIR 3D FIELDS
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PTT95 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PQT95 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PUT95 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PVT95 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PTET5 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PTEQ5 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PTEU5 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PTEV5 (ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PVVEL5(ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG+1
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PEMTED5(ksta:kend,jf)
  ENDDO
  DO jf=1,NFLEVG+1
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PTRSOL5(ksta:kend,jf)
  ENDDO

!       2.      SOIL 3D FIELDS
  DO jf=1,NCSS
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PTSA95(ksta:kend,jf)
  ENDDO
  DO jf=1,NCSS
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PWSA95(ksta:kend,jf)
  ENDDO
  DO jf=1,NCSS
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PTIA95(ksta:kend,jf)
  ENDDO

!       3.     SURFACE 2D FIELDS
  jj=jj+1
  TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PSPT95(ksta:kend)
  jj=jj+1
  TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PSPT15(ksta:kend)
  jj=jj+1
  TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PSNS95(ksta:kend)
  jj=jj+1
  TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PWL95(ksta:kend)
  jj=jj+1
  TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PTL95(ksta:kend)
  jj=jj+1
  TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PNTOP5(ksta:kend)
  jj=jj+1
  TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PNBAS5(ksta:kend)
  jj=jj+1
  TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PACPR5(ksta:kend)
  jj=jj+1
  TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PGZ0M5(ksta:kend)
  jj=jj+1
  TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PLZ0H5(ksta:kend)

!       4.      SOIL 2D FIELDS (TILES)
  DO jf=1,NTILES
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PUSTRTI5(ksta:kend,jf)
  ENDDO
  DO jf=1,NTILES
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PVSTRTI5(ksta:kend,jf)
  ENDDO
  DO jf=1,NTILES
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PAHFSTI5(ksta:kend,jf)
  ENDDO
  DO jf=1,NTILES
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PEVAPTI5(ksta:kend,jf)
  ENDDO
  DO jf=1,NTILES
    jj=jj+1
    TRAJ_PHYS(ksta:kend,jj,kblk,istep)=PTSKTI5 (ksta:kend,jf)
  ENDDO
ENDIF

RETURN
END SUBROUTINE STORE_TRAJ_PHYS

!-----------------------------------------------------------------------

SUBROUTINE GET_TRAJ_PHYS(PTT95,PQT95,PUT95,PVT95,PVVEL5,PSPT95,PSPT15, &
                       & PTET5,PTEQ5,PTEU5,PTEV5,PEMTED5,PTRSOL5,PWSA95, &
                       & PTSA95,PSNS95,PWL95,PTL95,PTIA95,PNTOP5,PNBAS5, &
                       & PACPR5,PGZ0M5,PLZ0H5,PUSTRTI5,PVSTRTI5,PAHFSTI5, &
                       & PEVAPTI5,PTSKTI5,KSTEP,KBLK,KSTA,KEND)

INTEGER_M,INTENT(IN) :: KBLK,KSTEP,KSTA,KEND
REAL_B,INTENT(OUT) :: PTT95   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PQT95   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PUT95   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PVT95   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSPT95  (NPROMA)
REAL_B,INTENT(OUT) :: PSPT15  (NPROMA)
REAL_B,INTENT(OUT) :: PTEQ5   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTET5   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTEU5   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PTEV5   (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PVVEL5  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PEMTED5 (NPROMA,NFLEVG+1)
REAL_B,INTENT(OUT) :: PTRSOL5 (NPROMA,NFLEVG+1)
REAL_B,INTENT(OUT) :: PWSA95  (NPROMA,NCSS)
REAL_B,INTENT(OUT) :: PTSA95  (NPROMA,NCSS)
REAL_B,INTENT(OUT) :: PTIA95  (NPROMA,NCSS)
REAL_B,INTENT(OUT) :: PSNS95  (NPROMA)
REAL_B,INTENT(OUT) :: PWL95   (NPROMA)
REAL_B,INTENT(OUT) :: PTL95   (NPROMA)
REAL_B,INTENT(OUT) :: PNTOP5  (NPROMA)
REAL_B,INTENT(OUT) :: PNBAS5  (NPROMA)
REAL_B,INTENT(OUT) :: PACPR5  (NPROMA)
REAL_B,INTENT(OUT) :: PGZ0M5  (NPROMA)
REAL_B,INTENT(OUT) :: PLZ0H5  (NPROMA)
REAL_B,INTENT(OUT) :: PUSTRTI5(NPROMA,NTILES)
REAL_B,INTENT(OUT) :: PVSTRTI5(NPROMA,NTILES)
REAL_B,INTENT(OUT) :: PAHFSTI5(NPROMA,NTILES)
REAL_B,INTENT(OUT) :: PEVAPTI5(NPROMA,NTILES)
REAL_B,INTENT(OUT) :: PTSKTI5 (NPROMA,NTILES)

INTEGER_M :: jj,jf,istep

istep=MSTEPTRAJR(kstep)

! Because in the first time step the physics is different
! we don't want values from that step (istep==1) to be used
! at any other time (kstep>0).
IF (istep==1 .AND. kstep>0) istep=2

jj=0

!       1.      UPPER AIR 3D FIELDS
  DO jf=1,NFLEVG
    jj=jj+1
    PTT95 (ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    PQT95 (ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    PUT95 (ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    PVT95 (ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    PTET5 (ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    PTEQ5 (ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    PTEU5 (ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    PTEV5 (ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NFLEVG
    jj=jj+1
    PVVEL5(ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NFLEVG+1
    jj=jj+1
    PEMTED5(ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NFLEVG+1
    jj=jj+1
    PTRSOL5(ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO

!       2.      SOIL 3D FIELDS
  DO jf=1,NCSS
    jj=jj+1
    PTSA95(ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NCSS
    jj=jj+1
    PWSA95(ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NCSS
    jj=jj+1
    PTIA95(ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO

!       3.     SURFACE 2D FIELDS
  jj=jj+1
  PSPT95(ksta:kend)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  jj=jj+1
  PSPT15(ksta:kend)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  jj=jj+1
  PSNS95(ksta:kend)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  jj=jj+1
  PWL95(ksta:kend)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  jj=jj+1
  PTL95(ksta:kend)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  jj=jj+1
  PNTOP5(ksta:kend)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  jj=jj+1
  PNBAS5(ksta:kend)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  jj=jj+1
  PACPR5(ksta:kend)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  jj=jj+1
  PGZ0M5(ksta:kend)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  jj=jj+1
  PLZ0H5(ksta:kend)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)

!       4.      SOIL 2D FIELDS (TILES)
  DO jf=1,NTILES
    jj=jj+1
    PUSTRTI5(ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NTILES
    jj=jj+1
    PVSTRTI5(ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NTILES
    jj=jj+1
    PAHFSTI5(ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NTILES
    jj=jj+1
    PEVAPTI5(ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO
  DO jf=1,NTILES
    jj=jj+1
    PTSKTI5 (ksta:kend,jf)=TRAJ_PHYS(ksta:kend,jj,kblk,istep)
  ENDDO

RETURN
END SUBROUTINE GET_TRAJ_PHYS

!-----------------------------------------------------------------------

END MODULE TRAJ_PHYSICS
