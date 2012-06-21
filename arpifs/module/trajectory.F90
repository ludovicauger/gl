MODULE TRAJECTORY

!     Purpose.
!     --------
!       Manage trajectory for TL and AD runs in a unified way.

!     Author.
!     -------
!        Y. Tremolet *ECMWF*

!     Modifications.
!     --------------
!        Original : 2000-08-04
!        Modified : 02-05-06 C. Fischer - ltrajsave=false when deallocate
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0, ONLY: LIFSTRAJ, LSLAG, NSTART, NSTOP
USE YOPHNC, ONLY: LETRAJP
USE YOMNMIA,ONLY: NITNMI
USE YOMDYN, ONLY: TSTEP
USE YOMLUN, ONLY: NULOUT
USE YOMGRB, ONLY: NGRBSTL1, NGRBSTL2, NGRBSTL3, NGRBSTL4, &
 & NGRBSWL1, NGRBSWL2, NGRBSWL3, NGRBSWL4, &
 & NGRBSD, NGRBASN, NGRBRSN, NGRBTSN, NGRBSKT, NGRBSRC  
USE grib_header_def

USE TRAJ_DATA, ONLY: LTRAJSAVE, LTRAJSAVE_SLAG, LTRAJSAVE_PHYS, LTRAJSAVE_CST,&
 & LTRAJGP, LTRAJHR, TSTEP_TRAJ, NSMAX_TRAJ,&
 & NGP5, MTRAJSFC, NTRAJ_CST, MTRAJCST, LTRAJALLOC, MSTART,&
 & NSTEPTRAJ, MSTEPTRAJW, MSTEPTRAJR, &
 & mtype_surf_traj, traj_grib  
USE TRAJ_MAIN
USE TRAJ_SURFACE
USE TRAJ_PHYSICS
USE TRAJ_SEMILAG

IMPLICIT NONE

PRIVATE
PUBLIC LTRAJSAVE, LTRAJSAVE_SLAG, LTRAJSAVE_PHYS, LTRAJSAVE_CST, &
 & LTRAJGP, LTRAJHR, TSTEP_TRAJ, NSMAX_TRAJ, &
 & ALLOCATE_TRAJECTORY, DEALLOCATE_TRAJECTORY, &
 & READ_TRAJECTORY, &
 & STORE_TRAJ_MAIN, GET_TRAJ_SPEC, GET_TRAJ_GRID, &
 & STORE_TRAJ_SFC, STORE_TRAJ_CST, GET_TRAJ_SFC, &
 & STORE_TRAJ_PHYS, GET_TRAJ_PHYS, &
 & STORE_TRAJ_SLAG, GET_TRAJ_SLAG, &
 & NGP5, MTRAJSFC, NTRAJ_CST, MTRAJCST  

#include "abor1.intfb.h"

!-----------------------------------------------------------------------
CONTAINS
!-----------------------------------------------------------------------

SUBROUTINE ALLOCATE_TRAJECTORY

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('TRAJECTORY:ALLOCATE_TRAJECTORY',0,ZHOOK_HANDLE)
IF (LTRAJALLOC) THEN
  CALL ABOR1('Trajectory already allocated')
ELSE
! Initialize controls for the trajectory
! --------------------------------------
  CALL INIT_TRAJECTORY

  LTRAJSAVE=.true.

  IF (LIFSTRAJ) THEN
    LTRAJSAVE_CST =.false.
    LTRAJSAVE_SLAG=.false.
    LTRAJSAVE_PHYS=.false.
  ELSE
    LTRAJSAVE_CST =.true.
    LTRAJSAVE_SLAG=LSLAG
    LTRAJSAVE_PHYS=LETRAJP
  ENDIF

! Allocate trajectory
! -------------------
  CALL ALLOCATE_TRAJ_MAIN
  CALL ALLOCATE_TRAJ_SFC
  IF (LTRAJSAVE_SLAG) CALL ALLOCATE_TRAJ_SLAG
  IF (LTRAJSAVE_PHYS) CALL ALLOCATE_TRAJ_PHYS

  LTRAJALLOC=.true.
ENDIF

IF (LHOOK) CALL DR_HOOK('TRAJECTORY:ALLOCATE_TRAJECTORY',1,ZHOOK_HANDLE)
END SUBROUTINE ALLOCATE_TRAJECTORY

!-----------------------------------------------------------------------

SUBROUTINE DEALLOCATE_TRAJECTORY

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('TRAJECTORY:DEALLOCATE_TRAJECTORY',0,ZHOOK_HANDLE)
CALL DEALLOCATE_TRAJ_MAIN
CALL DEALLOCATE_TRAJ_SFC
CALL DEALLOCATE_TRAJ_PHYS
CALL DEALLOCATE_TRAJ_SLAG
IF (ALLOCATED(MSTEPTRAJW)) DEALLOCATE(MSTEPTRAJW)
IF (ALLOCATED(MSTEPTRAJR)) DEALLOCATE(MSTEPTRAJR)
LTRAJALLOC=.false.

LTRAJSAVE = .FALSE.

IF (LHOOK) CALL DR_HOOK('TRAJECTORY:DEALLOCATE_TRAJECTORY',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLOCATE_TRAJECTORY

!-----------------------------------------------------------------------

SUBROUTINE READ_TRAJECTORY(kstep,LD_LASTRAJ)

INTEGER(KIND=JPIM), INTENT(IN) :: kstep
LOGICAL, INTENT(IN) :: LD_LASTRAJ
INTEGER(KIND=JPIM) :: istep
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TRAJECTORY:READ_TRAJECTORY',0,ZHOOK_HANDLE)
istep=MSTEPTRAJW(kstep)

IF (istep>0) THEN
  CALL read_traj_main(istep,LD_LASTRAJ)
  CALL read_traj_sfc(istep)
ENDIF

IF (LHOOK) CALL DR_HOOK('TRAJECTORY:READ_TRAJECTORY',1,ZHOOK_HANDLE)
END SUBROUTINE READ_TRAJECTORY

!-----------------------------------------------------------------------

SUBROUTINE INIT_TRAJECTORY

INTEGER(KIND=JPIM) :: itsteplr,itstephr,itime,i
CHARACTER(LEN=9) :: CL_CFILE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! Initialize controls for the trajectory
! --------------------------------------

IF (LHOOK) CALL DR_HOOK('TRAJECTORY:INIT_TRAJECTORY',0,ZHOOK_HANDLE)
ALLOCATE(MSTEPTRAJW(nstart-nitnmi:nstop))
ALLOCATE(MSTEPTRAJR(nstart-nitnmi:nstop))

itstephr=nint(tstep)
itsteplr=nint(tstep_traj)
nsteptraj=0
DO i=nstart-nitnmi,nstart-1
  nsteptraj=nsteptraj+1
  MSTEPTRAJW(i)=nsteptraj
  MSTEPTRAJR(i)=nsteptraj
ENDDO
DO i=nstart,nstop
  itime=(i-nstart)*itstephr
  IF (mod(itime,MAX(itsteplr,1))==0) THEN
    nsteptraj=nsteptraj+1
    MSTEPTRAJW(i)=nsteptraj
  ELSE
    MSTEPTRAJW(i)=-1
  ENDIF
  MSTEPTRAJR(i)=nsteptraj
ENDDO
MSTART=MSTEPTRAJW(nstart)

write(NULOUT,*)'GREPTRAJ: NSTEPTRAJ=',NSTEPTRAJ
DO i=nstart-nitnmi,nstop
  write(NULOUT,*)'GREPTRAJ: MSTEPTRAJ(',i,')=',MSTEPTRAJW(i),MSTEPTRAJR(i)
ENDDO
write(NULOUT,*)'GREPTRAJ: MSTART=',MSTART

! Initialize GRIB parameters
! --------------------------
IF (ltrajhr) THEN
  CALL allocate_grib_header(traj_grib)

!   Header for grid point fields
!   ----------------------------
!   It would be better to use INQGRIB... YT
  CL_CFILE='lowres_gg'
  CALL init_grib_header(CL_CFILE,.true.,traj_grib)

  ALLOCATE(mtype_surf_traj(14))
  mtype_surf_traj( 1)=NGRBSTL1 ! for MTSLNU5 (Surface temperature level 1)
  mtype_surf_traj( 2)=NGRBSTL2
  mtype_surf_traj( 3)=NGRBSTL3
  mtype_surf_traj( 4)=NGRBSTL4
  mtype_surf_traj( 5)=NGRBSWL1 ! for MQLINU5 (Volumetric soil water layer 1)
  mtype_surf_traj( 6)=NGRBSWL2
  mtype_surf_traj( 7)=NGRBSWL3
  mtype_surf_traj( 8)=NGRBSWL4
  mtype_surf_traj( 9)=NGRBSD   ! for MFSNNU5 (Snow depth)
  mtype_surf_traj(10)=NGRBASN  ! for MASNU5  (Snow albedo)
  mtype_surf_traj(11)=NGRBRSN  ! for MRSNU5  (Snow density)
  mtype_surf_traj(12)=NGRBTSN  ! for MTSNU5  (Temperature of snow layer)
  mtype_surf_traj(13)=NGRBSKT  ! for MTRENU5 (Skin temperature)
  mtype_surf_traj(14)=NGRBSRC  ! for MWRENU5 (Skin reservoir content)
ENDIF

IF (LHOOK) CALL DR_HOOK('TRAJECTORY:INIT_TRAJECTORY',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_TRAJECTORY

!-----------------------------------------------------------------------

END MODULE TRAJECTORY
