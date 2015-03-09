SUBROUTINE READ_SURFGRID_TRAJ(KSTEP,LDLASTRAJ,PTRAJ_BUF)

!     Purpose.
!     --------
!       Read surface trajectory from grib file

!     Author.
!     -------
!        F. Vana *ECMWF* (copying the original code from the old traj_surface_mod)


!     Modifications.
!     --------------
!        Original : 2013-10-09

!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK

USE YOMMODERR, ONLY : N_COUPLED_WINDOWS
USE YOMTRAJ  , ONLY : NSTEPTRAJ, MTYPE_SURF_TRAJ, NGP5
USE YOMLUN   , ONLY : NULOUT
USE YOMOPH   , ONLY : YROPH
USE YOMVAR   , ONLY : NUPTRA
USE YOMDIM   , ONLY : YRDIM

IMPLICIT NONE
!-----------------------------------------------------------------------

INTEGER(KIND=JPIM), INTENT(IN)    :: KSTEP
LOGICAL,            INTENT(IN)    :: LDLASTRAJ
REAL(KIND=JPRB)   , INTENT(INOUT) :: PTRAJ_BUF(YRDIM%NPROMA,NGP5,YRDIM%NGPBLKS)

!-----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "read_grid_traj.intfb.h"

!-----------------------------------------------------------------------

CHARACTER(LEN=23) :: CLFILE
INTEGER(KIND=JPIM) :: IDUM(1),isub,ipersub,istep
LOGICAL :: llnew,llclose
REAL(KIND=JPRB) :: zdummy(0,0,0,0)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFGRID_TRAJ',0,ZHOOK_HANDLE)
ASSOCIATE(NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, &
 & CFNTRAJHRSURF=>YROPH%CFNTRAJHRSURF)

llclose=LDLASTRAJ
IF (N_COUPLED_WINDOWS>0) THEN
  ipersub=(NSTEPTRAJ-1)/N_COUPLED_WINDOWS
  isub=N_COUPLED_WINDOWS-(kstep-1)/ipersub
  istep=MOD(kstep-1,ipersub)+1
  IF (kstep==NSTEPTRAJ) THEN
    isub=1
    istep=ipersub+1
  ENDIF
  llnew=(istep==1)
  IF (isub>1) llclose=(LDLASTRAJ.OR.(istep==ipersub))
  write(nulout,*)'READ_SURFGRID_TRAJ: N_COUPLED_WINDOWS, NSTEPTRAJ=',N_COUPLED_WINDOWS, NSTEPTRAJ
  write(nulout,*)'READ_SURFGRID_TRAJ: kstep,ipersub,isub,istep=',kstep,ipersub,isub,istep
  write(nulout,*)'READ_SURFGRID_TRAJ: llnew,llclose=',llnew,llclose
  IF (ipersub*N_COUPLED_WINDOWS/=NSTEPTRAJ-1) CALL ABOR1('READ_SURFGRID_TRAJ: Error ipersub')
  IF (isub<1 .OR. isub>N_COUPLED_WINDOWS) CALL ABOR1('READ_SURFGRID_TRAJ: Error isub')
  IF (istep<1 .OR. istep>ipersub+1) CALL ABOR1('READ_SURFGRID_TRAJ: Error istep')
  clfile='TRAJHRXX_YY/trajsurf000'
  write(clfile( 7: 8),'(I2.2)')nuptra
  write(clfile(10:11),'(I2.2)')isub
ELSE
  llnew=(kstep==1)               !!  Mats branch
  clfile='                       '
  CLFILE(1:20)=CFNTRAJHRSURF
  write(CLFILE( 7: 8),'(I2.2)')nuptra
  write(CLFILE(18:20),'(I3.3)')0   !!  Mats branch
!  write(CLFILE(18:20),'(I3.3)')kstep
ENDIF
write(nulout,*)'GREPTRAJ Reading surface trajectory from ',CLFILE
CALL READ_GRID_TRAJ(TRIM(CLFILE),IDUM,mtype_surf_traj,0,ngp5,zdummy,PTRAJ_BUF,llnew,LDCLOSE=LLCLOSE)

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('READ_SURFGRID_TRAJ',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFGRID_TRAJ
