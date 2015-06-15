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
INTEGER(KIND=JPIM) :: IDUM(1),ISUB,IPERSUB,ISTEP
LOGICAL :: LLNEW,LLCLOSE
REAL(KIND=JPRB) :: ZDUMMY(0,0,0,0)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READ_SURFGRID_TRAJ',0,ZHOOK_HANDLE)
ASSOCIATE(NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, &
 & CFNTRAJHRSURF=>YROPH%CFNTRAJHRSURF)

LLCLOSE=LDLASTRAJ
IF (N_COUPLED_WINDOWS>0) THEN
  IPERSUB=(NSTEPTRAJ-1)/N_COUPLED_WINDOWS
  ISUB=N_COUPLED_WINDOWS-(KSTEP-1)/IPERSUB
  ISTEP=MOD(KSTEP-1,IPERSUB)+1
  IF (KSTEP==NSTEPTRAJ) THEN
    ISUB=1
    ISTEP=IPERSUB+1
  ENDIF
  LLNEW=(ISTEP==1)
  IF (ISUB>1) LLCLOSE=(LDLASTRAJ.OR.(ISTEP==IPERSUB))
  WRITE(NULOUT,*)'READ_SURFGRID_TRAJ: N_COUPLED_WINDOWS, NSTEPTRAJ=',N_COUPLED_WINDOWS, NSTEPTRAJ
  WRITE(NULOUT,*)'READ_SURFGRID_TRAJ: kstep,ipersub,isub,istep=',KSTEP,IPERSUB,ISUB,ISTEP
  WRITE(NULOUT,*)'READ_SURFGRID_TRAJ: llnew,llclose=',LLNEW,LLCLOSE
  IF (IPERSUB*N_COUPLED_WINDOWS/=NSTEPTRAJ-1) CALL ABOR1('READ_SURFGRID_TRAJ: Error ipersub')
  IF (ISUB<1 .OR. ISUB>N_COUPLED_WINDOWS) CALL ABOR1('READ_SURFGRID_TRAJ: Error isub')
  IF (ISTEP<1 .OR. ISTEP>IPERSUB+1) CALL ABOR1('READ_SURFGRID_TRAJ: Error istep')
  CLFILE='TRAJHRXX_YY/trajsurf000'
  WRITE(CLFILE( 7: 8),'(I2.2)')NUPTRA
  WRITE(CLFILE(10:11),'(I2.2)')ISUB
ELSE
  LLNEW=(KSTEP==1)               !!  Mats branch
  CLFILE='                       '
  CLFILE(1:20)=CFNTRAJHRSURF
  WRITE(CLFILE( 7: 8),'(I2.2)')NUPTRA
  WRITE(CLFILE(18:20),'(I3.3)')0   !!  Mats branch
!  write(CLFILE(18:20),'(I3.3)')kstep
ENDIF
WRITE(NULOUT,*)'GREPTRAJ Reading surface trajectory from ',CLFILE
CALL READ_GRID_TRAJ(TRIM(CLFILE),IDUM,MTYPE_SURF_TRAJ,0,NGP5,ZDUMMY,PTRAJ_BUF,LLNEW,LDCLOSE=LLCLOSE)

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('READ_SURFGRID_TRAJ',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFGRID_TRAJ
