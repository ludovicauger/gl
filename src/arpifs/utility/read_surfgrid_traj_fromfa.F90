SUBROUTINE READ_SURFGRID_TRAJ_FROMFA(KSTEP,PTRAJ_SRFC)

!     ----------------------------------------------------------------------
!     Purpose.
!     --------
!       Read surface grid-point fields from ARPEGE files, one file per range.
!       The ARPEGE files contains the trajectory coming from
!       a "high resolution" run, transformed at the current
!       resolution by an ad-hoc procedure (for example FULL-POS).

!     * INPUT:
!       KSTEP:     step numbering for the trajectory

!     * OUTPUT:
!       PTRAJ_SRFC: buffer to store the trajectory

!     Author.
!     -------
!       K. Yessad, after routine READ_GRID_TRAJ of Yannick Tremolet *ECMWF*
!        and routine SUGRIDF.

!     Modifications.
!     --------------
!       Original  : August 2006
!     ----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : CNMEXP   ,NPRINTLEV
USE YOMLUN   , ONLY : NINMSH   ,NULTRAJHR,NULOUT
USE YOMDIM   , ONLY : NDGLG    ,NPROMA   ,NGPBLKS
USE TRAJ_DATA, ONLY : NGP5
!nyc USE YOMGEM   , ONLY : NGPTOT
USE YOMOP    , ONLY : CFNTRAJHR,CFNGSH

!     ----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTRAJ_SRFC(NPROMA,NGP5,NGPBLKS) 

!     ----------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDEB, IFIN, IFILE
!nyc INTEGER(KIND=JPIM) :: IBL, ICEND, JKGLO
INTEGER(KIND=JPIM) :: IULTRAJHR

LOGICAL :: LLFIRST

CHARACTER(LEN=16)  :: CLFNTRAJHR_SAVE
CHARACTER(LEN=4)   :: CLSTEP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ----------------------------------------------------------------------

#include "abor1.intfb.h"
#include "sugridadm.intfb.h"

!     ----------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('READ_SURFGRID_TRAJ_FROMFA',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    READ IN FIELDS FROM ARPEGE FILE AND SAVE IN PTRAJ_SRFC
!              ------------------------------------------------------

IF (KSTEP>0) THEN

  !        1.1   Read in fields from ARPEGE file.

  IDEB=1
  IFIN=NDGLG
  LLFIRST=.TRUE.

  ! * save CFNTRAJHR and NULTRAJHR
  CLFNTRAJHR_SAVE=CFNTRAJHR
  IF (KSTEP == 1) IULTRAJHR=NULTRAJHR

  ! * fill the surface buffers with the trajectory read on an ARPEGE file.
  !   This ARPEGE file is assumed to contain data at truncation NSMAX.
  !   The part of SUGRIDADM which is used is the same as for reading the
  !   initial files but the surface buffers filled should be not the ones
  !   containing the increments and probably only the prognostic surface
  !   fields have to be read here (adaptations of SUGRIDADM to read only
  !   the prognostic surface fields have to be coded later).

  IFILE=50
  IF (KSTEP>1) THEN
    WRITE(CLSTEP,'(I4.4)') KSTEP-1
    CFNTRAJHR='TRAJ'//CNMEXP(1:4)//CLSTEP//'    '
  ELSE
    ! * Trajectory file at initial instant should not be read,
    !   minimisation initial file must be read instead.
    !   This reading is necessary because SCAN2MDM gets trajectory
    !   information before calling GP_MODEL even at the first timestep.
    CFNTRAJHR=CFNGSH
    NULTRAJHR=NINMSH
  ENDIF

  IF (NPRINTLEV >= 2) THEN
    WRITE(NULOUT,'(A,A16)') ' READ_SURFGRID_TRAJ_FROMFA: read file ',CFNTRAJHR
  ENDIF

  IF (CFNTRAJHR == 'TRAJ'//CNMEXP(1:4)//'0000    ') THEN
    WRITE(NULOUT,'(A,A16,A)') ' File ',CFNTRAJHR,' should not be read!'
    CALL ABOR1(' READ_SURFGRID_TRAJ_FROMFA: ABOR1 nr 1a called ')
  ENDIF

  CALL SUGRIDADM(LLFIRST,IFILE,IDEB,IFIN)

  ! * Restore the initial content of CFNTRAJHR and NULTRAJHR
  CFNTRAJHR=CLFNTRAJHR_SAVE
  IF (KSTEP == 1) NULTRAJHR=IULTRAJHR

  !        1.2   Transfer useful surface fields from the surface buffers
  !              to PTRAJ_SRFC.

  ! k.y.: this memory transfer is not yet coded,
  !       help of team GMAP/PROC is necessary for this piece of code.
  !       To be done after CY32.

  WRITE(NULOUT,*) ' READ_SURFGRID_TRAJ_FROMFA: fills TRAJ_SRFC from surface buffers'
  WRITE(NULOUT,*) '  Memory transfer not yet coded, abort currently called.'
  CALL ABOR1(' READ_SURFGRID_TRAJ_FROMFA: ABOR1 nr 1b called ')

  !nyc DO JKGLO=1,NGPTOT,NPROMA
  !nyc   IBL=(JKGLO-1)/NPROMA+1
  !nyc   ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  !nyc   PTRAJ_SRFC(1:ICEND,???,IBL)=[??surf buffer??](JKGLO:JKGLO-1+ICEND,???)
  !nyc ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('READ_SURFGRID_TRAJ_FROMFA',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFGRID_TRAJ_FROMFA
