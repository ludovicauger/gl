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
USE YOMDPHY  , ONLY : NGPP     ,NVSF     ,NVCLIP   ,&
 & NVCLIV   ,NVCLIX   ,NVO3ABC  ,NVCLIA
USE TRAJ_DATA, ONLY : NGP5
USE YOMGEM   , ONLY : NGPTOT
USE YOMOP    , ONLY : CFNTRAJHR,CFNGSH

!     ----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTRAJ_SRFC(NPROMA,NGP5,NGPBLKS) 

!     ----------------------------------------------------------------------

REAL(KIND=JPRB) :: ZFIELD(NGPTOT,NGPP+NVSF+NVCLIP+NVCLIV+NVCLIX+NVO3ABC+NVCLIA)

INTEGER(KIND=JPIM) :: IDEB, IFIELDS, IFIN, IGLN, IGLS, IFILE, JFLD, JROF
INTEGER(KIND=JPIM) :: IBL, ICEND, JKGLO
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

!     ----------------------------------------------------------------------

!*       1.    PRELIMINARY TESTS AND CALCULATIONS.
!              -----------------------------------

IF (KSTEP>0) THEN

  IFIELDS=NGPP+NVSF+NVCLIP+NVCLIV+NVCLIX+NVO3ABC+NVCLIA

  !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JFLD,JROF)
  DO JROF=1,NGPTOT
    DO JFLD=1,IFIELDS
      ZFIELD(JROF,JFLD)=0.0_JPRB
    ENDDO
  ENDDO
  !$OMP END PARALLEL DO

  IGLN=1
  IGLS=NDGLG

ENDIF

!     ------------------------------------------------------------------

!*       2.    READ IN FIELDS FROM ARPEGE FILE AND SAVE IN PTRAJ_SRFC
!              ------------------------------------------------------

IF (KSTEP>0) THEN

  !        2.1   Read in fields from ARPEGE file.

  IDEB=IGLN
  IFIN=IGLS
  LLFIRST=.TRUE.

  ! * save CFNTRAJHR and NULTRAJHR
  CLFNTRAJHR_SAVE=CFNTRAJHR
  IF (KSTEP == 1) IULTRAJHR=NULTRAJHR

  ! * fill ZFIELD with the trajectory read on an ARPEGE file.
  !   This ARPEGE file is assumed to contain data at truncation NSMAX.
  !   The part of SUGRIDADM which is used is the same as for reading the
  !   initial files.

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
    CALL ABOR1(' READ_SURFGRID_TRAJ_FROMFA: ABOR1 nr 2a called ')
  ENDIF

  CALL SUGRIDADM(LLFIRST,IFILE,IDEB,IFIN,IFIELDS,ZFIELD)

  ! * Restore the initial content of CFNTRAJHR and NULTRAJHR
  CFNTRAJHR=CLFNTRAJHR_SAVE
  IF (KSTEP == 1) NULTRAJHR=IULTRAJHR

  !        2.2   Transfer useful surface fields from ZFIELD to PTRAJ_SRFC.

  ! k.y.: this memory transfer is surely wrong for the following reasons:
  ! - only a subset of surface fields (the time evolving surface fields,
  !   like surface reservoir temperature and moisture content,
  !   deep reservoir temperature and moisture content) must be transferred
  !   from ZFIELD towards PTRAJ_SRFC.
  ! - dimension NGP5 does not match dimension IFIELDS.
  ! - order of storing the time evolving surface fields is a priori
  !   not the same one in ZFIELD and in PTRAJ_SRFC.
  ! This memory transfer must be later correctly rewritten by someone of
  !  GMAP/PROC which knows the data structure of the surface fields in the
  !  different buffers GPPBUF, TRAJ_SRFC, ZFIELD (and preferently once the
  !  Mats rewritings about surface will be done). PTRAJ_SRFC probably needs
  !  to use the PTRGP5 pointers and the content of the array MTRAJSFC.
  !  Maybe it is necessary to use GPPBUF as intermediate array.
  !  Calculation of NGP5 (in SUGPPRP) will need
  !  to be checked for METEO-FRANCE purpose.
  ! Additionally, GMAP/PROC must also check part 2 od SCAN2MDM and especially
  !  the piece of code under LTRAJHR_SURF using the M...NU5 pointers of PTRGP5
  !  to see if it is properly coded for MF applications.
  ! For the time being this part is considered as uncomplete and an abort is
  !  called.

  WRITE(NULOUT,*) ' READ_SURFGRID_TRAJ_FROMFA: fills TRAJ_SRFC from ZFIELD'
  WRITE(NULOUT,*) '  It is not garanteed for the time being that the fields'
  WRITE(NULOUT,*) '  are stored in the proper order in TRAJ_SRFC.'
  WRITE(NULOUT,*) '  Part 2.2 to be fixed later, abort currently called.'
  CALL ABOR1(' READ_SURFGRID_TRAJ_FROMFA: ABOR1 nr 2b called ')

  DO JKGLO=1,NGPTOT,NPROMA
    IBL=(JKGLO-1)/NPROMA+1
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    PTRAJ_SRFC(1:ICEND,1:NGP5,IBL)=ZFIELD(JKGLO:JKGLO-1+ICEND,1:NGP5)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('READ_SURFGRID_TRAJ_FROMFA',1,ZHOOK_HANDLE)
END SUBROUTINE READ_SURFGRID_TRAJ_FROMFA
