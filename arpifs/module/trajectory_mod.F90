MODULE TRAJECTORY_MOD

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
!        Modified : 03-12-19 C. Temperton - case LSLAG=.F. but LSPRT=.T.
!        Y.Tremolet    18-Mar-2004 Add lprttraj option for diagnostics
!        L.Isaksen: 2004-11-11 Upperair grid point trajectory option added
!        G. Desroziers and K. Yessad (sept 2005):
!         - split option LTRAJHR into LTRAJHR_ALTI and LTRAJHR_SURF.
!         - adapt option LTRAJHR to METEO-FRANCE configurations.
!        M.Hamrud      01-Jul-2006  Revised surface fields
!        F. Vana  28-Nov-2013 : Redesigned trajectory handling
!     ------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK,  ONLY : LHOOK, DR_HOOK
USE YOMCT0,   ONLY : LIFSTRAJ, LIFSMIN, LSLAG, LSPRT, NSTART, NSTOP, &
 & LARPEGEF_TRAJHR, LARPEGEF_TRAJBG, LECMWF
USE YOPHNC,   ONLY : LETRAJP
USE YOMSIMPHL, ONLY: YRSIMPHL
USE YOMDIM,   ONLY : YRDIM
USE YOMDYN,   ONLY : YRDYN
USE YOMVAR,   ONLY : MUPTRA, NUPTRA
USE YOMLUN,   ONLY : NULOUT
USE YOM_YGFL, ONLY : YGFL
USE SURFACE_FIELDS_MIX, ONLY : NSTRAJGRIB
USE YOMGRIB,  ONLY : NGRBLNSP  
USE IOSTREAM_MIX, ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST,  &
 & CLOSE_IOSTREAM, TYPE_IOSTREAM , TYPE_IOREQUEST, IO_INQUIRE, &
 & CLOSE_IOREQUEST
USE YOMTRAJ,  ONLY : LTRAJSAVE, LTRAJSLAG, LTRAJPHYS, LTRAJCST,&
 & LTRAJGP, LTRAJHR, LREADGPTRAJ, TSTEP_TRAJ, NSMAX_TRAJ,&
 & NSMAX_BACKGR00, NSMAX_BACKGR01, NSMAX_BACKGR02, NSMAX_BACKGR03, &
 & LTRAJHR_ALTI,LTRAJHR_SURF,TRAJ_BUF, &
 & NGP5, NTRAJ_CST, LTRAJALLOC, MSTART,&
 & NSTEPTRAJ, MSTEPTRAJW, MSTEPTRAJR, LPRTTRAJ, LTRAJRESET, &
 & MTYPE_SURF_TRAJ, MTRAJ_GRIB, MTYPE_MAIN3_TRAJ, MTYPE_MAIN2_TRAJ, &
 & MAIN_GRIB, MBACKGR_GRIB, TRAJEC
USE TRAJ_MAIN_MOD
USE TRAJ_SURFACE_MOD
USE TRAJ_PHYSICS_MOD
USE TRAJ_SEMILAG_MOD

IMPLICIT NONE

PRIVATE
PUBLIC LTRAJSAVE, LTRAJSLAG, LTRAJPHYS, LTRAJCST, &
 & LTRAJGP, LTRAJHR, LREADGPTRAJ, TSTEP_TRAJ, NSMAX_TRAJ, &
 & LTRAJHR_ALTI,LTRAJHR_SURF, &
 & NSMAX_BACKGR00, NSMAX_BACKGR01, NSMAX_BACKGR02, NSMAX_BACKGR03, &
 & ALLOCATE_TRAJECTORY, DEALLOCATE_TRAJECTORY, &
 & READ_TRAJECTORY, &
 & STORE_MAIN_TRAJ, GET_TRAJ_SPEC, GET_TRAJ_GRID, &
 & NGP5, NTRAJ_CST, LPRTTRAJ, LTRAJRESET

#include "abor1.intfb.h"
#include "read_surfgrid_traj.intfb.h"
#include "read_surfgrid_traj_fromfa.intfb.h"

!-----------------------------------------------------------------------
CONTAINS
!-----------------------------------------------------------------------

SUBROUTINE ALLOCATE_TRAJECTORY

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TRAJECTORY_MOD:ALLOCATE_TRAJECTORY',0,ZHOOK_HANDLE)
ASSOCIATE(YCOMP=>YGFL%YCOMP, &
 & LTRAJPS=>YRSIMPHL%LTRAJPS)

IF (LTRAJALLOC) THEN
  IF (LECMWF) THEN
    ! ky: not sure that a test on LECMWF is allowed here.
    !     This ABOR1 should not be called for METEO-FRANCE configurations.
    CALL ABOR1('Trajectory already allocated')
  ELSE
    WRITE(NULOUT,*) ' Warning in routine TRAJECTORY_MOD:ALLOCATE_TRAJECTORY: '
    WRITE(NULOUT,*) '  Trajectory already allocated, execution continuing'
  ENDIF
ELSE
! Initialize controls for the trajectory
! --------------------------------------
  CALL INIT_TRAJECTORY

  LTRAJSAVE=.true.

  IF (LIFSTRAJ) THEN
    LTRAJCST =.false.
    LTRAJSLAG=.false.
    LTRAJPHYS=.false.
  ELSE
    LTRAJCST =.true.
    LTRAJSLAG=LSLAG.OR.LSPRT
    IF (LECMWF) THEN
       LTRAJPHYS=LETRAJP
    ELSE
       LTRAJPHYS=LTRAJPS
    ENDIF
  ENDIF

! Allocate trajectory
! -------------------
  ALLOCATE (TRAJEC(0:NSTOP))
  TRAJEC(0:NSTOP)%LEGBRAD_RESH =.FALSE.  ! default value
  CALL ALLOCATE_TRAJ_MAIN
  CALL ALLOCATE_TRAJ_SFC
  IF (LTRAJSLAG) CALL ALLOCATE_TRAJ_SLAG
  IF (LTRAJPHYS) CALL ALLOCATE_TRAJ_PHYS

  LTRAJALLOC=.true.
  IF (LPRTTRAJ) WRITE(NULOUT,*)'GREPTRAJ Trajectory storage allocated'
  WRITE(NULOUT,9)'TRAJEC ',SIZE(TRAJEC),SHAPE(TRAJEC)
  9 FORMAT(1X,'GREPTRAJ ARRAY ',A14,' ALLOCATED ',8I8)
ENDIF

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRAJECTORY_MOD:ALLOCATE_TRAJECTORY',1,ZHOOK_HANDLE)
END SUBROUTINE ALLOCATE_TRAJECTORY

!-----------------------------------------------------------------------

SUBROUTINE DEALLOCATE_TRAJECTORY

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('TRAJECTORY_MOD:DEALLOCATE_TRAJECTORY',0,ZHOOK_HANDLE)
ASSOCIATE(YCOMP=>YGFL%YCOMP, &
 & LTRAJPS=>YRSIMPHL%LTRAJPS)
CALL DEALLOCATE_TRAJ_MAIN
CALL DEALLOCATE_TRAJ_SFC
CALL DEALLOCATE_TRAJ_PHYS
CALL DEALLOCATE_TRAJ_SLAG
DEALLOCATE(TRAJEC)
IF (ALLOCATED(MSTEPTRAJW)) DEALLOCATE(MSTEPTRAJW)
IF (ALLOCATED(MSTEPTRAJR)) DEALLOCATE(MSTEPTRAJR)
IF (ALLOCATED(MTYPE_SURF_TRAJ)) DEALLOCATE(MTYPE_SURF_TRAJ)
IF (ALLOCATED(MTYPE_MAIN3_TRAJ)) DEALLOCATE(MTYPE_MAIN3_TRAJ)
IF (ALLOCATED(MTYPE_MAIN2_TRAJ)) DEALLOCATE(MTYPE_MAIN2_TRAJ)
LTRAJALLOC=.FALSE.

LTRAJSAVE = .FALSE.
IF (LPRTTRAJ) WRITE(NULOUT,*)'GREPTRAJ Trajectory storage deallocated'

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRAJECTORY_MOD:DEALLOCATE_TRAJECTORY',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLOCATE_TRAJECTORY

!-----------------------------------------------------------------------

SUBROUTINE READ_TRAJECTORY(kstep,LD_LASTRAJ,LDREADGPTRAJ,LDBACKGR)

INTEGER(KIND=JPIM), INTENT(IN) :: kstep
LOGICAL, INTENT(IN) :: LD_LASTRAJ,LDREADGPTRAJ
LOGICAL, OPTIONAL,INTENT(IN) :: LDBACKGR

INTEGER(KIND=JPIM) :: istep, J1
LOGICAL :: LLBACKGR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TRAJECTORY_MOD:READ_TRAJECTORY',0,ZHOOK_HANDLE)
ASSOCIATE(YCOMP=>YGFL%YCOMP, &
 & LTRAJPS=>YRSIMPHL%LTRAJPS)

LLBACKGR = .FALSE.
IF(PRESENT(LDBACKGR)) LLBACKGR=LDBACKGR
istep=MSTEPTRAJW(kstep)

IF (istep>0) THEN
  ! LDREADGPTRAJ=.T.:  Read both upperair q (and O3) plus surface grid point fields 
  ! LDREADGPTRAJ=.F.:  Only read surface grid point fields 

  IF (.NOT.LLBACKGR.AND.LTRAJHR_SURF) THEN
    ALLOCATE(TRAJ_BUF(YRDIM%NPROMA,NGP5,YRDIM%NGPBLKS))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J1)
    DO J1=1,YRDIM%NGPBLKS
      TRAJ_BUF(:,:,J1)=0.0
    ENDDO
!$OMP END PARALLEL DO
    IF (LARPEGEF_TRAJHR) THEN
      write(nulout,*)'GREPTRAJ Reading surface trajectory from ARPEGE file'
      CALL READ_SURFGRID_TRAJ_FROMFA(ISTEP,TRAJ_BUF)
    ELSE
      ! Reading from grib
      CALL READ_SURFGRID_TRAJ(ISTEP,LD_LASTRAJ,TRAJ_BUF)
    ENDIF
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J1)
    DO J1=1,YRDIM%NGPBLKS
      TRAJEC(kstep)%SRFC(J1)%MIX_SRFC(1:YRDIM%NPROMA,1:NGP5)=TRAJ_BUF(1:YRDIM%NPROMA,1:NGP5,J1)
    ENDDO
!$OMP END PARALLEL DO
    DEALLOCATE(TRAJ_BUF)
  ENDIF

! Read main trajectory either in grid point space or spectral space
! Read the background state for the initial time step (kstep=1),
! except for the first minimization

  IF (LTRAJHR_ALTI) THEN
    IF (LDREADGPTRAJ) THEN
      CALL read_traj_grid(istep,LD_LASTRAJ,LDBACKGR=LLBACKGR)
    ENDIF
    CALL read_traj_spec(istep,LD_LASTRAJ,LDBACKGR=LLBACKGR)
  ENDIF
ENDIF
IF (LPRTTRAJ) WRITE(NULOUT,*)'GREPTRAJ READ_TRAJECTORY: istep=', &
 & istep,LD_LASTRAJ,LLBACKGR

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRAJECTORY_MOD:READ_TRAJECTORY',1,ZHOOK_HANDLE)
END SUBROUTINE READ_TRAJECTORY

!-----------------------------------------------------------------------

SUBROUTINE INIT_TRAJECTORY

INTEGER(KIND=JPIM) :: itsteplr,itstephr,itime,i,jupdate,ifirst,ilast
INTEGER(KIND=JPIM) :: JGFL, IFLDS3D
CHARACTER(LEN=9) :: CL_CFILE
CHARACTER(LEN=11) :: clupd_file
CHARACTER(LEN=2) :: clupdate
TYPE(TYPE_IOSTREAM) :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

! Initialize controls for the trajectory
! --------------------------------------

IF (LHOOK) CALL DR_HOOK('TRAJECTORY_MOD:INIT_TRAJECTORY',0,ZHOOK_HANDLE)
ASSOCIATE(YCOMP=>YGFL%YCOMP, &
 & LTRAJPS=>YRSIMPHL%LTRAJPS)
ALLOCATE(MSTEPTRAJW(nstart:nstop))
ALLOCATE(MSTEPTRAJR(nstart:nstop))

itstephr=nint(yrdyn%tstep)
itsteplr=nint(tstep_traj)
nsteptraj=0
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

write(NULOUT,*)'GREPTRAJ: MSTART=',MSTART

! Initialize GRIB parameters
! --------------------------
IF (LTRAJHR) THEN

  IF (LTRAJHR_SURF.AND.(.NOT.LARPEGEF_TRAJHR)) THEN


    !   Headers for grid point fields
    !   ----------------------------
    CL_CFILE='lowres_gg'
    CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CL_CFILE),CDMODE='r',KIOPROCS=(/-1/))
    CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,&
     & LDINTONLY=.TRUE.,KCHUNKSIZE=1,LDISTRIBUTE=.FALSE.)
    CALL IO_INQUIRE(YL_IOSTREAM,YL_IOREQUEST,KGRIB_HANDLE=mtraj_grib)
    CALL CLOSE_IOREQUEST(YL_IOREQUEST)
    CALL CLOSE_IOSTREAM(YL_IOSTREAM)

    ALLOCATE(mtype_surf_traj(NGP5))
    mtype_surf_traj(:) = NSTRAJGRIB(1:NGP5)
  ENDIF

! BEN - LTRAJHR_ALTI=.true. by default when LECMWF=.true.
  IF (LTRAJHR_ALTI) THEN

    IF (.NOT.LARPEGEF_TRAJHR) THEN
      CL_CFILE='main_gg'
      CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CL_CFILE),CDMODE='r',KIOPROCS=(/-1/))
      CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,&
       & LDINTONLY=.TRUE.,KCHUNKSIZE=1,LDISTRIBUTE=.FALSE.)
      CALL IO_INQUIRE(YL_IOSTREAM,YL_IOREQUEST,KGRIB_HANDLE=main_grib)
      CALL CLOSE_IOREQUEST(YL_IOREQUEST)
      CALL CLOSE_IOSTREAM(YL_IOSTREAM)
    ENDIF

    !==================================================================
    ! ky: has this part to go under LTRAJHR_ALTI?
    IF (((LIFSTRAJ .AND. NUPTRA==0) .OR. LIFSMIN).AND.(.NOT.LARPEGEF_TRAJBG)) THEN
      ! The background state is required at all resolutions used from 
      ! nuptra=0 to nuptra=muptra-1. 
      ! This is controlled by the file links in the script ifstraj.

      IF (LIFSTRAJ) THEN
        ifirst=0
        ilast=MUPTRA-1
      ELSE
        ifirst=nuptra
        ilast=nuptra
      ENDIF
      ALLOCATE(mbackgr_grib(ifirst:ilast))
      do jupdate=ifirst,ilast
        write(clupdate,'(I2.2)')jupdate
        clupd_file='backgr_gg'//clupdate
        CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(clupd_file),CDMODE='r',KIOPROCS=(/-1/))
        CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,&
         & LDINTONLY=.TRUE.,KCHUNKSIZE=1,LDISTRIBUTE=.FALSE.)
        CALL IO_INQUIRE(YL_IOSTREAM,YL_IOREQUEST,KGRIB_HANDLE=mbackgr_grib(jupdate))
        CALL CLOSE_IOREQUEST(YL_IOREQUEST)
        CALL CLOSE_IOSTREAM(YL_IOSTREAM)
      enddo
    ENDIF
    !==================================================================

    IF (.NOT.LARPEGEF_TRAJHR) THEN

      ALLOCATE(mtype_main2_traj(1)) 
      mtype_main2_traj(1)=NGRBLNSP  

      IFLDS3D=0
      DO JGFL=1,YGFL%NUMFLDS
        IF ( YCOMP(JGFL)%LTRAJIO ) THEN
          IFLDS3D=IFLDS3D+1
        ENDIF
      ENDDO

      WRITE(NULOUT,*) 'TRAJECTORY: NUMBER OF GRIB CODES', IFLDS3D
      ALLOCATE(mtype_main3_traj(IFLDS3D))

      IFLDS3D=0
      DO JGFL=1,YGFL%NUMFLDS
        IF ( YCOMP(JGFL)%LTRAJIO ) THEN
          IFLDS3D= IFLDS3D+1
          mtype_main3_traj(IFLDS3D) = YCOMP(JGFL)%IGRBCODE
          WRITE(NULOUT,*) 'TRAJECTORY: GRIB CODES', mtype_main3_traj(IFLDS3D)
        ENDIF
      ENDDO

    ENDIF

  ENDIF 
ENDIF
IF (LPRTTRAJ) WRITE(NULOUT,*)'GREPTRAJ End INIT_TRAJECTORY'

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('TRAJECTORY_MOD:INIT_TRAJECTORY',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_TRAJECTORY

!-----------------------------------------------------------------------

END MODULE TRAJECTORY_MOD
