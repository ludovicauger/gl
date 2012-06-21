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
!        Modified : 03-12-19 C. Temperton - case LSLAG=.F. but LSPRT=.T.
!        Y.Tremolet    18-Mar-2004 Add lprttraj option for diagnostics
!        L.Isaksen: 2004-11-11 Upperair grid point trajectory option added
!        G. Desroziers and K. Yessad (sept 2005):
!         - split option LTRAJHR into LTRAJHR_ALTI and LTRAJHR_SURF.
!         - adapt option LTRAJHR to METEO-FRANCE configurations.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0, ONLY: LIFSTRAJ, LIFSMIN, LSLAG, LSPRT, NSTART, NSTOP, &
 & LARPEGEF_TRAJHR,LARPEGEF_TRAJBG
USE YOMCT0B,ONLY: LECMWF
USE YOPHNC, ONLY: LETRAJP
USE YOMNMIA,ONLY: NITNMI
USE YOMDYN, ONLY: TSTEP
USE YOMVAR, ONLY: MUPTRA, NUPTRA
USE YOMLUN, ONLY: NULOUT
USE YOMGRB, ONLY: NGRBSTL1, NGRBSTL2, NGRBSTL3, NGRBSTL4, &
 & NGRBSWL1, NGRBSWL2, NGRBSWL3, NGRBSWL4, &
 & NGRBSD, NGRBASN, NGRBRSN, NGRBTSN, NGRBSKT, NGRBSRC, &
 & NGRBQ, NGRBO3, NGRBLNSP  
USE grib_header_def

USE TRAJ_DATA, ONLY: LTRAJSAVE, LTRAJSLAG, LTRAJPHYS, LTRAJCST,&
 & LTRAJGP, LTRAJHR, LREADGPTRAJ, TSTEP_TRAJ, NSMAX_TRAJ,&
 & NSMAX_BACKGR00, NSMAX_BACKGR01, NSMAX_BACKGR02, NSMAX_BACKGR03, &
 & LTRAJHR_ALTI,LTRAJHR_SURF, &
 & NGP5, MTRAJSFC, NTRAJ_CST, MTRAJCST, LTRAJALLOC, MSTART,&
 & NSTEPTRAJ, MSTEPTRAJW, MSTEPTRAJR, LPRTTRAJ, LTRAJRESET, &
 & mtype_surf_traj, traj_grib, mtype_main3_traj, mtype_main2_traj, &
 & main_grib, backgr_grib
USE TRAJ_MAIN
USE TRAJ_SURFACE
USE TRAJ_PHYSICS
USE TRAJ_SEMILAG

IMPLICIT NONE

PRIVATE
PUBLIC LTRAJSAVE, LTRAJSLAG, LTRAJPHYS, LTRAJCST, &
 & LTRAJGP, LTRAJHR, LREADGPTRAJ, TSTEP_TRAJ, NSMAX_TRAJ, &
 & LTRAJHR_ALTI,LTRAJHR_SURF, &
 & NSMAX_BACKGR00, NSMAX_BACKGR01, NSMAX_BACKGR02, NSMAX_BACKGR03, &
 & ALLOCATE_TRAJECTORY, DEALLOCATE_TRAJECTORY, &
 & READ_TRAJECTORY, &
 & STORE_TRAJ_MAIN, GET_TRAJ_SPEC, GET_TRAJ_GRID, &
 & STORE_TRAJ_SFC, STORE_TRAJ_CST, GET_TRAJ_SFC, &
 & STORE_TRAJ_PHYS, GET_TRAJ_PHYS, &
 & STORE_TRAJ_SLAG, GET_TRAJ_SLAG, &
 & NGP5, MTRAJSFC, NTRAJ_CST, MTRAJCST, LPRTTRAJ, LTRAJRESET

#include "abor1.intfb.h"

!-----------------------------------------------------------------------
CONTAINS
!-----------------------------------------------------------------------

SUBROUTINE ALLOCATE_TRAJECTORY

REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('TRAJECTORY:ALLOCATE_TRAJECTORY',0,ZHOOK_HANDLE)
IF (LTRAJALLOC) THEN
  IF (LECMWF) THEN
    ! ky: not sure that a test on LECMWF is allowed here.
    !     This ABOR1 should not be called for METEO-FRANCE configurations.
    CALL ABOR1('Trajectory already allocated')
  ELSE
    WRITE(NULOUT,*) ' Warning in routine TRAJECTORY:ALLOCATE_TRAJECTORY: '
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
    LTRAJPHYS=LETRAJP
  ENDIF

! Allocate trajectory
! -------------------
  CALL ALLOCATE_TRAJ_MAIN
  CALL ALLOCATE_TRAJ_SFC
  IF (LTRAJSLAG) CALL ALLOCATE_TRAJ_SLAG
  IF (LTRAJPHYS) CALL ALLOCATE_TRAJ_PHYS

  LTRAJALLOC=.true.
  IF (LPRTTRAJ) WRITE(NULOUT,*)'GREPTRAJ Trajectory storage allocated'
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
IF (ALLOCATED(MTYPE_SURF_TRAJ)) DEALLOCATE(MTYPE_SURF_TRAJ)
IF (ALLOCATED(MTYPE_MAIN3_TRAJ)) DEALLOCATE(MTYPE_MAIN3_TRAJ)
IF (ALLOCATED(MTYPE_MAIN2_TRAJ)) DEALLOCATE(MTYPE_MAIN2_TRAJ)
LTRAJALLOC=.FALSE.

LTRAJSAVE = .FALSE.
IF (LPRTTRAJ) WRITE(NULOUT,*)'GREPTRAJ Trajectory storage deallocated'

IF (LHOOK) CALL DR_HOOK('TRAJECTORY:DEALLOCATE_TRAJECTORY',1,ZHOOK_HANDLE)
END SUBROUTINE DEALLOCATE_TRAJECTORY

!-----------------------------------------------------------------------

SUBROUTINE READ_TRAJECTORY(kstep,LD_LASTRAJ,LDREADGPTRAJ,LDBACKGR)

INTEGER(KIND=JPIM), INTENT(IN) :: kstep
LOGICAL, INTENT(IN) :: LD_LASTRAJ,LDREADGPTRAJ
LOGICAL, OPTIONAL,INTENT(IN) :: LDBACKGR

INTEGER(KIND=JPIM) :: istep
LOGICAL :: LLBACKGR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('TRAJECTORY:READ_TRAJECTORY',0,ZHOOK_HANDLE)

LLBACKGR = .FALSE.
IF(PRESENT(LDBACKGR)) LLBACKGR=LDBACKGR
istep=MSTEPTRAJW(kstep)

IF (istep>0) THEN
  ! LDREADGPTRAJ=.T.:  Read both upperair q (and O3) plus surface grid point fields 
  ! LDREADGPTRAJ=.F.:  Only read surface grid point fields 

  IF (.NOT.LLBACKGR.AND.LTRAJHR_SURF) THEN
    CALL read_traj_sfc(istep)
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

IF (LHOOK) CALL DR_HOOK('TRAJECTORY:READ_TRAJECTORY',1,ZHOOK_HANDLE)
END SUBROUTINE READ_TRAJECTORY

!-----------------------------------------------------------------------

SUBROUTINE INIT_TRAJECTORY

INTEGER(KIND=JPIM) :: itsteplr,itstephr,itime,i,jupdate,ifirst,ilast
CHARACTER(LEN=9) :: CL_CFILE
CHARACTER(LEN=11) :: clupd_file
CHARACTER(LEN=2) :: clupdate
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

write(NULOUT,*)'GREPTRAJ: MSTART=',MSTART

! Initialize GRIB parameters
! --------------------------
IF (LTRAJHR) THEN

  IF (LTRAJHR_SURF.AND.(.NOT.LARPEGEF_TRAJHR)) THEN

    ! ky: this part seems to match the list of surface fields
    !     required in the ECMWF physics (and present in the ECMWF
    !     GRIB files), but it has to be updated in the future for the list
    !     of fields used in the MF physics and present in the ARPEGE files.

    CALL allocate_grib_header(traj_grib)

    !   Headers for grid point fields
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

  IF (LTRAJHR_ALTI) THEN

    IF (.NOT.LARPEGEF_TRAJHR) THEN
      CALL allocate_grib_header(main_grib)
      CL_CFILE='main_gg'
      CALL init_grib_header(CL_CFILE,.true.,main_grib)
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
      if (allocated(backgr_grib)) deallocate(backgr_grib)
      allocate (backgr_grib(ifirst:ilast))
      do jupdate=ifirst,ilast
        CALL allocate_grib_header(backgr_grib(jupdate))
        write(clupdate,'(I2.2)')jupdate
        clupd_file='backgr_gg'//clupdate
        CALL init_grib_header(clupd_file,.true.,backgr_grib(jupdate))
      enddo
    ENDIF
    !==================================================================

    IF (.NOT.LARPEGEF_TRAJHR) THEN
      ALLOCATE(mtype_main3_traj(2))
      ALLOCATE(mtype_main2_traj(1)) 
      mtype_main3_traj(1)=NGRBQ  
      mtype_main3_traj(2)=NGRBO3  
      mtype_main2_traj(1)=NGRBLNSP  
    ENDIF

  ENDIF 
ENDIF
IF (LPRTTRAJ) WRITE(NULOUT,*)'GREPTRAJ End INIT_TRAJECTORY'

IF (LHOOK) CALL DR_HOOK('TRAJECTORY:INIT_TRAJECTORY',1,ZHOOK_HANDLE)
END SUBROUTINE INIT_TRAJECTORY

!-----------------------------------------------------------------------

END MODULE TRAJECTORY
