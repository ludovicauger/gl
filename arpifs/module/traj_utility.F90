MODULE TRAJ_UTILITY

!     Purpose.
!     --------
!       Variables to control trajectory

!     Author.
!     -------
!        Y. Tremolet *ECMWF*

!     Modifications.
!     --------------
!        Original : 2000-11-23
!        Modified : 02-05-06 C. Fischer - test allocated msteptraj

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN, ONLY : NULOUT, NULERR
USE grib_header_def

IMPLICIT NONE
SAVE
PUBLIC

LOGICAL :: LTRAJSAVE = .false.
LOGICAL :: LTRAJHR
LOGICAL :: LTRAJGP

REAL_B :: TSTEP_TRAJ
INTEGER_M :: NSMAX_TRAJ

INTEGER_M :: NSPTRAJ, NGPTRAJ, NGP5, NTRAJ_CST
INTEGER_M :: nsteptraj, nsteptraj_spec
INTEGER_M, ALLOCATABLE :: msteptraj(:)

REAL_B, ALLOCATABLE :: TRAJ_BUF(:,:,:) ! Because GRIBEX cannot handle more
                                       ! than one type of REAL and thus cannot
                                       ! accept MKINDTRAJ arrays

INTEGER, PARAMETER :: MKINDTRAJ = JPRM

! For no packing, replace previous line by
! INTEGER, PARAMETER :: MKINDTRAJ = JPRB
! For packing, replace previous line by
! INTEGER, PARAMETER :: MKINDTRAJ = JPRM

TYPE(GRIB_HEADER) :: traj_grib
INTEGER_M, ALLOCATABLE :: mtype_spec_traj(:)
INTEGER_M, ALLOCATABLE :: mtype_surf_traj(:)
LOGICAL :: LTRAJCUBIC = .false.

CONTAINS

!-----------------------------------------------------------------------

SUBROUTINE INIT_TRAJECTORY

USE YOMCT0 , ONLY: NSTART, NSTOP
USE YOMNMIA, ONLY: NITNMI
USE YOMDYN , ONLY: tstep

INTEGER_M :: itsteplr,itstephr,itime,i

! Initialize controls for the trajectory
! --------------------------------------

if (.not.allocated(msteptraj)) &
 &ALLOCATE(msteptraj(nstart-nitnmi:nstop))

itstephr=nint(tstep)
itsteplr=nint(tstep_traj)
nsteptraj=0
DO i=nstart-nitnmi,nstart-1
  nsteptraj=nsteptraj+1
  msteptraj(i)=nsteptraj
ENDDO
DO i=nstart,nstop
  itime=i*itstephr
  IF (mod(itime,itsteplr)==0) THEN
    nsteptraj=nsteptraj+1
    msteptraj(i)=nsteptraj
  ELSE
    msteptraj(i)=-1
  ENDIF
ENDDO

write(NULOUT,*)'GREPTRAJ: nsteptraj=',nsteptraj
DO i=nstart-nitnmi,nstop
  write(NULOUT,*)'GREPTRAJ: msteptraj(',i,')=',msteptraj(i)
ENDDO

END SUBROUTINE INIT_TRAJECTORY

!-----------------------------------------------------------------------

SUBROUTINE INIT_GRIB_TRAJ

USE YOMDIM, ONLY: NFLEVG
USE YOMMSC, ONLY : nintlen
USE YOMGRB, ONLY : NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBLNSP, NGRBZ, NGRBO3, &
                 & NGRBSTL1, NGRBSTL2, NGRBSTL3, NGRBSTL4, &
                 & NGRBSWL1, NGRBSWL2, NGRBSWL3, NGRBSWL4, &
                 & NGRBSD, NGRBASN, NGRBRSN, NGRBTSN, NGRBSKT, NGRBSRC

IMPLICIT NONE

CHARACTER(LEN=9) :: cfile
LOGICAL :: lgrid

CALL allocate_grib_header(traj_grib,NFLEVG)

! Header for grid point fields
! ----------------------------
cfile='lowres_gg'
lgrid=.true.
CALL init_grib_header(cfile,lgrid,traj_grib)

! Header for spectral fields
! --------------------------
cfile='lowres_sh'
lgrid=.false.
CALL init_grib_header(cfile,lgrid,traj_grib)

! Now fix it...
! -------------

traj_grib%nsec1(3)=255  ! Merci Beaudouin
traj_grib%nsec1(6)=129  ! Parameter (temp, geopot...)
traj_grib%nsec1(7)=109  ! Type of level (109=ML)
traj_grib%nsec1(8)=1    ! Value of level
traj_grib%nsec1(9)=1    ! Same as 8
!traj_grib%nsec1(10:14)  ! Date and time
traj_grib%nsec1(13)=traj_grib%nsec1(13)+traj_grib%nsec1(16)  ! Ref hour
traj_grib%nsec1(39)=9    ! Forecast
traj_grib%nsec1(16)=0    ! Step

traj_grib%nsec2sp(:)=0
traj_grib%nsec2sp(1)=50
traj_grib%nsec2sp(2)=nsmax_traj
traj_grib%nsec2sp(3)=nsmax_traj
traj_grib%nsec2sp(4)=nsmax_traj
traj_grib%nsec2sp(5)=1
traj_grib%nsec2sp(6)=1
traj_grib%nsec2sp(12)=NFLEVG ! Number of vertical coordinate parameters ???

! For spectral:
! -------------
traj_grib%nsec4(:)=0
traj_grib%nsec4(1)=(nsmax_traj+1)*(nsmax_traj+2)
traj_grib%nsec4(2)=16
traj_grib%nsec4(3)=128

! For grid:
! ---------
! traj_grib%nsec4(:)=0
! traj_grib%nsec4(1)=ngptotg
! traj_grib%nsec4(2)=16
! traj_grib%nsec4(3)=0

ALLOCATE(mtype_spec_traj(0:5))
mtype_spec_traj(0)=NGRBLNSP
mtype_spec_traj(1)=NGRBVO
mtype_spec_traj(2)=NGRBD
mtype_spec_traj(3)=NGRBT
mtype_spec_traj(4)=NGRBQ
mtype_spec_traj(5)=NGRBO3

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

END SUBROUTINE INIT_GRIB_TRAJ

!-----------------------------------------------------------------------

FUNCTION ITRAJ_STEP(kstep)

USE YOMCT0 , ONLY: NSTART

IMPLICIT NONE
INTEGER_M:: ITRAJ_STEP
INTEGER_M,INTENT(IN):: kstep
INTEGER_M:: i1

i1=kstep

IF (i1>nstart) THEN
  LOOP1: DO WHILE (msteptraj(i1)<0 .AND. i1>0)
    i1=i1-1
  END DO LOOP1
ENDIF

ITRAJ_STEP=msteptraj(i1)

END FUNCTION ITRAJ_STEP

!-----------------------------------------------------------------------

END MODULE TRAJ_UTILITY
