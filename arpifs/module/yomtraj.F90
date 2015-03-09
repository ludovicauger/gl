MODULE YOMTRAJ

!     Purpose.
!     --------
!       Variables to control trajectory

!     Author.
!     -------
!        Y. Tremolet *ECMWF*

!     Modifications.
!     --------------
!        Original : 2002-12-03
!        Y.Tremolet: 14-01-04 Rename a few things and add comments
!        Y.Tremolet    18-Mar-2004 Add lprttraj option for diagnostics
!        K.Yessad  : 27-Jun-2007 Add missing comments
!        F. Vana  28-Nov-2013 : Redesigned trajectory handling
!        M. Janiskova  03-May-2012: fields for surface scheme
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

IMPLICIT NONE
SAVE
PUBLIC

LOGICAL :: LTRAJHR              ! Use interpolated trajectory
LOGICAL :: LTRAJHR_ALTI         ! Use interpolated trajectory (upper air flds)
LOGICAL :: LTRAJHR_SURF         ! Use interpolated trajectory (surface flds)
LOGICAL :: LTRAJGP              ! Store trajectory in grid-point space
LOGICAL :: LTRAJSAVE = .FALSE.  ! Saving trajectory
LOGICAL :: LTRAJSLAG = .FALSE.  ! Semi-Lagrangian trajectory is used
LOGICAL :: LTRAJPHYS = .FALSE.  ! Physics trajectory is used
LOGICAL :: LTRAJCST  = .FALSE.  ! Constants in trajectory (needs tidying-up)
LOGICAL :: LTRAJALLOC= .FALSE.  ! Trajectory storage is allocated
LOGICAL :: LPRTTRAJ  = .FALSE.  ! Prints more info from trajectory routines
LOGICAL :: LTRAJRESET= .FALSE.  ! Recomputing and changing trajectory
LOGICAL :: LREADGPTRAJ          ! Write/read main trajectory in grid-point space

REAL(KIND=JPRB) :: TSTEP_TRAJ       ! Time interval between saved trajectory steps
INTEGER(KIND=JPIM) :: NSMAX_TRAJ    ! Spectral truncation for trajectory


! * NSMAX_BACKGR00 to NSMAX_BACKGR03: Spectral truncation for background state
!   for the various inner loops.
INTEGER(KIND=JPIM) :: NSMAX_BACKGR00, NSMAX_BACKGR01, NSMAX_BACKGR02, &
 & NSMAX_BACKGR03

! * NSPTRAJ          : number of spectral fields stored in the trajectory
! * NGPTRAJ          : number of grid-point fields stored in the trajectory
! * NTRAJP           : number of fields in buffer TRAJ_PHYS
! * NGP5             : number of fields in TRAJEC%SRFC
! * NTRAJ_CST        : number of fields in TRAJEC%CST
! * NSTEPTRAJ        : number of timesteps where the trajectory must be stored
! * MSTART           : MSTEPTRAJW(NSTART) == 1 (by definition)
! * MSTEPTRAJW       : numbering for timesteps where trajectory is written
! * MSTEPTRAJR       : numbering for timesteps where trajectory is read
! * MIOTRAJMAIN      : ???
INTEGER(KIND=JPIM) :: NSPTRAJ
INTEGER(KIND=JPIM) :: NGPTRAJ
INTEGER(KIND=JPIM) :: NTRAJP    !  should be removed
INTEGER(KIND=JPIM) :: NGP5
INTEGER(KIND=JPIM) :: NTRAJ_CST
INTEGER(KIND=JPIM) :: NSTEPTRAJ
INTEGER(KIND=JPIM) :: MSTART
INTEGER(KIND=JPIM), ALLOCATABLE :: MSTEPTRAJW(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MSTEPTRAJR(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MIOTRAJMAIN(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MIOTRAJSURF(:)
INTEGER(KIND=JPIM), PARAMETER :: MKINDTRAJ = JPRM

! For no packing, replace previous line by
! INTEGER, PARAMETER :: MKINDTRAJ = JPRB
! For packing, replace previous line by
! INTEGER, PARAMETER :: MKINDTRAJ = JPRM

! Trajectory types

! Trajectory used in physics from NL to TL/AD models
TYPE TRAJ_PHYS_TYPE
  LOGICAL :: LASTCHUNK
  ! Types used by ECMWF (defined as single precission)
  REAL(KIND=MKINDTRAJ), dimension(:,:), pointer :: PTT95, PQT95, PUT95, PVT95, PTET5, PTEQ5, PTEU5, PTEV5, &
                      & PVVEL5, PGFLT9_LRCH45   ! NFLEV
  REAL(KIND=MKINDTRAJ), dimension(:,:), pointer :: PEMTED5, PTRSOL5  ! NFLEV+1
  REAL(KIND=MKINDTRAJ), dimension(:,:,:), pointer :: PGFLT9_GHG5, PTEGFL_GHG5, &
                      & PGFLT9_AERO5, PTEGFL_AERO5, PGFLT9_CHEM5, PTEGFL_CHEM5
  REAL(KIND=MKINDTRAJ), dimension(:,:), pointer :: PTSA95, PWSA95, PTIA95
  REAL(KIND=MKINDTRAJ), dimension(:), pointer   :: PSPT95, PSPT15, PSNS95, PWL95, PTL95, PNTOP5, &
                      & PNBAS5, PACPR5, PACCPR5, PGZ0M5, PLZ0H5
  REAL(KIND=MKINDTRAJ), dimension(:,:), pointer :: PUSTRTI5, PVSTRTI5, PAHFSTI5, PEVAPTI5, PTSKTI5  ! NTILES
  REAL(KIND=JPRB)     , dimension(:,:), pointer      :: RR2   ! rainggauges
  ! Trajectory used in physics to keep initial state from NL also for TL model
  !   (currently double precission which is considered to be safer for cloud variables)
  REAL(KIND=JPRB)     , dimension (:,:), pointer :: YA, YL, YI

  ! Types used by Meteo-France physics (double precission at the moment)
  !  In order to be distinguished from ECMWF arrays in single precission, they are appendixed by 'MF')
  REAL(KIND=JPRB), dimension(:,:), pointer  :: PUT9MF5,PVT9MF5,PTT9MF5,PQT9MF5,PQLT9MF5,PQIT9MF5
  REAL(KIND=JPRB), dimension(:)  , pointer  :: PSP9MF5
  REAL(KIND=JPRB), dimension(:,:), pointer  :: PKTROVMF,PKUROVMF,PRAPGWDMF ! NFLEV+1
  REAL(KIND=JPRB), dimension(:,:), pointer  :: PQLMF,PQIMF,PQRMF,PQSMF,PLIQCVPPKFMF,PNEBCVPPKFMF
  REAL(KIND=JPRB), dimension(:)  , pointer  :: PCDROVMF,PCHROVMF
  REAL(KIND=JPRB), dimension(:)  , pointer  :: PQSSMF,PTSMF,PSNSMF  ! surface quantities trajs
  REAL(KIND=JPRB), dimension(:)  , pointer  :: PQSS1MF,PTS1MF  ! surface quantities used in next time-step
END TYPE TRAJ_PHYS_TYPE

! Trajectory used in physics to communicate between TL and AD models without time dimension
TYPE TRAJ_RAINGG_TLAD_TYPE
  LOGICAL :: LASTCHUNK
  REAL(KIND=JPRB), dimension(:,:) , pointer :: RR
END TYPE TRAJ_RAINGG_TLAD_TYPE

! Trajectory used in TL and AD physics to save computation in the AD model. 
!   (It must remain the same precision for both models, i.e. KIND parameter
!    has to be the same as in TL model (being currently JPRB)!)
TYPE TRAJ_PHYS_TLAD_TYPE
  LOGICAL :: LASTCHUNK
  ! ECMWF fields
  REAL (KIND=JPRB), dimension (:,:), pointer :: PEMTED5, PTRSOL5   ! NFLEVG+1
  REAL (KIND=JPRB), dimension (:,:), pointer :: PA5, PL5, PI5, PLUDE5, PLU5
  REAL (KIND=JPRB), dimension (:,:), pointer :: PTENUWM5, PTENVWM5
  REAL (KIND=JPRB), dimension (:,:), pointer :: PTENTVD5, PTENQVD5, PTENUVD5, PTENVVD5, &
   & PTENTGW5, PTENUGW5, PTENVGW5, PTENTCO5, PTENQCO5, PTENUCO5, PTENVCO5
  REAL (KIND=JPRB), dimension (:,:), pointer :: PDIFTQ5, PDIFTS5   ! NFLEVG+1
  REAL (KIND=JPRB), dimension (:,:), pointer :: PTENTCL5
  REAL (KIND=JPRB), dimension (:,:), pointer :: PFPLCL5, PFPLCN5   ! NFLEVG+1
  REAL (KIND=JPRB), dimension (:), pointer :: PUCFL5,PVCFL5,PTCFL5,PQCFL5
  !  surface scheme
  REAL (KIND=JPRB), dimension (:,:), pointer :: PFRSOTI5,PAHFSTI5,PEVAPTI5
  REAL (KIND=JPRB), dimension (:), pointer :: PEVAPSNW5,PFPLSL5,PFPLSN5,PFRTH5
  !   accumulated precipitation for radar precipitation assimilation
  REAL (KIND=JPRB), dimension (:), pointer :: GBRAD_RR
  ! MF fields
  REAL(KIND=JPRB), dimension(:,:), pointer  :: PCVGQMF,PTENDUMF,PTENDVMF,PTENDHMF,PTENDQMF,&
   & PTENDQLMF, PTENDQIMF
  REAL(KIND=JPRB), dimension(:,:), pointer  :: PQLMF,PQIMF,PQRMF,PQSMF,PLIQCVPPKFMF,PNEBCVPPKFMF
  REAL(KIND=JPRB), dimension(:,:), pointer  :: PDIFCQMF,PDIFCSMF,PDIFTQMF,PDIFTSMF, &
   & PFCCQLMF,PFCCQNMF,PFCSQLMF,PFCSQNMF,PFPLCLMF,PFPLCNMF,PFPLSLMF,PFPLSNMF,PFRSOMF,PFRTHMF, &
   & PSTRCUMF,PSTRCVMF,PSTRDUMF,PSTRDVMF,PSTRTUMF,PSTRTVMF,PSTRMUMF,PSTRMVMF,PFRMHMF ! NFLEV+1
  REAL(KIND=JPRB), dimension(:,:), pointer  :: PKTROVMF,PKUROVMF,PXTROVMF,PXUROVMF,PRAPGWDMF ! NFLEV+1
  REAL(KIND=JPRB), dimension(:)  , pointer  :: PCDROVMF,PCHROVMF,PXDROVMF,PXHROVMF,PTRIGCONVMF
END TYPE TRAJ_PHYS_TLAD_TYPE

! Just preserving the current way using the surface_fields_mix tools.
TYPE TRAJ_CST_TYPE
  LOGICAL :: LASTCHUNK
  REAL(KIND=MKINDTRAJ), dimension(:,:), pointer :: MIX_CST
END TYPE TRAJ_CST_TYPE

TYPE TRAJ_SRFC_TYPE
  LOGICAL :: LASTCHUNK
  REAL (KIND=MKINDTRAJ), dimension(:,:), pointer :: MIX_SRFC
END TYPE TRAJ_SRFC_TYPE

TYPE TRAJ_SLAG_TYPE
  LOGICAL :: LASTCHUNK
  REAL(KIND=MKINDTRAJ), dimension(:,:), pointer :: PUL95, PVL95, PTL95, &
   &  PCL95, PUL05, PVL05, PTL05, PUT15, PVT15, PURL05, PVRL05, PWRL05, &
   &  PURL5, PVRL5, PWRL5, PKAPPA5, PKAPPAT5, PTT15, PQT15, PWRL95
  REAL(KIND=MKINDTRAJ), dimension(:,:,:), pointer :: PGFLL95
  REAL(KIND=JPIM), dimension(:), pointer :: IGFLL95 ! flag identifying trajectory content
  REAL(KIND=MKINDTRAJ), dimension(:), pointer :: PX95
  ! quantities required by 2D model only
  REAL(KIND=MKINDTRAJ), dimension(:), pointer :: PUT95, PVT95, PSPNLT95       ! NTRSLTYPE=1
  REAL(KIND=MKINDTRAJ), dimension(:), pointer :: PUSI5, PVSI5, PSPL95, PSPL05 ! NTRSLTYPE=2
END TYPE TRAJ_SLAG_TYPE

TYPE TRAJ_MAIN_TYPE
  REAL(KIND=MKINDTRAJ), dimension (:,:,:), pointer  :: GFL, GMV
  REAL(KIND=MKINDTRAJ), dimension (:,:)  , pointer  :: GMVS
END TYPE TRAJ_MAIN_TYPE

! Super-trajectory structure
TYPE TRAJ_TYPE
  TYPE (SPECTRAL_FIELD)       , POINTER :: SPEC
  TYPE (TRAJ_SRFC_TYPE)       , POINTER :: SRFC(:)
  TYPE (TRAJ_CST_TYPE)        , POINTER :: CST(:)
  TYPE (TRAJ_SLAG_TYPE)       , POINTER :: SLAG(:)
  TYPE (TRAJ_PHYS_TYPE)       , POINTER :: PHYS(:)
  TYPE (TRAJ_PHYS_TLAD_TYPE)  , POINTER :: PHYS_TLAD(:)
  TYPE (TRAJ_RAINGG_TLAD_TYPE), POINTER :: RAINGG_TLAD(:)
  TYPE (TRAJ_MAIN_TYPE)       , POINTER :: MAIN(:)
  LOGICAL                               :: LEGBRAD_RESH
END TYPE TRAJ_TYPE

!-----------------------------------------------------------------------
! * These arrays contain the actual trajectory
!   TRAJ_[X] buffers for trajectory, BCKG_[X] buffers for background.
!   [X] = SPEC for spectral data, SRFC for surface data, CST for constants,
!    SLAG for semi-Lagrangian data, PHYS for physics data, ZERO (cf. PHYS
!    but for some particuliar instants), GMV for GMV variables, GMVS for GMVS
!    variables, GFL for GFL variables.
!   TRAJ_SPEC_TMP0 is a copy of TRAJ_SPEC at the initial instant.


TYPE (SPECTRAL_FIELD)       , POINTER :: BCKG_SPEC(:) 
TYPE (SPECTRAL_FIELD)                 :: TRAJ_SPEC_TMP0

TYPE (TRAJ_MAIN_TYPE)       , POINTER :: BCKG(:)

! Main model trajectory (containing all the other structures)
TYPE (TRAJ_TYPE)            , POINTER :: TRAJEC(:)

!-----------------------------------------------------------------------

! * TRAJ_GRIB, MAIN_GRIB, BACKGR_GRIB: information for grib header
! * MTYPE_[X]_TRAJ: grib codes ([X] = SURF for surface, SLAG for semi-Lag data,
!   PHYS for physics data, MAIN3 for upper air 3D variables, MAIN2 for
!   2D variables).
INTEGER(KIND=JPIM) :: MTRAJ_GRIB
INTEGER(KIND=JPIM) :: MAIN_GRIB
INTEGER(KIND=JPIM), ALLOCATABLE :: MBACKGR_GRIB(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MTYPE_SURF_TRAJ(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MTYPE_MAIN3_TRAJ(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: MTYPE_MAIN2_TRAJ(:)

!-----------------------------------------------------------------------

END MODULE YOMTRAJ
