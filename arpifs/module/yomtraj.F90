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
!        M/ Fisher 9 July 2015: Moved BCKG into YOMSPJB and made TRAJEC and BCKG the same type.
!        E. Holm  22 July 2016: Hacked BACKGR04-10, need to do neater!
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


! * NSMAX_BACKGR00 to NSMAX_BACKGR10: Spectral truncation for background state
!   for the various inner loops.
INTEGER(KIND=JPIM) :: NSMAX_BACKGR00, NSMAX_BACKGR01, NSMAX_BACKGR02, &
 & NSMAX_BACKGR03, NSMAX_BACKGR04, NSMAX_BACKGR05, NSMAX_BACKGR06, &
 & NSMAX_BACKGR07, NSMAX_BACKGR08, NSMAX_BACKGR09, NSMAX_BACKGR10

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
  REAL(KIND=MKINDTRAJ), DIMENSION(:,:), POINTER :: PTT95=>NULL(), PQT95=>NULL(), PUT95=>NULL(), PVT95=>NULL(), &
  &    PTET5=>NULL(), PTEQ5=>NULL(), PTEU5=>NULL(), PTEV5=>NULL(), PVVEL5=>NULL(), PGFLT9_LRCH45=>NULL()   ! NFLEV
  REAL(KIND=MKINDTRAJ), DIMENSION(:,:), POINTER :: PEMTED5=>NULL(), PTRSOL5=>NULL()  ! NFLEV+1
  REAL(KIND=MKINDTRAJ), DIMENSION(:,:,:), POINTER :: PGFLT9_GHG5=>NULL(), PTEGFL_GHG5=>NULL(), &
                      & PGFLT9_AERO5=>NULL(), PTEGFL_AERO5=>NULL(), PGFLT9_CHEM5=>NULL(), PTEGFL_CHEM5=>NULL()
  REAL(KIND=MKINDTRAJ), DIMENSION(:,:), POINTER :: PTSA95=>NULL(), PWSA95=>NULL(), PTIA95=>NULL()
  REAL(KIND=MKINDTRAJ), DIMENSION(:), POINTER   :: PSPT95=>NULL(), PSPT15=>NULL(), PSNS95=>NULL(), PWL95=>NULL(), &
  &    PTL95=>NULL(), PNTOP5=>NULL(), PNBAS5=>NULL(), PACPR5=>NULL(), PACCPR5=>NULL(), PGZ0M5=>NULL(), PLZ0H5=>NULL()
  REAL(KIND=MKINDTRAJ), DIMENSION(:,:), POINTER :: PUSTRTI5=>NULL(), PVSTRTI5=>NULL(), PAHFSTI5=>NULL(), &
  &    PEVAPTI5=>NULL(), PTSKTI5=>NULL()  ! NTILES
  REAL(KIND=JPRB)     , DIMENSION(:,:), POINTER      :: RR2=>NULL()   ! rainggauges
  ! Trajectory used in physics to keep initial state from NL also for TL model
  !   (currently double precission which is considered to be safer for cloud variables)
  REAL(KIND=JPRB)     , DIMENSION (:,:), POINTER :: YA=>NULL(), YL=>NULL(), YI=>NULL()

  ! Types used by Meteo-France physics (double precission at the moment)
  !  In order to be distinguished from ECMWF arrays in single precission, they are appendixed by 'MF')
  REAL(KIND=JPRB), DIMENSION(:,:), POINTER  :: PUT9MF5=>NULL(),PVT9MF5=>NULL(),PTT9MF5=>NULL(),PQT9MF5=>NULL(), &
  &    PQLT9MF5=>NULL(),PQIT9MF5=>NULL()
  REAL(KIND=JPRB), DIMENSION(:)  , POINTER  :: PSP9MF5=>NULL()
  REAL(KIND=JPRB), DIMENSION(:,:), POINTER  :: PKTROVMF=>NULL(),PKUROVMF=>NULL(),PRAPGWDMF=>NULL() ! NFLEV+1
  REAL(KIND=JPRB), DIMENSION(:,:), POINTER  :: PQLMF=>NULL(),PQIMF=>NULL(),PQRMF=>NULL(),PQSMF=>NULL(),PLIQCVPPKFMF=>NULL(), &
  &    PNEBCVPPKFMF=>NULL()
  REAL(KIND=JPRB), DIMENSION(:)  , POINTER  :: PCDROVMF=>NULL(),PCHROVMF=>NULL()
  REAL(KIND=JPRB), DIMENSION(:)  , POINTER  :: PQSSMF=>NULL(),PTSMF=>NULL(),PSNSMF=>NULL()  ! surface quantities trajs
  REAL(KIND=JPRB), DIMENSION(:)  , POINTER  :: PQSS1MF=>NULL(),PTS1MF=>NULL()  ! surface quantities used in next time-step
END TYPE TRAJ_PHYS_TYPE

! Trajectory used in physics to communicate between TL and AD models without time dimension
TYPE TRAJ_RAINGG_TLAD_TYPE
  LOGICAL :: LASTCHUNK
  REAL(KIND=JPRB), DIMENSION(:,:) , POINTER :: RR
END TYPE TRAJ_RAINGG_TLAD_TYPE

! Trajectory used in TL and AD physics to save computation in the AD model. 
!   (It must remain the same precision for both models, i.e. KIND parameter
!    has to be the same as in TL model (being currently JPRB)!)
TYPE TRAJ_PHYS_TLAD_TYPE
  LOGICAL :: LASTCHUNK
  ! ECMWF fields
  REAL (KIND=JPRB), DIMENSION (:,:), POINTER :: PEMTED5, PTRSOL5   ! NFLEVG+1
  REAL (KIND=JPRB), DIMENSION (:,:), POINTER :: PA5, PL5, PI5, PLUDE5, PLU5
  REAL (KIND=JPRB), DIMENSION (:,:), POINTER :: PTENUWM5, PTENVWM5
  REAL (KIND=JPRB), DIMENSION (:,:), POINTER :: PTENTVD5, PTENQVD5, PTENUVD5, PTENVVD5, &
   & PTENTGW5, PTENUGW5, PTENVGW5, PTENTCO5, PTENQCO5, PTENUCO5, PTENVCO5
  REAL (KIND=JPRB), DIMENSION (:,:), POINTER :: PDIFTQ5, PDIFTS5   ! NFLEVG+1
  REAL (KIND=JPRB), DIMENSION (:,:), POINTER :: PTENTCL5
  REAL (KIND=JPRB), DIMENSION (:,:), POINTER :: PFPLCL5, PFPLCN5   ! NFLEVG+1
  REAL (KIND=JPRB), DIMENSION (:), POINTER :: PUCFL5,PVCFL5,PTCFL5,PQCFL5
  !  surface scheme
  REAL (KIND=JPRB), DIMENSION (:,:), POINTER :: PFRSOTI5,PAHFSTI5,PEVAPTI5
  REAL (KIND=JPRB), DIMENSION (:), POINTER :: PEVAPSNW5,PFPLSL5,PFPLSN5,PFRTH5
  !   accumulated precipitation for radar precipitation assimilation
! FLO THIS VARIABLE HAS BEEN REMOVED... IS IT OK??  REAL (KIND=JPRB), DIMENSION (:), POINTER :: GBRAD_RR
  ! MF fields
  REAL(KIND=JPRB), DIMENSION(:,:), POINTER  :: PCVGQMF,PTENDUMF,PTENDVMF,PTENDHMF,PTENDQMF,&
   & PTENDQLMF, PTENDQIMF
  REAL(KIND=JPRB), DIMENSION(:,:), POINTER  :: PQLMF,PQIMF,PQRMF,PQSMF,PLIQCVPPKFMF,PNEBCVPPKFMF
  REAL(KIND=JPRB), DIMENSION(:,:), POINTER  :: PDIFCQMF,PDIFCSMF,PDIFTQMF,PDIFTSMF, &
   & PFCCQLMF,PFCCQNMF,PFCSQLMF,PFCSQNMF,PFPLCLMF,PFPLCNMF,PFPLSLMF,PFPLSNMF,PFRSOMF,PFRTHMF, &
   & PSTRCUMF,PSTRCVMF,PSTRDUMF,PSTRDVMF,PSTRTUMF,PSTRTVMF,PSTRMUMF,PSTRMVMF,PFRMHMF ! NFLEV+1
  REAL(KIND=JPRB), DIMENSION(:,:), POINTER  :: PKTROVMF,PKUROVMF,PXTROVMF,PXUROVMF,PRAPGWDMF ! NFLEV+1
  REAL(KIND=JPRB), DIMENSION(:)  , POINTER  :: PCDROVMF,PCHROVMF,PXDROVMF,PXHROVMF,PTRIGCONVMF
END TYPE TRAJ_PHYS_TLAD_TYPE

! Just preserving the current way using the surface_fields_mix tools.
TYPE TRAJ_CST_TYPE
  LOGICAL :: LASTCHUNK
  REAL(KIND=MKINDTRAJ), DIMENSION(:,:), POINTER :: MIX_CST
END TYPE TRAJ_CST_TYPE

TYPE TRAJ_SRFC_TYPE
  LOGICAL :: LASTCHUNK
  REAL (KIND=MKINDTRAJ), DIMENSION(:,:), POINTER :: MIX_SRFC
END TYPE TRAJ_SRFC_TYPE

TYPE TRAJ_SLAG_TYPE
  LOGICAL :: LASTCHUNK
  REAL(KIND=MKINDTRAJ), DIMENSION(:,:), POINTER :: PUL95=>NULL(), PVL95=>NULL(), PTL95=>NULL(), &
   &  PCL95=>NULL(), PUL05=>NULL(), PVL05=>NULL(), PTL05=>NULL(), PUT15=>NULL(), PVT15=>NULL(), &
   &  PURL05=>NULL(), PVRL05=>NULL(), PWRL05=>NULL(), PURL5=>NULL(), PVRL5=>NULL(), PWRL5=>NULL(), &
   &  PKAPPA5=>NULL(), PKAPPAT5=>NULL(), PTT15=>NULL(), PQT15=>NULL(), PWRL95=>NULL()
  REAL(KIND=MKINDTRAJ), DIMENSION(:,:,:), POINTER :: PGFLL95=>NULL()
  INTEGER(KIND=JPIM), DIMENSION(:), POINTER :: IGFLL95=>NULL() ! flag identifying trajectory content
  REAL(KIND=MKINDTRAJ), DIMENSION(:), POINTER :: PX95=>NULL()
  ! quantities required by 2D model only
  REAL(KIND=MKINDTRAJ), DIMENSION(:), POINTER :: PUT95=>NULL(), PVT95=>NULL(), PSPNLT95=>NULL()       ! NTRSLTYPE=1
  REAL(KIND=MKINDTRAJ), DIMENSION(:), POINTER :: PUSI5=>NULL(), PVSI5=>NULL(), PSPL95=>NULL(), PSPL05=>NULL() ! NTRSLTYPE=2
END TYPE TRAJ_SLAG_TYPE

TYPE TRAJ_MAIN_TYPE
  REAL(KIND=MKINDTRAJ), DIMENSION (:,:,:), POINTER  :: GFL=>NULL(), GMV=>NULL()
  REAL(KIND=MKINDTRAJ), DIMENSION (:,:)  , POINTER  :: GMVS=>NULL()
END TYPE TRAJ_MAIN_TYPE

! Super-trajectory structure
TYPE TRAJ_TYPE
  TYPE (SPECTRAL_FIELD)       , POINTER :: SPEC(:)
  TYPE (TRAJ_SRFC_TYPE)       , POINTER :: SRFC(:)
  TYPE (TRAJ_CST_TYPE)        , POINTER :: CST(:)
  TYPE (TRAJ_SLAG_TYPE)       , POINTER :: SLAG(:)
  TYPE (TRAJ_PHYS_TYPE)       , POINTER :: PHYS(:)
  TYPE (TRAJ_PHYS_TLAD_TYPE)  , POINTER :: PHYS_TLAD(:)
  TYPE (TRAJ_RAINGG_TLAD_TYPE), POINTER :: RAINGG_TLAD(:)
  TYPE (TRAJ_MAIN_TYPE)       , POINTER :: MAIN(:)
END TYPE TRAJ_TYPE

!-----------------------------------------------------------------------
! * TRAJ%<x> contains the actual trajectory
!   where <x> = SPEC for spectral data, SRFC for surface data, CST for constants,
!    SLAG for semi-Lagrangian data, PHYS for physics data, ZERO (cf. PHYS
!    but for some particuliar instants), GMV for GMV variables, GMVS for GMVS
!    variables, GFL for GFL variables.
!   TRAJ_SPEC_TMP0 is a copy of TRAJ_SPEC at the initial instant.


TYPE (SPECTRAL_FIELD)                 :: TRAJ_SPEC_TMP0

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


