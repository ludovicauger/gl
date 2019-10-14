!----------------------------------------------------------------------

module statsoft
! arrays to define and contain the entire user-defined statistics:
! since each can need arrays of different (and possibly large) extent,
! a structure (or : derived type) is defined. Arrays are
! declared as pointers, i.e. fixed shape but extent to be defined
! on allocation. Ref: Fortran 90 standard, derived types & arrays of pointers.

type strucstatsoft
  character (len=50) :: comment       ! comment string (usually name of type)
  character (len=10) :: typnam        ! Data type
  character (len=5)  :: varnam(2)     ! Data type
  integer :: kind                     ! choice of statistic kind
                                      !   1=classic vertical rms plot
                                      !   2=classic histogram
                                      !   3=usage chart
                                      !   4=geopoints
                                      !   5=time profile
                                      !   6=autocovariance
  character (len=1) :: odswrite       ! write ODS file? ('y' or 'n')
  character (len=1) :: verifyrs       ! Also filter on verify radiosondfe list ('y' or 'n')
  real :: north,south,east,west       ! area limits
  character (len=11) :: gridtyp        ! type of the grid to be used to produce statistiques for GRIBs
  real :: resol                       ! Grid resolution (for REGULAR grid it must be expressed in degree)   
  real :: zhlat, zhlon                ! Grid resolution for low resolution gribs
  real :: zloclat, zloclon            ! Grid resolution for target sites grid
  integer :: nhrlat, nhrlon           ! Grid resolution for low resolution gribs
  real :: vmin,vmax             ! min (included) and max (excluded) vert coords
  integer :: nbflag                   ! number of selected flags
  real :: qi1limits(2)          ! SATOB quality indicator 1 minimum and maximum limits in percentage (0-100%)
  real :: qi3limits(2)          ! SATOB quality indicator 3 minimum and maximum limits in percentage (0-100%)
  real :: pclear(2)             ! Clear pixels for GEOS radiances minimum and maximum limits in percentage (0-100%)
  integer :: nbtyp,nbpar,nbins,nbitm  ! number of types,params,instruments,
                                      ! items (999=any)
  integer :: nbchannels               ! number of channels included in statistics
  integer :: nbstreams               ! number of datastreams (NESDIS, EARS, ..)
  integer :: nbbufrtyp                ! number of BUFR types
  integer, dimension(:), pointer :: typ       ! selected types
  integer, dimension(:), pointer :: bufrtyp   ! selected types as BUFR
  integer, dimension(:), pointer :: par       ! selected parameters
  integer, dimension(:), pointer :: bufrpar   ! selected parameters as BUFR
  integer, dimension(:), pointer :: instrum   ! selected instruments
  integer, dimension(:), pointer :: reportype ! selected report types
  integer, dimension(:), pointer :: streams   ! selected datastreams (optional)
  integer, dimension(:), pointer :: itm       ! selected items (index in rfbk)
  integer, dimension(:), pointer :: itm2loc   ! selected location of similar overlay item
  logical, dimension(:), pointer :: channel   ! selected channels
  integer, dimension(:), pointer :: channels  ! selected channels
  integer, dimension(:), pointer :: flagsel   ! selected flags
                                              ! 1=is active
                                              ! 2=all obs
                                              ! 3=is not active
                                              ! 4=is best active (=unambiguous scat)
                                              ! 5=is used
                                              ! 6=is varqc-rejected
                                              ! 7=is blacklisted
                                              ! 8=is failed
                                              ! 9=is not fg-rejected
                                              ! 10=is not rejected data
                                              ! 11=is passive and active
                                              ! 12=is good reo3 data
  real, dimension(:,:,:,:,:), pointer :: stat     ! actual statistics
              ! the stat index meaning depends on the kind.
              ! for (1)rms profile : (PressBinIndex,ItemIndex,StatIndex)
              ! for (2)histogram : (1,ItemIndex,StatIndex)
              !    Statindex dimension is 4 (idxmin,idxmax,idxavg,idxrms)
              ! for (3)usagechart : (2,ItemIndex,StatIndex) (1=any,2=usedonly)
              ! for (4)geopoints : not used
              ! for (5)timeprofile : (timeBinIndex,ItemIndex,StatIndex)
              ! for (6)autocov : (DistBinIndex,ItemIndex,StatIndex)
  integer, dimension(:,:,:,:), pointer :: pop   ! population of each class
              ! for (1)rms profile : (PressBinIndex,ItemIndex)
              ! for (2)histogram : (valBinIndex,ItemIndex)
              ! for (3)usagechart : ({tot,pas,blk,fail,used,varqc},ItemIndex)
              ! for (4)geopoints : not used
              ! for (5)timeprofile : (timeBinIndex,ItemIndex)
              ! for (6)autocov : (distBinIndex,ItemIndex)
  real :: sizebin   ! stat bin size (required for histogram only)
  real :: sizebin2  ! for second dimension (optional)
  real :: sizebin3  ! for third dimension (optional)
  real :: refval   ! for histogram, stat central bin value
                   ! for timeprofile, initial time of period (modulo totaltime)
                      ! default=0 (optional)
  real :: refval2  ! for second dimension (optional)
  real :: refval3  ! for third dimension (optional)
  real :: lowerrange ! lower range for observed values to be considered for statistics
  real :: upperrange ! upper range for observed values to be considered for statistics
  integer :: nbbin  ! number of bins (optional for histogram or rmsplot)
                    !   for histogram : default=40
                    !   for rmsplot : if specified, triggers stratification
                    !       by obs index in report (i.e. radiance channel index)
                    !       rather than by pressure bins.
  integer :: nbbin2 ! for second dimension (optional)
  integer :: nbbin3 ! for third dimension (optional)
  integer :: coorditem  !item used as bin coordinate (0=default behaviour)
                        !this is an index in rfbk                  
  integer :: coorditem2 !for second dimension (optional)
  integer :: coorditem3 !for third dimension (optional)
  integer :: areanumber ! number associated with specific area name (to avoid string comparison)
  character (len=40) :: areatag      ! area name string if available
  logical :: ispeed    ! true if speed of vector is considered
  logical :: idirec    ! true if speed of vector is considered
  logical :: isvect    ! true if vector departures are considered
  logical :: iswild    ! true if the statdef is a wildcard (i.e. instrum=888)
  logical :: irhum     ! true if relative humidity is considered
  logical :: obsrange  ! true if only a statistics for range of observed values is to be considered
  logical :: llpress   ! true if pressure levels are specified in the stat block
  character (len=1) :: scatwrite                 ! write scatter stat data? ('y' or 'n')
  character (len=1) :: highresgrib               ! produce high resolution  grib? ('y' or 'n')
  character (len=1) :: lowresgrib                ! produce low resolution grib? ('y' or 'n')
  character (len=1) :: solartimegrib             ! produce low resolution grib according to the solar time? ('y' or 'n')
  character (len=1) :: fovgrib                   ! produce low resolution grib time averaged scan dependent stats? ('y' or 'n')
  character (len=1) :: orbitstat                 ! produce orbit dependent stats? ('y' or 'n')
  character (len=1) :: locgrib                   ! produce statistics for targeted areas
  character (len=1) :: alarm                     ! produce ascii file input for the alarm system? ('y' or 'n')
  integer :: nbscateritems                       ! number of items to be considered for scatter stat production
  integer :: nbscatareas                         ! number of areas to be considered for scatter stat production
  integer :: nbrlocareas                         ! number of targeted areas
  integer, dimension(:), pointer :: scatitemx    ! selected items for scatter stat 
  integer, dimension(:), pointer :: scatitemy    ! selected items for scatter stat 
  character(len=10), dimension(:), pointer :: scatareas    ! selected areas for scatter stat 
  real, dimension(:), pointer :: scatnorth  ! north of scat areas 
  real, dimension(:), pointer :: scatsouth  ! south of scat areas 
  real, dimension(:), pointer :: scatwest  ! west of scat areas 
  real, dimension(:), pointer :: scateast  ! east of scat areas 
  character(len=10), dimension(:), pointer :: locareas  ! selected targeted areas  
  real, dimension(:), pointer :: locareasnorth  ! north of scat areas 
  real, dimension(:), pointer :: locareassouth  ! south of scat areas 
  real, dimension(:), pointer :: locareaswest  ! west of scat areas 
  real, dimension(:), pointer :: locareaseast  ! east of scat areas 
  real, dimension(:,:,:), pointer :: scat_bin_x  ! binning definition for scatter stat 
  real, dimension(:,:,:), pointer :: scat_bin_y  ! binning definition for scatter stat 
  real, dimension(:), pointer :: pres_t  ! layer top pressure 
  real, dimension(:), pointer :: pres_b  ! layer top pressure 
  integer :: tslot     ! time step
  integer :: nbr_tslot ! number of time slots per analysis window
  integer :: timeslot  ! timeslot to process (if 999 consider the whole period)
  integer, dimension(:,:), pointer :: iobs_qi   ! Holder of user defined flags
  integer(kind=8), dimension(:), pointer :: times ! times interval (defined according to tslot) 
  logical, dimension(:,:), pointer :: lscatitem
  integer :: satellite
  integer :: sensor
  integer :: obsgrp
  integer :: nbsurf    ! number of surface types to be considered
  integer, dimension(:), pointer :: surfs  ! list of surface types to be considered
  integer :: surf_idx_all       ! index de surface type "All"
  integer :: expendedfrom=-1
  integer :: lstime=-99
  integer :: orbitmode=1
  logical :: lhres=.false.
  logical :: lres=.false.
  logical :: lsol=.false.
  logical :: lfov=.false.
  logical :: lscat=.false.
  logical :: lloc=.false.
  logical :: lldata=.false.
  logical :: lexpended=.false.
end type strucstatsoft

! main softstat storage
integer insdef                       ! number of statsoft defined by user
type(strucstatsoft), allocatable :: sta(:)

! softstat storage for optional plot overlaying
integer insdef2
type(strucstatsoft), allocatable :: sta2(:)
integer insdefsuper

! softstat storage used internally by inisoftarea. I wish it were
! a local variable, but then I could not pass it to allocsoft...
integer insdefx
type(strucstatsoft), allocatable :: stax(:)

! def of index StatIndex
integer :: nbstat=4        ! number or StatIndex possible values
integer :: idxmin=1          ! minimum
integer :: idxmax=2          ! maximum
integer :: idxavg=3          ! average
integer :: idxrms=4          ! rms average

!def of index StatCounter
integer :: nbcntr=6        ! number of StatCounter possible values
integer :: idxtot=1          ! total number
integer :: idxpas=2          ! number of passive obs
integer :: idxblk=3          ! number of blacklisted obs
integer :: idxfai=4          ! number of failed obs
integer :: idxuse=5          ! number of used obs
integer :: idxvqc=6          ! number of varQC-rejected obs

! global definitions for classic rms plot : table of pressures
integer inpress                 ! number of pressures in rms plot
real, allocatable :: zrmspress(:) !nominal hPa pressures of rms plot stats bins
real, allocatable :: zrmstop(:),zrmsbot(:) !pressure bin bounds of rms plots

integer, allocatable :: ipointer_set2(:)

integer, allocatable :: mairsindex(:)   ! index to the available AIRS channels
integer, allocatable :: mairschannel(:) ! channel number of the available AIRS channels
real,    allocatable :: airsfreq(:)     ! Frequency of available AIRS channels
real,    allocatable :: airswavenum(:)  ! Wavenumber of available AIRS channels
real,    allocatable :: airspress(:)    ! Peak level of available AIRS channels
integer, allocatable :: miasiindex(:)   ! index to the available IASI channels
integer, allocatable :: miasichannel(:) ! channel number of the available IASI channels
real,    allocatable :: iasifreq(:)     ! Frequency of available IASI channels
real,    allocatable :: iasiwavenum(:)  ! Wavenumber of available IASI channels
real,    allocatable :: iasipress(:)    ! Peak level of available IASI channels
integer, allocatable :: mcrisindex(:)   ! index to the available CRIS channels
integer, allocatable :: mcrischannel(:) ! channel number of the available CRIS channels
real,    allocatable :: crisfreq(:)     ! Frequency of available CRIS channels
real,    allocatable :: criswavenum(:)  ! Wavenumber of available CRIS channels
real,    allocatable :: crispress(:)    ! Peak level of available CRIS channels
logical lrsmaskfile                     ! .T. if radio_sonde mask is available and read in
logical lverifysondefile                ! .T. if list of verify radiosondes is available
integer, allocatable :: nverifysonde(:) ! List of  verify radiosonde statids
integer              :: irsmask(360,181)! Mask (0/1)of the radiosondes locations

! Global definitions associated with gridded grib statistics output
integer             :: ngrlat=180          ! number of latitude lines in grid for geo gridded grib
integer             :: ngrlon=360          ! number of longitude lines in grid for geo gridded grib
!integer             :: nhrlat=72           ! number of latitude lines in grid for hov and hist gridded grib
!integer             :: nhrlon=6           ! number of longitude lines in grid for hov and hist gridded grib
integer             :: maxflags=15         ! maximum number of flags 
integer             :: maxparams=9         ! maximum number of parameters
integer             :: maxlev=366           ! maximum number of levels
integer             :: maxbin=100          ! maximum number of bins for scatter data
integer             :: maxsurf=4           ! maximum number of surface types
integer             :: nbscparam=4         ! number of scstter parameter to store  
integer             :: maxsteps=24
integer             :: maxscans=90
real                :: zglat=1.            ! grid resolution in latitude for geo gridded grib
real                :: zglon=1.            ! grid resolution in longitude for geo gridded grib
!real                :: zhlat=2.5           ! grid resolution in latitude for hov and hist gridded grib
!real                :: zhlon=60.           ! grid resolution in longitude for hov and hist gridded grib
real                :: zgrnorth=90         ! northern edge of grid
real                :: zgrsouth=-90        ! southern edge of grid
real                :: zgrwest=0           ! western edge of grid
real                :: zgreast=360         ! eastern edge of grid
real                :: grib_missing=-2147483647  ! initialisation value for statistics arrays

type strucstatgrid
  real, dimension(:,:), pointer :: stat2D
end type strucstatgrid

type strucstatgridg
  type(strucstatgrid), dimension(:,:,:,:,:), pointer :: StatG
end type strucstatgridg

! Structure for low resolution gribs (includes surface type)
type strucstatgridh
  type(strucstatgrid), dimension(:,:,:,:,:,:), pointer :: StatH
end type strucstatgridh

! Structure for low resolution scanpos dependent statistics gribs 
type strucstatgridfov
  type(strucstatgrid), dimension(:,:,:,:,:), pointer :: StatFV
end type strucstatgridfov


type(strucstatgridg), allocatable :: statgridG(:)
type(strucstatgridh), allocatable :: statgridH(:)
type(strucstatgridfov), allocatable :: statgridFV(:)
type(strucstatgridh), allocatable :: statgridSOL(:)
type(strucstatgridh), allocatable :: statgridLOC(:)
! temporary arrays used for statistics array dimension increase
type(strucstatgridg) :: statgridG_T
type(strucstatgridh) :: statgridH_T
type(strucstatgridfov) :: statgridFV_T
type(strucstatgridh) :: statgridSOL_T
type(strucstatgridh) :: statgridLOC_T

! Structure for scatter data
type struct4D
  integer :: nxscat, nyscat
  integer, dimension(:,:,:), pointer :: scat4D
  real, dimension(:), pointer :: zbinx, zbiny
  real, dimension(:), pointer :: zmaxx, zminx
  real, dimension(:), pointer :: zmaxy, zminy
  real, dimension(:), pointer :: zsumx, zsumy
  real, dimension(:), pointer :: zsumxx, zsumyy
  real, dimension(:), pointer :: zsumxy, zsumxy2
  real :: zincx, zincy
end type struct4D

type strucscat
  type(struct4D), dimension(:,:,:), pointer :: ScatG
end type strucscat

type(strucscat), allocatable :: statscat(:)
type(strucscat) :: statscat_T

! grid related variables
type strucgausgrid
  real, dimension(:), pointer   :: zlatedge
  real, dimension(:), pointer   :: zgauslat
  real, dimension(:,:), pointer :: zlonedge
  integer, dimension(:), pointer   :: nlatpts
end type strucgausgrid

type(strucgausgrid), allocatable :: gaussgrid(:)

end module statsoft

!----------------------------------------------------------------
