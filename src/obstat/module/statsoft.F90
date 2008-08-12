!----------------------------------------------------------------------

module statsoft
! arrays to define and contain the entire user-defined statistics:
! since each can need arrays of different (and possibly large) extent,
! a structure (or : derived type) is defined. Arrays are
! declared as pointers, i.e. fixed shape but extent to be defined
! on allocation. Ref: Fortran 90 standard, derived types & arrays of pointers.

type strucstatsoft
  character (len=50) :: comment       ! comment string (usually name of type)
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
  real :: vmin,vmax             ! min (included) and max (excluded) vert coords
  integer :: flagsel                  ! flag filter selector code
                                      !   1=is active
                                      !   2=all obs
                                      !   3=is not active
                                      !   4=is best active (=unambiguous scat)
                                      !   5=is used
                                      !   6=is varqc-rejected
                                      !   7=is blacklisted
                                      !   8=is failed
                                      !   9=is not fg-rejected
                                      !  10=is not rejected data
                                      !  11=is passive and active
                                      !  12=is good reo3 data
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
  integer, dimension(:), pointer :: streams   ! selected datastreams (optional)
  integer, dimension(:), pointer :: itm       ! selected items (index in rfbk)
  integer, dimension(:), pointer :: itm2loc   ! selected location of similar overlay item
  logical, dimension(:), pointer :: channel   ! selected channels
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
  integer :: areanumber   ! number associated with specific area name (to avoid string comparison)
  character (len=40) :: areatag      ! area name string if available
  logical :: ispeed    ! true if speed of vector is considered
  logical :: idirec    ! true if speed of vector is considered
  logical :: isvect    ! true if vector departures are considered
  logical :: iswild    ! true if the statdef is a wildcard (i.e. instrum=888)
  logical :: irhum     ! true if relative humidity is considered
  logical :: obsrange  ! true if only a statistics for range of observed values is to be considered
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
logical lrsmaskfile                     ! .T. if radio_sonde mask is available and read in
logical lverifysondefile                ! .T. if list of verify radiosondes is available
integer, allocatable :: nverifysonde(:)  ! List of  verify radiosonde statids
integer              :: irsmask(360,181) ! Mask (0/1)of the radiosondes locations
end module statsoft

!----------------------------------------------------------------

 
