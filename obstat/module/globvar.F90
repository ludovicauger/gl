!-----------------------------------------------------------------------
module globvar                        ! global variables

! ---- namelist variables ---
character*80 ctitle         ! [untitled] Global plot title
character*100 cfbFname      ! [fbconv] File of input feedback data
character*100 cstatoutFname ! [stat.out] output file for stats
character*100 cstatinFname  ! [stat.in] primary stat input file
character*100 cstat2Fname   ! [none] secondary stat input file
character*100 cgenecfgFname ! [general.cfg] config file with general definitions
character*100 ccodecfgFname ! [bufrcodes.cfg] config file defining fbk encoding
character*20 ctovsornot     ! [not_tovs] to cater for studid Graeme fix
logical lrecycle            ! [.f.] .t.->recycle old stats from input file
logical lmerge              ! [.f.] .t.->merge secondary stats into main stats
logical lwritestat
logical lupdstat            ! [.t.] .t.->actually update the stats
logical lprthard            ! [.t.] .t.->activate printout of hard stats
logical lplot               ! [.t.] .t.->do plotting
logical lfixaxes            ! [.f.] .t.->keep axes scales constant
logical lfloatxaxis         ! [.f.] .t.->keep x-axes for bias from min to max for most cases
logical lwarning            ! [.t.] .t.->change axis colour to red if data outside bounds
logical lfrequencyaxis      ! [.f.] .t.->use frequency as vertical coordinate for IASI
logical loldrms             ! [.f.] .t.->mimic the old rmsstat behaviour
logical loverlay            ! [.f.] .t.->overlay plot with 2ndary stats
logical lstdev              ! [.f.] .t.->plot standard deviation instead of rms
logical lwhiskers           ! [.t.] .f.->plot box-and-whiskers over histograms
logical lasciidump          ! [.f.] .t.->output ascii dump of data
logical lbindump            ! [.f.] .t.->output binary dump of data
logical lodbstat            ! [.f.] .t.->stat.ref files are using ODB variables
logical lwrbufrtypes        ! [.t.] .f.->write odb types in output files
logical lsavemem            ! [.t.] .t.->save memory
logical lplotisol           ! [.t.] .f.->do not plot isolated levels (magics bug)
logical lplotbias           ! [.t.] .f.->do not plot bias correction curves
logical loghistogram        ! [.f.] .t.->use log scaling for histogram bar plots
logical ldatastream         ! [.f.] .t.->datastream@sat is available instead of scanline to determine NESDIS/EARS/.. data stream
logical lplotobs            ! [.f.] .f.->do not plot curves with observations
logical lplotairsbias       ! [.f.] .f.->do not plot airs bias correction curves
logical lplotiasibias       ! [.f.] .f.->do not plot iasi bias correction curves
logical lplothistbias       ! [.f.] .f.->do not plot bias correction histogram
logical lplotempty          ! [.f.] .t.->plot dataless plots
logical lrunningmean        ! [.f.] .t.->merge in new data values as a running mean
integer nstar               ! [60]  number of cycles used for estimating running mean
logical lslimsql            ! [.f.] .t.->use interrim-era reduced size sql
logical lera40              ! [.f.] .t.->use era40 ECMA sql
real humminlev              ! [70.] limit TEMP humidity from Surface to humminlev hPa
character*3 clayout         ! [A4] plot layout option in (A4,A3,EPS)
integer ndatabase           ! [1] 1 -> bufr codes used, 2 ->odb codes used
integer minpop              ! [3] min population required to plot rms/bias
integer iverb               ! [1] verbosity level in printouts
                                 ! 0=terse stage signalling
                                 ! 1=limited obs count & print diags
                                 ! 2=signal each obs
                                 ! 3=debugging of data contents
                                 ! 4=debugging of the gory details
integer imaxread              ! [999999999] max number of reports processed
integer idatecycle            ! yyyymmddhh of treated cycle
character(len=10) :: cobsformat      ! [unknown] obs format in bufr,cma,odb
character(len=6) :: odbfiletype   ! ECMA/CCMA/ODBCMP selector for ODB
real odsnorth            !  Area for ODS input file
real odssouth
real odseast
real odswest

logical lodswrite             ! write out ods-file if requested
logical lscatterwrite         ! write out scatterdata-file if requested
logical lgeowrite             ! write out geodata-file if requested
logical lhovwrite             ! write out hovdata-file if requested

logical lwmobufr              ! Use WMO BUFR definitions and identify this as version 3
logical laddglobal            ! If .T. also calculate global (called GLOBE) statistics when Nh.Tr.Sh is specified
logical lplotglobal           ! If .T. also plot global statistics when GLOBE statistics is available

integer odsflagfilter    ! Data flag for ODS input file


! ---- hard-coded parameters ----
integer :: jmaxsize=10000000                  ! max array size allowed
integer :: jbytpw=4                           ! number of bytes per word
real    :: rindef            ! undefined value, real (see iniglob)
integer :: nindef            ! undefined value, integer (see iniglob)
integer :: iunit          ! fortran unit for generic i/o
integer :: iunitairs      ! fortran unit for list of airs channels available
integer :: iunitiasi      ! fortran unit for list of iasi channels available
integer :: igeoid         ! fortran unit for the geoplot ascii file
!!!real    :: rindef=1.7E38     ! undefined value, real
!!!integer :: nindef=2147483647 ! undefined value, integer
integer :: igeop=62       ! fortran unit for geopoints
integer :: iodsstyle=63     ! fortran unit for iodsstyle file
integer :: iscatterid=64    ! fortran unit for scatterplot file
integer :: iundumpa=41      ! fortran unit for ascii dump
integer :: iundumpb=42      ! fortran unit for binary dump
integer, allocatable :: loffset(:)   ! offset wrt 1st channel/layer/level for the geoplots case 
real    :: ztiny            ! smallest real allowed as denominator
real    :: zhuge            ! big real used for min,max and plot boundaries

! ----- general-purpose data ----------
character (len=160), allocatable :: cval(:)  ! generic character array for i/o
logical lendfile             ! signals end of input file
real ztfirst,ztprev          ! first & previous timer value
real timhard,timsoft,timread,timdeco  ! total time spent in updhard,updsoft,
                                   !buread less buxtract,buxtract
! ----- MAGICS mysterious system variables -------
real mysegnr
integer lastsegment

end module globvar

!-----------------------------------------------------------------------


