!-----------------------------------------------------------------------
module globvar                        ! global variables

! ---- namelist variables ---
character*80 ctitle         ! [untitled] Global plot title
character*4 cexpver         ! [untitled] Experiment version 
character*4 cstream         ! [untitled] Experiment stream 
character*2 cclass          ! [untitled] Experiment class 
character*100 cfbFname      ! [fbconv] File of input feedback data
character*100 cuserFname    ! [] File of input with user defined format
character*100 cstatoutFname ! [stat.out] output file for stats
character*100 cstatinFname  ! [stat.in] primary stat input file
character*100 cstat2Fname   ! [none] secondary stat input file
character*100 cgenecfgFname ! [general.cfg] config file with general definitions
character*100 ccodecfgFname ! [bufrcodes.cfg] config file defining fbk encoding
character*100 cuserFbInterface ! [data_interface] interface between obstat and user input feedback 
character*20 ctovsornot     ! [not_tovs] to cater for studid Graeme fix
character*20 cstatfilter    ! [none] used to perform statblocks filtering when a transition
                            ! is needed from a statdef version to another (apply when the differences are significant)
logical lrecycle            ! [.f.] .t.->recycle old stats from input file
logical lmerge              ! [.f.] .t.->merge secondary stats into main stats
logical lfilter             ! [.f.] .t.->select stat blocks to plot
logical lwritestat
logical lupdstat            ! [.t.] .t.->actually update the stats
logical lupdsoft            ! [.t.] .t.->actually produce soft stats
logical lprthard            ! [.t.] .t.->activate printout of hard stats
logical lscaling            ! [.t.] .t.->activate scaling of values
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
logical lplotcrisbias       ! [.f.] .f.->do not plot cris bias correction curves
logical lplothistbias       ! [.f.] .f.->do not plot bias correction histogram
logical lplotempty          ! [.f.] .t.->plot dataless plots
logical lrunningmean        ! [.f.] .t.->merge in new data values as a running mean
integer nstar               ! [60]  number of cycles used for estimating running mean
logical lslimsql            ! [.f.] .t.->use interrim-era reduced size sql
logical lera40              ! [.f.] .t.->use era40 ECMA sql
logical lalldata            ! [.f.] .t.->produce statistics for all data in the feedback file
logical lgenopt             ! [.t.] .t.->produce generic plotting option files for output statistics
logical lalarm              ! [.t.] .t.->switch on the production of statistics to be checked by the alarm system
logical lminute             ! [.t.] .t.->use time steps as minutes instead of hours
logical lwrsoftdefk8        ! [.t.] .t.->write out stat blocks definition for statkind=8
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
integer hsris_plot            ! HSRIS (AIRS/IASI) plot type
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

logical lcoverage             ! produce input ascii files for data coverage maps

logical lgeogrib_norm         ! if .T. high resolution gribs are not normalized (to be done by obstat script at the
                              ! end of the period)

logical lgrib_chan_split      ! if .T. split output gribs by channels

logical lnanqcheck                 ! with this option unrealistic values will be filtered
                              ! this option is slow but can solve the problem when a real overflow happens (SIGFPE)
                              ! such overflow might happen when odb column are not well initialazed

logical lwmobufr              ! Use WMO BUFR definitions and identify this as version 3
logical laddglobal            ! If .T. also calculate global (called GLOBE) statistics when Nh.Tr.Sh is specified
logical lplotglobal           ! If .T. also plot global statistics when GLOBE statistics is available
logical hsris_band_split      ! if .T. split HSRIS into 4 spectral bands (LW,O3,WV and SW)

integer odsflagfilter    ! Data flag for ODS input file
integer period_4d        ! period 4d-var
integer window_length_4d ! 4d-var total window length
integer window_offset_4d ! 4d-var offset time
integer gpsvertbin      ! vertical bins for GPSRO


! ---- hard-coded parameters ----
integer :: jmaxsize=10000000                  ! max array size allowed
integer :: maxstats=3000                      ! max number of stat blocks
integer :: jbytpw=4                           ! number of bytes per word
real    :: rindef            ! undefined value, real (see iniglob)
integer :: nindef            ! undefined value, integer (see iniglob)
integer :: iunit          ! fortran unit for generic i/o
integer :: iunitairs      ! fortran unit for list of airs channels available
integer :: iunitiasi      ! fortran unit for list of iasi channels available
integer :: iunitcris      ! fortran unit for list of cris channels available
integer :: igeoid         ! fortran unit for the geoplot ascii file
!!!real    :: rindef=1.7E38     ! undefined value, real
!!!integer :: nindef=2147483647 ! undefined value, integer
integer :: igeop=62       ! fortran unit for geopoints
integer :: iodsstyle=63     ! fortran unit for iodsstyle file
integer :: iscatterid=64    ! fortran unit for scatterplot file
integer :: iundumpa=41      ! fortran unit for ascii dump
integer :: iundumpb=42      ! fortran unit for binary dump
integer :: iretable=340     ! fortran unit for reduced gaussian grid containing the nbre of longitudes
integer :: iuscat=640       ! fortran unit for scatter data
integer :: iualarm=642      ! fortran unit for alarm stat file
integer :: iunitparams=650  ! fortran unit for additional obstat parameters
integer :: iunitflags=651   ! fortran unit for additional obstat flags
integer :: iunituserinterface=652  ! fortran unit for user fb data interface 
integer, allocatable :: loffset(:)   ! offset wrt 1st channel/layer/level for the geoplots case 
real    :: ztiny            ! smallest real allowed as denominator
real    :: zhuge            ! big real used for min,max and plot boundaries

integer :: nbr_fcdepar=19       ! number of forecast departure steps`

! ----- general-purpose data ----------
character (len=160), allocatable :: cval(:)  ! generic character array for i/o
character (len=10) :: user_fb_form        ! form (binary && ascii) of user feedback data
character (len=160):: user_fb_format      ! format of user feedback data
logical lendfile             ! signals end of input file
logical lnetcdf              ! produce gridded statistics in NetCDF format
real ztfirst,ztprev          ! first & previous timer value
real timhard,timsoft,timread,timdeco  ! total time spent in updhard,updsoft,
                                   !buread less buxtract,buxtract
real user_fb_missing
! ----- MAGICS mysterious system variables -------
real mysegnr
integer lastsegment

end module globvar

!-----------------------------------------------------------------------


