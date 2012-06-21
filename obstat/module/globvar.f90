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
logical lrecycle            ! [.f.] .t.->recycle old stats from input file
logical lmerge              ! [.f.] .t.->merge secondary stats into main stats
logical lupdstat            ! [.t.] .t.->actually update the stats
logical lprthard            ! [.t.] .t.->activate printout of hard stats
logical lplot               ! [.t.] .t.->do plotting
logical lfixaxes            ! [.f.] .t.->keep axes scales constant
logical loldrms             ! [.f.] .t.->mimic the old rmsstat behaviour
logical loverlay            ! [.f.] .t.->overlay plot with 2ndary stats
logical lstdev              ! [.f.] .t.->plot standard deviation instead of rms
logical lasciidump          ! [.f.] .t.->output ascii dump of data
logical lbindump            ! [.f.] .t.->output binary dump of data
logical lodb                ! [.f.] .t.->replace BUFR cracking by ODB access
character*3 clayout         ! [A4] plot layout option in (A4,A3,EPS)
integer minpop              ! [3] min population required to plot rms/bias
integer iverb               ! [1] verbosity level in printouts
                                 ! 0=terse stage signalling
                                 ! 1=limited obs count & print diags
                                 ! 2=signal each obs
                                 ! 3=debugging of data contents
                                 ! 4=debugging of the gory details
integer imaxread              ! [999999999] max number of reports processed

! ---- hard-coded parameters ----
integer :: jmaxsize=10000000                  ! max array size allowed
integer :: jbytpw=4                           ! number of bytes per word
real    :: rindef=1.7E38     ! undefined value, real
integer :: nindef=2147483647 ! undefined value, integer
integer :: iunit=67       ! fortran unit for i/o
integer :: igeop=62       ! fortran unit for geopoints
integer :: iundumpa=41       ! fortran unit for ascii dump
integer :: iundumpb=42       ! fortran unit for binary dump
real    :: ztiny            ! smallest real allowed as denominator
real    :: zhuge            ! big real used for min,max and plot boundaries

! ----- general-purpose data ----------
character (len=80), allocatable :: cval(:)  ! generic character array for i/o
logical lendfile             ! signals end of input file
real ztfirst,ztprev          ! first & previous timer value
real zthard,ztsoft,ztburd,ztbuxt   ! total time spent in updhard,updsoft,
                                   !buread less buxtract,buxtract

end module globvar
!-----------------------------------------------------------------------
