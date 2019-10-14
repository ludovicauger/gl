program obstat

!     Calculate statistics of observation feedback data.
!       Read and decode data from feedback file,
!       Pass it through a filter to a statistics calculation,
!       Aggregate statistics,
!       Print & Plot them.
!                             First version:         F.Bouttier ECMWF July 98
!                             Updated for ODB:       ECMWF and CNRM 2002

!   Global variables

use globvar
use bufrvar
use obsdata
use stathard
use msgpass
use statsoft
use mpl_module

implicit none

!   Local variables

integer ifbHandle,k1,k2,k3,ictread,iret
logical lrecysave
real ztime,ztot
character (len=8)  :: cdate
character (len=10) :: ctime

integer :: ij, ik, js


!    Initializations

call mpl_init(koutput=1)
iret = ODB_init(myproc=myproc, nproc=nproc)

if (myproc == 1) then
  print*,' Welcome to Obstat, the obs statistics calculation'
  call date_and_time(cdate,ctime)
  print*,'obstat: initial date and UTC time: ',cdate,' ',ctime
  print*,' '
endif


call iniglob              ! set program global parameters & obs data structure
call inigene              ! setup general preferences
call inibufr              ! setup bufr/odb/cma codes
call inihard              ! preset hard stats

! If a second set (overlay) statistics is requested, read in soft stats

if (cstat2Fname/='none') then
  print*,'obstat: Load auxiliary stats first'
  lrecysave=lrecycle           ! temporarily force recycling of the auxil stats
  lrecycle=.true.
  call inisoft(cstat2Fname)    ! load auxiliary stats into main soft arrays
  call copysoft                ! move soft arrays into auxiliary arrays
  lrecycle=lrecysave
else
  loverlay=.false.             ! security
endif


call inisoft(cstatinFname)            ! define and preset soft stats

! Merge soft stats with auxiliary stat, i.e. to accumulate statistics for
!  several cycles/files 

if (lmerge) call mergesoft(.true.)

!  Check consistency of main & overlay stats

if (loverlay) call mergesoft(.false.)

!  select stat blocks to plot. the selected stat blocks are those provided in the 
!  user stat.ref (in dobstat script)

if (lfilter) call mergesoft(.false.)


! Open BUFR or CMA files if obstat is going to update statistics. 
! ODB database is opened in odbread.F90

WRITE(*,*)   "OBSFORMAT=",cobsformat

if (lupdstat) then
  select case (cobsformat)
    case('BUFR')
      call buopen(cfbFname,ifbHandle) ! open BUFR file
    case('ODB')
      ! setup ODB access is done in odbread.F90
    case('USER')
      ! setup USER access is done in user_data_read.F90
    case('CMA')
      call inicma(cfbFname,ifbHandle) ! open and read CMA file
    case default
      call abor1('obstat: illegal obs format')
  end select

! BUFR:    scan the file for data. Read and process one message per call.
! ODB/CMA: read and process one pool of CMA/ODB data per call.


  !Way of speeding the computation of statistics by restricting loops to active statblocks
  nbactive_statblocks=insdef
  do js=1, insdef
    active_statblocks(js)=js
  enddo

  if (cobsformat=='ODB' .and. (odbfiletype=='MFB' .or. odbfiletype=='OFB')) then
    call odb2read(imaxread)
  elseif (cobsformat=='ODB') then
    call odbread(imaxread)
  elseif (cobsformat=='USER') then
    call user_data_read(imaxread)
  else
    ictread=0
    do
      ictread=ictread+1
      if (iverb>1) print*,'obstat: read no.',ictread
      select case (cobsformat)
        case('BUFR')
          call buread(ifbHandle)
        case('CMA')
          call cmaread(ifbHandle)
      end select
      if (lendfile) exit

      if (lprthard) call updhard
      call updsoft

      if ((iverb>3).and.(iverb/=7)) &
        call abor1('obstat: abort to avoid huge printout (iverb>3)')
      if (ictread==imaxread) exit
    enddo
    print*,'obstat: number of reads=',ictread
  endif

endif

!    Print & plot statistics

! Diagnostic output only produced on request

if ((iverb>1).or.lprthard) call prthard

! Message pass stat & pop by accumulation

if (lupdstat .and. nproc > 1) call mpsoft()

! Write ASCII text files with the statistics for the data in the file

call writesoft(.false.)

! Plot MAGICS graphical representation of the statistics

if (lplot) call plotsoft

if (lasciidump.or.lbindump) close(45)   ! close asciidump.txt and
                                        ! bindump.bin

!    Print timings

if (iverb>0) then
  call date_and_time(cdate,ctime)
  print*,'obstat: timer output at date and UTC time: ',cdate,' ',ctime
  !    Note that system_clock data is unreliable if any timing step took
  !    more that k3/k2 seconds (88 seconds on SGI)
  !    This is likely to be the case for the apparent total elapsed time.
  call system_clock(k1,k2,k3)
  if (k3/=0) then
    ztime=float(k1)/float(k2)
  else
    ztime=0.
  endif
  print*,'obstat: initial, final clock values=',ztfirst,ztime
  if (ztime<ztfirst) ztime=ztime+float(k3)/float(k2)
  print*,'obstat: apparent total elapsed time from system clock=',ztime-ztfirst
  ztot=timhard+timsoft+timread+timdeco+ztiny
  print*,'obstat: timer hardstat=',timhard,'    (',timhard/ztot*100.,'% )'
  print*,'obstat: timer softstat=',timsoft,'    (',timsoft/ztot*100.,'% )'
  print*,'obstat: timer obsread=',timread,'    (',timread/ztot*100.,'% )'
  print*,'obstat: timer obsdecode=',timdeco,'    (',timdeco/ztot*100.,'% )'
  print*,'obstat: untimed=',ztime-ztfirst-timhard-timsoft-timread-timdeco
endif

if (myproc==1) then
  call date_and_time(cdate,ctime)
  print*,'obstat: final date and UTC time: ',cdate,' ',ctime
endif

iret = ODB_end()
call mpl_end()

end
