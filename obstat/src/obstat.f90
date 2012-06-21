program obstat

!     Calculate statistics of observation feedback data.
!       Read and decode data from feedback file,
!       Pass it through a filter to a statistics calculation,
!       Aggregate statistics,
!       Print & Plot them.
!                                                    F.Bouttier ECMWF July 98
!   Global variables
use globvar
use bufrvar
use obsdata
use stathard
implicit none
!   Local variables
integer ifbHandle,k1,k2,k3,ictread
logical lrecysave
real ztime,ztot
character (len=8) :: cdate
character (len=10) :: ctime

!    Initializations

print*,' Welcome to Obstat, the obs statistics calculation'
call date_and_time(cdate,ctime)
print*,'obstat: initial date and UTC time: ',cdate,' ',ctime
print*,' '

call iniglob              ! set program global parameters & obs data structure
call inigene              ! setup general preferences
call inibufr              ! setup bufr/odb/cma codes
call inihard              ! preset hard stats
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
print*,'obstat: Load main soft stats'
call inisoft(cstatinFname)    ! define and preset soft stats
if (lmerge) call mergesoft(.true.)    ! merge soft stats with auxiliary stats
if (loverlay) call mergesoft(.false.) ! check consistency of main & aux stats
if (lupdstat) then
  if (.not.lodb) then
    call buopen(cfbFname,ifbHandle)   ! open input feedback file
  else
    call iniodb(ifbHandle)    ! setup ODB access
  endif
endif

!    Scan file for data, or compute statistics on ODB.

ictread=0
if (lupdstat.and..not.lodb) then
  do
    ictread=ictread+1
       ! customize this line to see the gory details of a report
       ! if (ictread==2) iverb=5
    if (iverb>1) print*,'obstat: read no.',ictread
    call buread(ifbHandle)
    if (lendfile) exit
      !if (ictread==2282) iverb=2
    call updhard
    call updsoft
       !if (ictread==467) stop
       !if (iverb>2) call prtobs(zfbk,nbdata,nfbkdim,nbfbk)
    if ((iverb>3).and.(iverb/=7)) &
      call abor1('obstat: abort to avoid huge printout (iverb>3)')
    if (ictread==imaxread) exit
  enddo
  print*,'obstat: number of reads=',ictread
endif

! for ODB, no need to loop, data can be got globally.
if (lupdstat.and.lodb) then
  call odbread(ifbHandle)
  call updhard
  call updsoft
endif

!    Print & plot statistics

if ((iverb>1).or.lprthard) call prthard
!if (iverb>0) call writesoft(.true.)  ! human-readable printout
call writesoft(.false.)
if (lplot) call plotsoft

if (lasciidump) close(45)   ! close asciidump.txt
if (lbindump) close(45)     ! close bindump.bin

!    Print timings

if (iverb>0) then
  call date_and_time(cdate,ctime)
  print*,'obstat: timer output at date and UTC time: ',cdate,' ',ctime
  !    Note that system_clock data is unreliable if any timing step took
  !    more that k3/k2 seconds (88 seconds on SGI)
  !    This is likely to be the case for the apparent total elapsed time.
  call system_clock(k1,k2,k3)
  ztime=0. ; if (k3/=0) ztime=float(k1)/float(k2)
  print*,'obstat: initial, final clock values=',ztfirst,ztime
  if (ztime<ztfirst) ztime=ztime+float(k3)/float(k2)
  print*,'obstat: apparent total elapsed time from system clock=',ztime-ztfirst
  ztot=zthard+ztsoft+ztburd+ztbuxt+ztiny
  print*,'obstat: timer hardstat=',zthard,'    (',zthard/ztot*100.,'% )'
  print*,'obstat: timer softstat=',ztsoft,'    (',ztsoft/ztot*100.,'% )'
  print*,'obstat: timer bufrread=',ztburd,'    (',ztburd/ztot*100.,'% )'
  print*,'obstat: timer buxtract=',ztbuxt,'    (',ztbuxt/ztot*100.,'% )'
  print*,'obstat: untimed=',ztime-ztfirst-zthard-ztsoft-ztburd-ztbuxt
endif
call date_and_time(cdate,ctime)
print*,'obstat: final date and UTC time: ',cdate,' ',ctime
stop
end
!----------------------------------------------------------------------
