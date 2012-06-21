!-----------------------------------------------------------------------

module stathard

! generic, hard-wired obs counters

integer, parameter :: nbfbk2=27  ! should be nbfbk in obsdata but $%!@ f90 won't
                                 ! use a parameter from another module...

integer ictchunk   ! number of i/o chunks
integer ictrep     ! number of reports
integer ictdata    ! number of data
integer ictact    ! number of active data
integer ictpas    ! number of passive data
integer ictrej    ! number of rejected data
integer ictblk    ! number of bklisted data
integer ictuse    ! number of used data (active, not rejected)
integer ictvqc    ! number of varQC-rejected data (active and rejected)
integer ictfai    ! number of failed data (non-blacklisted and rejected)
integer icthr     ! number with hr fbk
integer ictlr     ! number with lr fbk
integer ictnobox    ! reports with failed box parsing
integer ictitem(nbfbk2)      ! data items that are not indef (nbfbk in obsdata)
integer iorall(nbfbk2)      ! logical OR of all data (not meaningful for all)
integer ictstat(0:15)   ! counter of all datum status bit combinations

! stats stratified per (type,param,instrument) triplet
! (dynamically recorded in itpi table, but arrays are pre-dimensioned)
integer, parameter :: itpimax=1000 ! max number of t.p.i
integer inbtpi                     ! actual number of t.p.i
integer itpi(itpimax,3)            ! table of registered t.p.i codes :
integer :: idxtyp=1                   ! type
integer :: idxpar=2                   ! parameter
integer :: idxins=3                   ! instrument
integer, parameter :: itpictr=14   ! number of t.p.i counters
integer icttpi(itpimax,itpictr)    ! table of t.p.i counters
integer :: inumb=1                 ! total number of this tpi
integer :: ifbkhr=2                ! has hi.res feedback omb and oma
integer :: ifbklr=3                ! has all feedback including lores
integer :: iuse=10                 ! is used
integer :: iusehr=11               ! is used and has hr fbk
integer :: iuselr=12               ! is used and has lr fbk
integer :: ifai=4                  ! is failed
integer :: ifaihr=5                ! is failed and has hr fbk
integer :: iblk=6                  ! is blacklisted
integer :: iblkhr=7                ! is blacklisted and has hr fbk
integer :: ipas=8                  ! is passive
integer :: ipashr=9                ! is passive and has hr fbk
integer :: ivqc=13                 ! is varQC-rejected
integer :: ivqchr=14               ! is varQC-rejected and has hr fbk
real ztpista(itpimax,2,4)      ! global stats of hr departures per tpi
real ztpistuse(itpimax,2,4)      ! global stats of hr departures per used tpi
                             ! and the pointers in the stats:
integer :: idxomb=1          ! omb departure
integer :: idxoma=2          ! oma departure
integer :: idxmin=1          ! minimum
integer :: idxmax=2          ! maximum
integer :: idxavg=3          ! average
integer :: idxrms=4          ! rms average

end module stathard

!----------------------------------------------------------------------

 
