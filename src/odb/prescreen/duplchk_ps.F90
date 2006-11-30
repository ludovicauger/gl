SUBROUTINE duplchk_ps

USE PARKIND1  ,ONLY : JPIM     ,JPRB

!== Various duplicate checks for PRESCREEN purposes only ==

USE odb
USE odbutil, only : ODB_varindex, ODB_duplchk
USE odbmp, only : ODBMP_sync, ODBMP_myproc, ODBMP_nproc

implicit none

INTEGER(KIND=JPIM) :: nrows, nra, ncols, nsize, ndupl, j, iseqno
INTEGER(KIND=JPIM) :: ip_date, ip_time, ip_msec, icount
INTEGER(KIND=JPIM) :: ip_sensor, ip_satid, ip_seqno, ip_dupl, ip_lat, ip_lon
INTEGER(KIND=JPIM) :: iret, ihandle, myproc, nproc
INTEGER(KIND=JPIM), parameter :: nmax = 20
INTEGER(KIND=JPIM) :: itol(nmax)
REAL(KIND=JPRB)    :: dtol(nmax), eps
INTEGER(KIND=JPIM) :: idx(nmax)
character(len=64) :: cnames(nmax), cview
logical LLenforce
INTEGER(KIND=JPIM), allocatable :: dupidx(:)
INTEGER(KIND=JPIM), allocatable :: ivec(:,:)
REAL(KIND=JPRB), allocatable :: dvec(:,:)
logical, allocatable :: LLcolput(:)
INTEGER(KIND=JPIM),external :: getactivedb
!==INTEGER_M,external :: getpid
ihandle = getactivedb()

LLenforce = .FALSE.
myproc = ODBMP_myproc
nproc = ODBMP_nproc

!== Every processor must be ready for this

CALL ODBMP_sync()

!*** (1) Eliminate exactly the same daystamps across processors

if (myproc == 1) write(0,*)'=== Time-duplicate elimination ==='

cview = 'duplchk_ps_1'

CALL addviewdb(cview, LLenforce, iret)

ip_satid  = 1
ip_sensor = 2
ip_date   = 3
ip_time   = 4
ip_msec   = 5

ip_seqno  = 6
ip_dupl   = 7

nsize = 7

cnames(ip_satid)  = 'satid@hdr'
cnames(ip_sensor) = 'sensor@hdr'
cnames(ip_date)   = 'date@hdr'
cnames(ip_time)   = 'time@hdr'
cnames(ip_msec)   = 'msec@hdr'

cnames(ip_seqno)  = 'seqno@hdr'
cnames(ip_dupl)   = 'duplseqno_1@hdr'

iret = ODB_varindex(ihandle, cview, cnames(1:nsize), idx(1:nsize))

if (myproc == 1) then
  do j=1,nsize
    write(0,'(i5," : ",2i5,2x,a)') myproc,j,idx(j),trim(cnames(j))
  enddo
endif

iret = ODB_select(ihandle, cview, nrows, ncols, nra=nra, poolno=-1, &
                  replicate_PE = -1)

if (myproc == 1) then
  write(0,*) myproc,': nrows, ncols, nra =',nrows, ncols, nra
endif

allocate(ivec(nra,0:ncols))

iret = ODB_get(ihandle, cview, ivec, nrows, poolno=-1)

nsize = 5

itol(ip_satid)  = 0 ! 'satid@hdr'
itol(ip_sensor) = 0 ! 'sensor@hdr'
itol(ip_date)   = 0 ! 'date@hdr'
itol(ip_time)   = 0 ! 'time@hdr'
itol(ip_msec)   = 0 ! 'msec@hdr'

allocate(dupidx(nrows))
dupidx(:) = 0

ndupl = ODB_duplchk(&
   ivec(:,1:ncols), nrows, ncols, nsize,&
   idx(1:nsize), itol(1:nsize), dupidx)

icount = 0
do j=1,nrows
  if (dupidx(j) > 0 .and. dupidx(j) <= nrows) then
    iseqno = ivec(dupidx(j),idx(ip_seqno)) ! Get 'seqno@hdr' it is duplicate with
    ivec(j,idx(ip_dupl)) = iseqno          ! Update its 'duplseqno_1@hdr'
    icount = icount + 1
  endif
enddo

deallocate(dupidx)

write(0,*) myproc,': Case#1 : No. of time-duplicates = ',ndupl,icount

allocate(LLcolput(ncols))
LLcolput(:) = .FALSE.
LLcolput(idx(ip_dupl)) = .TRUE.  ! Update 'duplseqno_1@hdr'

iret = ODB_put(ihandle, cview, ivec, nrows, poolno=-1, &
               colput=LLcolput)

deallocate(LLcolput)
deallocate(ivec)

iret = ODB_cancel(ihandle, cview, poolno=-1)

!
!***    (2) Eliminate nearly the same obs
!

eps = 0.05d0
if (myproc == 1) write(0,'(a,f12.5)') &
  '=== (lat,lon)-duplicate elimination : eps =',eps

cview = 'duplchk_ps_2'

CALL addviewdb(cview, LLenforce, iret)

ip_satid  = 1
ip_sensor = 2
ip_lat    = 3
ip_lon    = 4

ip_seqno  = 5
ip_dupl   = 6

nsize = 6

cnames(ip_satid)  = 'satid@hdr'
cnames(ip_sensor) = 'sensor@hdr'
cnames(ip_lat)    = 'lat@hdr'
cnames(ip_lon)    = 'lon@hdr'

cnames(ip_seqno)  = 'seqno@hdr'
cnames(ip_dupl)   = 'duplseqno_1@hdr'

iret = ODB_varindex(ihandle, cview, cnames(1:nsize), idx(1:nsize))

if (myproc == 1) then
  do j=1,nsize
    write(0,'(i5," : ",2i5,2x,a)') myproc,j,idx(j),trim(cnames(j))
  enddo
endif

iret = ODB_select(ihandle, cview, nrows, ncols, nra=nra, poolno=-1, &
                  replicate_PE = -1)

if (myproc == 1) then
  write(0,*) myproc,': nrows, ncols, nra =',nrows, ncols, nra
endif

allocate(dvec(nra,0:ncols))

iret = ODB_get(ihandle, cview, dvec, nrows, poolno=-1)

nsize = 4

dtol(ip_satid)  = 0   ! 'satid@hdr'
dtol(ip_sensor) = 0   ! 'sensor@hdr'
dtol(ip_lat)    = eps ! 'lat@hdr'
dtol(ip_lon)    = eps ! 'lon@hdr'

allocate(dupidx(nrows))
dupidx(:) = 0

ndupl = ODB_duplchk(&
   dvec(:,1:ncols), nrows, ncols, nsize,&
   idx(1:nsize), dtol(1:nsize), dupidx)

icount = 0
do j=1,nrows
  if (dupidx(j) > 0 .and. dupidx(j) <= nrows) then
    iseqno = dvec(dupidx(j),idx(ip_seqno)) ! Get 'seqno@hdr' it is duplicate with
    dvec(j,idx(ip_dupl)) = -abs(iseqno)    ! Update its 'duplseqno_1@hdr'
    icount = icount + 1
  endif
enddo

deallocate(dupidx)

write(0,*) myproc,': Case#2 : No. of (lat,lon)-duplicates = ',ndupl,icount

allocate(LLcolput(ncols))
LLcolput(:) = .FALSE.
LLcolput(idx(ip_dupl)) = .TRUE.  ! Update 'duplseqno_1@hdr'

iret = ODB_put(ihandle, cview, dvec, nrows, poolno=-1, &
               colput=LLcolput)

deallocate(LLcolput)
deallocate(dvec)

iret = ODB_cancel(ihandle, cview, poolno=-1)

END SUBROUTINE duplchk_ps
