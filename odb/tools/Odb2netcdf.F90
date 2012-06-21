PROGRAM Odb2netcdf
USE PARKIND1  ,ONLY : JPIM     ,JPRB
use odb_module
implicit none
INTEGER(KIND=JPIM) :: myproc, nproc, jp, h, npools, narg, rc, j, jlst
INTEGER(KIND=JPIM) :: ipoolno, nviews
INTEGER(KIND=JPIM), allocatable :: pool_list(:)
logical, allocatable :: LL_poolmask(:)
character(len=256) dbname, jobid
character(len=256), allocatable :: viewname(:)
character(len=256), allocatable :: carg(:)
INTEGER(KIND=JPIM), external :: iargc
logical LLerror

rc = ODB_init(myproc=myproc, nproc=nproc)

narg = iargc()
allocate(carg(0:narg))
do j=0,narg
  call getarg(j, carg(j))
enddo
allocate(viewname(narg))  ! theoretically can't have more than this many views !
jlst= 0
allocate(pool_list(narg)) ! theoretically can't have more than this many pools !

LLerror = .FALSE.

dbname=' '
call codb_getenv('ODB_NETCDF_JOBID', jobid)
nviews=0

j = 1
do while (j <= narg)
  if(carg(j) == '-l' .AND. j < narg) then
     dbname = carg(j+1)
     j = j + 1
  elseif(carg(j) == '-p' .AND. j < narg) then
     read(carg(j+1),*) ipoolno
     if (ipoolno == -1 .or. ipoolno > 0) then
       jlst = jlst + 1
       pool_list(jlst) = ipoolno
     endif
     j = j + 1
  elseif(carg(j) == '-j' .AND. j < narg) then
     jobid = carg(j+1)
     call codb_putenv('ODB_NETCDF_JOBID='//trim(jobid))
     j = j + 1
  elseif(carg(j) == '-v' .AND. j < narg) then
     nviews = nviews + 1
     viewname(nviews) = carg(j+1)
     j = j + 1
  else
    if (myproc == 1) write(0,*) '***Error: Unrecognized arg#',j,' "'//trim(carg(j))//'"'
    LLerror = .TRUE.
  end if
  j = j + 1
end do ! do while (j <= narg)

LLerror = LLerror .OR. (dbname == ' ') .OR. (nviews == 0)

if (LLerror) then
  write(0,*)'Usage: '//trim(carg(0))
  write(0,*)'       -l database_name'
  write(0,*)'       -v view_name     ; SQL- or table-name; should appear one or more times'
  write(0,*)'      [-p pool_number]  ; the default=-1 i.e. all available pools; can be supplied many times'
  write(0,*)'      [-j jobid]        ; passed to ODB_NETCDF_JOBID, if given'
!!  write(0,*)'      [-m merge_option] ; future extension for merging results'
  CALL ODB_abort('odb2netcdf', 'Invalid command line args')
endif

deallocate(carg)

h = ODB_open(trim(dbname), 'READONLY', npools)

!!write(0,*)myproc,': npools, jlst, pool_list(1:jlst)=',npools, jlst, pool_list(1:jlst)

allocate(LL_poolmask(npools))
if (jlst == 0) then
!-- by default all pools
  LL_poolmask(:) = .TRUE. ! i.e. process ALL pools
else if (ANY(pool_list(1:jlst) == -1)) then
  LL_poolmask(:) = .TRUE. ! i.e. process ALL pools
else
!-- be more selective
  LL_poolmask(:) = .FALSE. ! i.e. do NOT process any pools by default
  do j=1,jlst
    if (pool_list(j) >= 1 .AND. pool_list(j) <= npools) then
      LL_poolmask(pool_list(j)) = .TRUE.
    endif
  enddo
endif
if (allocated(pool_list)) deallocate(pool_list)

!-- release unused pools (meaningful for I/O-method=4)
do jp=myproc,npools,nproc
  if (.not.LL_poolmask(jp)) rc = ODB_release(h, poolno=jp)
enddo

do jp=myproc,npools,nproc
!!  write(0,*)myproc,': jp, LL_poolmask(jp)=',jp, LL_poolmask(jp)
  if (.not.LL_poolmask(jp)) cycle
  do j=1,nviews
!!    write(0,*)myproc,': jp, j, viewname(j)=',jp, j, trim(viewname(j))
    rc = ODB_to_netcdf(h, viewname(j), poolno=jp)
  enddo
  ! The following reverts to ODB_swapout(h,'*',poolno=jp) if not I/O-method=4
  rc = ODB_release(h, poolno=jp)
enddo

if (allocated(viewname)) deallocate(viewname)
if (allocated(LL_poolmask)) deallocate(LL_poolmask)

rc = ODB_close(h)
rc = ODB_end()

END PROGRAM Odb2netcdf
