PROGRAM cmadiff
!-- A program to search and print differences among two given CMA-files
USE yomcmddr, only : NCD1TO, NCD1AL, NCD1RM
implicit none
integer, parameter :: maxdiffreps = 100000000
integer, parameter :: maxtoomanydiffs = 100
integer nargs, iargc
real(8), allocatable :: ddrs(:,:), report(:,:)
logical error
integer i, j, jchunk, ichunks, ireps, rc, idiffrep
integer io(2), info(256), retcode(2), concat(2)
integer numddrs(2), lenddrs(2), numreps(2), cmalen(2)
integer maxreplen(2), nchunks(2)
character(len=256) cmafile(2)

nargs = iargc()
if (nargs /= 2) then
  write(0,*)'Usage: cmadiff cmafile_1 cmafile_2'
  call exit(1)
endif

call obsproc_init(0, .FALSE.)

numddrs(:) = 0
lenddrs(:) = 0
numreps(:) = 0
cmalen(:) = 0
maxreplen(:) = 0
nchunks(:) = 0

error = .false.
do j=1,2
  concat(j) = 0
  call getarg(j, cmafile(j))
  call cma_open(io(j), trim(cmafile(j)), 'r', rc)
  if (rc /= 1) then
    write(0,*)'*** Error: Unable to open "'//trim(cmafile(j))//'" : rc=',rc
    error = .true.
    cycle
  endif
  call cma_info(io(j), info(1), size(info), rc)
  if (rc < 0) then
    write(0,*)'*** Error: Unable to get info from "'//trim(cmafile(j))//'" : rc=',rc
    error = .true.
    cycle
  endif
  numddrs(j) = info(1)
  lenddrs(j) = info(2)
  numreps(j) = info(3)
  cmalen(j) = info(4)
  maxreplen(j) = info(5)
  if (info(33) == 1) concat(j) = 1
  nchunks(j) = 0
  if (concat(j) == 1) nchunks(j) = info(34)
enddo

if (numddrs(1) /= numddrs(2)) then
  write(0,*)'*** Error: No. of DDRs mismatch : ',numddrs(:)
  error = .true.
endif

if (lenddrs(1) /= lenddrs(2)) then
  write(0,*)'*** Error:  DDR length mismatch : ',lenddrs(:)
  error = .true.
endif

if (numreps(1) /= numreps(2)) then
  write(0,*)'*** Error:  No. of reports mismatch : ',numreps(:)
  error = .true.
endif

if (cmalen(1) /= cmalen(2)) then
  write(0,*)'*** Error:  CMA length mismatch : ',cmalen(:)
  error = .true.
endif

if (maxreplen(1) /= maxreplen(2)) then
  write(0,*)'*** Warning:  Max report length mismatch : ',maxreplen(:)
!!  error = .true.
endif

if (concat(1) /= concat(2)) then
  write(0,*)'*** Error:  Concatenated file status mismatch : ',concat(:)
  error = .true.
endif

if (nchunks(1) /= nchunks(2)) then
  write(0,*)'*** Error:  No. of concatenated chunks mismatch : ',nchunks(:)
  error = .true.
endif

if (error) call exit(2)


ichunks = 1
if (concat(1) == 1) ichunks = nchunks(1)

error = .false.
allocate(ddrs(lenddrs(1),2))
LOOP: do jchunk=1,ichunks
  if (error) exit LOOP

  write(0,*)'Processing chunk#',jchunk,' of ',ichunks,' ...'

  do j=1,2
    call cma_get_ddrs(io(j), ddrs(1,j), lenddrs(j), rc)
    if (rc /= lenddrs(j)) then
      write(0,*)'*** Error: Unable to fetch ddrs from "'//trim(cmafile(j))//'" : rc=',rc
      error = .true.
      cycle LOOP
    endif
  enddo

  call diffit(0, 'DDRS', 1, ddrs, lenddrs(1), lenddrs(1), rc)

  if (rc > 0) then
    write(0,*)'*** Warning: There were ',rc,' differences in DDRs, chunk#',jchunk
!    error = .true.
!    cycle LOOP
  endif

  do j=1,2
    numreps(j) = ddrs(NCD1TO, j)
    cmalen(j)  = ddrs(NCD1AL, j)
    maxreplen(j) = ddrs(NCD1RM, j)
  enddo

  write(0,*)'DDRs ok! ',numreps(:),cmalen(:),maxreplen(:)

  if (numreps(1) /= numreps(2)) then
    write(0,*)'*** Error:  No. of reports mismatch : ',numreps(:)
    error = .true.
  endif

  if (cmalen(1) /= cmalen(2)) then
    write(0,*)'*** Error:  CMA length mismatch : ',cmalen(:)
    error = .true.
  endif

  if (maxreplen(1) /= maxreplen(2)) then
    write(0,*)'*** Warning:  Max report length mismatch : ',maxreplen(:)
    !!  error = .true.
  endif

  if (error) cycle LOOP

  allocate(report(maxval(maxreplen(:)), 2))
  ireps = numreps(1)

  write(0,*)'No. of reports to be scanned : ',ireps

  idiffrep = 0
  do i=1,ireps
    do j=1,2
      call cma_get_report(io(j), report(1,j), size(report, dim=1), retcode(j))
    enddo

    if (retcode(1) /= retcode(2)) then
      write(0,*)'*** Error:  In report#', i, ' a retcode mismatch : ',retcode(:)
      error = .true.
    endif

    if (error) cycle LOOP
    
    call diffit(0, 'REPORT', i, report, size(report, dim=1), retcode(1), rc)

    if (rc > 0) then
      idiffrep = idiffrep + 1
!      error = (rc >= maxtoomanydiffs .or. idiffrep >= maxdiffreps)
      error = (idiffrep >= maxdiffreps)
    endif

    if (error) cycle LOOP
  enddo

  deallocate(report)
enddo LOOP

if (error) call exit(3)

call exit(0)

END PROGRAM cmadiff

SUBROUTINE diffit(kout, cdname, kindex, pdata, klda, kdata, kretcode)
USE yomcmhdr, only : NCMOTP, NCMOCH, NCDTBP ,NCDTOC, NCMONM
implicit none
integer, intent(in)  :: kout, kindex, kdata, klda
integer, intent(out) :: kretcode
character(len=*), intent(in)  :: cdname
real(8), intent(in) :: pdata(klda,2)
character(len=1) star
integer k, iobt, icdt, icmoch, iseqno

kretcode = 0
do k=1,kdata
  if (pdata(k,1) /= pdata(k,2)) kretcode = kretcode + 1
enddo

if (kretcode > 0) then
  if (cdname == 'REPORT') then
    iobt   = pdata(NCMOTP,1)
    icmoch = pdata(NCMOCH,1)
    icdt = IBITS(ICMOCH,NCDTBP,NCDTOC)
    iseqno = pdata(NCMONM,1)
    write(kout,1001) kretcode,' diffs found in '//trim(cdname)//'# ',kindex, &
                     iobt, icdt, iseqno
  else
    write(kout,1001) kretcode,' diffs found in '//trim(cdname)//'# ',kindex
  endif
  do k=1,kdata
    if (pdata(k,1) /= pdata(k,2)) then
      star = '*'
    else
      star = ' '
    endif
    if (star == '*') then
      write(kout,1000) k, star, pdata(k,:)
    endif
  enddo
 1000 format(' Word#',i5,2x,a1,2x,2g25.15)
 1001 format(i5,a,i7,:," : obstype=",i5,", codetype=",i5," : sequence# ",i12)
endif

END SUBROUTINE diffit
