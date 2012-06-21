PROGRAM bigdiff
!-- A program to re-create CMA-file(s) in a sorted order
USE yomcmddr, only : NCD1TO, NCD1AL, NCD1RM
USE yomcmhdr, only : NCMONM
USE odbsort, only : keysort
implicit none
integer nargs, iargc
integer, allocatable :: keys(:,:), idx(:)
real(8), allocatable :: ddrs(:), report(:), robsar(:)
logical error
integer i, j, jchunk, ichunks, ireps, rc, jr, jot
integer io, info(256), retcode, concat, iseqno, ilen
integer numddrs, lenddrs, numreps, cmalen, matched
integer maxreplen, nchunks, nmatch, ndiff
integer totreps, nother, totreplen
character(len=256) cmafile
character(len=256), allocatable :: otherfile(:)

nargs = iargc()
if (nargs < 2) then
  write(0,*)'Usage: bigdiff target_cmafile other_cmafile(s)'
  call exit(1)
endif
call getarg(1, cmafile)
write(0,*)'cmafile=',trim(cmafile)
nother = nargs - 1
allocate(otherfile(nother))
do j=1,nother
  call getarg(j+1,otherfile(j))
  write(0,*)'otherfile(j)=',trim(otherfile(j))
enddo

call obsproc_init(0, .FALSE.)

numddrs = 0
lenddrs = 0
numreps = 0
cmalen = 0
maxreplen = 0
nchunks = 0

error = .false.
concat = 0
call cma_open(io, trim(cmafile), 'r', rc)
if (rc /= 1) then
  write(0,*)'*** Error: Unable to open "'//trim(cmafile)//'" : rc=',rc
  error = .true.
  goto 1999
endif
call cma_info(io, info(1), size(info), rc)
if (rc < 0) then
  write(0,*)'*** Error: Unable to get info from "'//trim(cmafile)//'" : rc=',rc
  error = .true.
  goto 1999
endif
numddrs = info(1)
lenddrs = info(2)
numreps = info(3)
cmalen = info(4)
maxreplen = info(5)
if (info(33) == 1) concat = 1
nchunks = 0
if (concat == 1) nchunks = info(34)

1999 continue
if (error) call exit(2)

ichunks = 1
if (concat == 1) ichunks = nchunks

write(0,*)'*** PHASE no. 1 ***'
totreps = 0
totreplen = 0
error = .false.
allocate(ddrs(lenddrs))
LOOP_1: do jchunk=1,ichunks
  write(0,*)'Processing chunk#',jchunk,' of ',ichunks,' ...'

  call cma_get_ddrs(io, ddrs, lenddrs, rc)
  if (rc /= lenddrs) then
    write(0,*)'*** Error: Unable to fetch ddrs from "'//trim(cmafile)//'" : rc=',rc
    error = .true.
    exit LOOP_1
  endif

  numreps = ddrs(NCD1TO)
  cmalen  = ddrs(NCD1AL)
  maxreplen = ddrs(NCD1RM)

  ireps = numreps

  write(0,*) jchunk,': No. of reports : ',ireps

  if (ichunks > 1) then
    allocate(report(cmalen))
    call cma_read(io, report, cmalen, retcode)
    write(0,*) jchunk,'> cmalen, rc=',cmalen, retcode
  else
    write(0,*) jchunk,'> cmalen=',cmalen
  endif

  totreplen = totreplen + cmalen
  totreps = totreps + ireps

  if (ichunks > 1) deallocate(report)
enddo LOOP_1
call cma_close(io, rc)

write(0,*) 'totreps=',totreps
write(0,*) 'totreplen=',totreplen

if (error) call exit(3)

write(0,*)'*** PHASE no. 2 ***'
allocate(keys(totreps,5))
allocate(robsar(totreplen))
keys = 0
allocate(idx(totreps))
idx = 0
call cma_open(io, trim(cmafile), 'r', rc)
j = 0
jr = 0
LOOP_2: do jchunk=1,ichunks
  write(0,*)'Processing chunk#',jchunk,' of ',ichunks,' ...'

  call cma_get_ddrs(io, ddrs, lenddrs, rc)
  if (rc /= lenddrs) then
    write(0,*)'*** Error: Unable to fetch ddrs from "'//trim(cmafile)//'" : rc=',rc
    error = .true.
    exit LOOP_2
  endif

  numreps = ddrs(NCD1TO)
  cmalen  = ddrs(NCD1AL)
  maxreplen = ddrs(NCD1RM)

  allocate(report(maxreplen))
  ireps = numreps

  write(0,*) jchunk,': No. of reports to be scanned : ',ireps

  call cma_read(io, robsar(jr+1), cmalen, retcode)
  write(0,*) jchunk,': cmalen, rc=',cmalen, retcode

  do i=1,ireps
    ilen = robsar(jr + 1)
    j = j + 1
    keys(j,1) = robsar(jr+NCMONM)  ! seqno
    keys(j,2) = ilen               ! length
    keys(j,3) = jr                 ! current offset to robsar
    keys(j,4) = 0                  ! checked, if > 0
    keys(j,5) = 0                  ! differs in # of positions
    jr = jr + ilen
  enddo

  deallocate(report)
enddo LOOP_2
call cma_close(io, rc)

CALL keysort(rc, keys, totreps, key=1, method=1)

write(0,*)'*** PHASE no. 3 ***'
JOT_LOOP: do jot=1,nother
  cmafile = otherfile(jot)
  write(0,*)'Opening otherfile#',jot,' : '//trim(cmafile)
  concat = 0
  call cma_open(io, trim(cmafile), 'r', rc)
  if (rc /= 1) then
    write(0,*)'*** Error: Unable to open "'//trim(cmafile)//'" : rc=',rc
    error = .true.
    CYCLE JOT_LOOP
  endif
  call cma_info(io, info(1), size(info), rc)
  if (rc < 0) then
    write(0,*)'*** Error: Unable to get info from "'//trim(cmafile)//'" : rc=',rc
    error = .true.
    CYCLE JOT_LOOP
  endif
  numddrs = info(1)
  lenddrs = info(2)
  numreps = info(3)
  cmalen = info(4)
  maxreplen = info(5)
  if (info(33) == 1) concat = 1
  nchunks = 0
  if (concat == 1) nchunks = info(34)
  ichunks = 1
  if (concat == 1) ichunks = nchunks

  LOOP_3: do jchunk=1,ichunks
    write(0,*)'Processing chunk#',jchunk,' of ',ichunks,' ...'

    call cma_get_ddrs(io, ddrs, lenddrs, rc)
    if (rc /= lenddrs) then
      write(0,*)'*** Error: Unable to fetch ddrs from "'//trim(cmafile)//'" : rc=',rc
      error = .true.
      exit LOOP_3
    endif

    numreps = ddrs(NCD1TO)
    cmalen  = ddrs(NCD1AL)
    maxreplen = ddrs(NCD1RM)

    allocate(report(maxreplen))
    ireps = numreps

    write(0,*) jchunk,': No. of reports to be scanned : ',ireps

    nmatch = 0
    ndiff = 0
    do i=1,ireps
      call cma_get_report(io, report, maxreplen, retcode)
      iseqno = report(NCMONM)
      ilen   = report(1)
      call match(i, iseqno, ilen, keys, totreps, &
                 size(keys,dim=1), size(keys,dim=2), &
                 report, retcode, robsar, totreplen, matched)
      if (matched > 0) then
        nmatch = nmatch + 1
        keys(matched, 4) = 1
        jr = keys(matched, 3)
        CALL diffit(0, matched, robsar(jr + 1), report, ilen, retcode)
        if (retcode > 0) then
          ndiff = ndiff + 1
          keys(matched, 5) = retcode
        endif
      endif
    enddo
    write(0,'(1x,a,3i10)') 'ireps, NMATCH, NDIFF=',ireps,nmatch,ndiff

    deallocate(report)
  enddo LOOP_3
  call cma_close(io, rc)
enddo JOT_LOOP

write(0,*)'=== Summary of checks:'
write(0,*)'  Total no. of control reports : ',totreps
write(0,*)'        No. of matched reports : ',count(keys(1:totreps,4) == 1)
write(0,*)'        No. of different reps  : ',count(keys(1:totreps,5)  > 0)
ilen = sum(keys(1:totreps,2),mask=(keys(1:totreps, 4) == 1))
write(0,*)'Total no. of checked positions : ',ilen
ilen = sum(keys(1:totreps,5),mask=(keys(1:totreps, 4) == 1))
write(0,*)' out of which failed positions : ',ilen

call exit(0)

END PROGRAM bigdiff

SUBROUTINE match(ino, iseqno, ilen, keys, totreps, &
                 k1, k2, &
                 report, retcode, robsar, totreplen, matched)
implicit none
integer, intent(in) :: ino, iseqno, ilen, totreps, k1, k2
integer, intent(in) :: retcode, totreplen, keys(k1,k2)
real(8), intent(in) :: report(*), robsar(*)
integer, intent(out):: matched
integer i, j, jm
jm = 0
call bisec(keys(1,1), totreps, iseqno, jm)
if (jm > 0) then
  if (keys(jm,2) /= ilen) jm = 0
endif
matched = jm
END SUBROUTINE match

SUBROUTINE diffit(kout, kindex, pdata1, pdata2, kdata, kretcode)
USE yomcmhdr, only : NCMOTP, NCMOCH, NCDTBP ,NCDTOC, NCMONM, NCMRST, &
                     NCMLAT, NCMLON, NCMNLV, NCMBLN
USE yomcmbdy, only : NCMDSTA
implicit none
integer, intent(in)  :: kout, kindex, kdata
integer, intent(out) :: kretcode
real(8), intent(in) :: pdata1(kdata), pdata2(kdata)
real(8) zlat, zlon
integer ibodylen, inbodies, ihdrlen, nb, jb
integer hdr_diffs, body_diffs, ivarno, ihdrflag
integer k, iobt, icdt, icmoch, iseqno, istatus, idstat
logical, save :: first_time = .TRUE.
integer, save :: flag(0:1,1:10,0:512,0:15)
real(8) ZARG, RAD2DEG
RAD2DEG(ZARG) = 57.295779513082323D0 * ZARG

if (first_time) then
  flag(:,:,:,:) = 0
  first_time = .FALSE.
endif

kretcode = 0
do k=1,kdata
  if (pdata1(k) /= pdata2(k)) kretcode = kretcode + 1
enddo

if (kretcode > 0) then
  iobt   = pdata1(NCMOTP)
  icmoch = pdata1(NCMOCH)
  icdt = IBITS(ICMOCH,NCDTBP,NCDTOC)
  istatus = pdata1(NCMRST)
  istatus = IAND(istatus,15)
  istatus = pdata1(NCMRST)
  iseqno = pdata1(NCMONM)
  zlat = rad2deg(pdata1(NCMLAT))
  zlon = rad2deg(pdata1(NCMLON))

  ibodylen = pdata1(NCMBLN)
  inbodies = pdata1(NCMNLV)
  ihdrlen = kdata - ibodylen * inbodies

  hdr_diffs = 0
  do k=1,ihdrlen
!!    if (k == 73) cycle
!!    if (k == 77) cycle
    if (pdata1(k) /= pdata2(k)) hdr_diffs = hdr_diffs + 1
  enddo
  ihdrflag = 0
  if (hdr_diffs > 0) ihdrflag = 1

  body_diffs = 0
  do nb=1,inbodies
    k = ihdrlen + (nb-1)*ibodylen
    do jb=1,ibodylen
      k = k + 1
!!      if (jb == 19) cycle  ! fg_check_1
!!      if (jb == 21) cycle  ! initial[0]
!!      if (jb == 29) cycle  ! event2@body
      if (pdata1(k) /= pdata2(k)) body_diffs = body_diffs + 1
    enddo
  enddo

  if (hdr_diffs == 0 .and. body_diffs == 0) then
    kretcode = 0
    return
  endif

  flag(ihdrflag, iobt, icdt, istatus) = flag(ihdrflag, iobt, icdt, istatus) + 1 
  if (flag(ihdrflag, iobt, icdt, istatus) > 1) return

  write(kout,1001) kretcode,' diffs : ',zlat, zlon, &
                   iobt, icdt, iseqno, istatus, istatus, &
                   hdr_diffs, body_diffs

  if (hdr_diffs > 0) then
    write(kout,*)'*** Header differs in ',hdr_diffs,' positions'
    do k=1,ihdrlen
      CALL printit(kout, k, pdata1(k), pdata2(k))
    enddo
  else
    write(kout,*)'*** No differences in header part'
  endif

  if (body_diffs > 0) then
    write(kout,*)'*** Bodies differ total in ',body_diffs,' positions'
    do nb=1,inbodies
      k = ihdrlen + (nb-1)*ibodylen
      ivarno = pdata1(k + 1)
      idstat = pdata1(k + NCMDSTA)
      write(kout,'(1x,a,i3,a,i3,a,i2,a,b4.4,a)') &
        '---> Body#',nb,' : variable#',ivarno, &
        ', status=(',idstat,',',idstat,'b)'
      do jb=1,ibodylen
        k = k + 1
        CALL printit(kout, jb, pdata1(k), pdata2(k))
      enddo
    enddo
  else
    write(kout,*)'*** No differences in body parts'
  endif
 1001 format(/,i5,a,' p=(',f6.2,',',f7.2,') :',&
             ' ot=',i2,' ct=',i3,' #',i8,&
             ' stat=(',i2,',',b4.4,'b) ',2i5)
endif
END SUBROUTINE diffit


SUBROUTINE printit(kout, k, pdata1, pdata2)
implicit none
logical differ, isint
integer, intent(in) :: kout, k
real(8), intent(in) :: pdata1, pdata2
integer, parameter :: maxint = 2147483647
character(len=1) marker
differ = (pdata1 /= pdata2)
if (.not.differ) return
marker = ' '
if (differ) marker = '*'
isint = (pdata1 >= -maxint .and. pdata1 <= maxint)
isint = isint .and. (pdata2 >= -maxint .and. pdata2 <= maxint)
if (isint) then
   isint = (int(pdata1) == pdata1 .and. &
            int(pdata2) == pdata2)
endif
if (isint) then
   write(kout,1000) k, marker, &
     pdata1, pdata2, &
     pdata1, pdata2, &
     int(pdata1), int(pdata2), &
     int(pdata1), int(pdata2)
else
  write(kout,1000) k, marker, &
     pdata1, pdata2, &
     pdata1, pdata2
endif
 1000 format(' Word#',i5,2x,a1,2x,g32.15,1x,g32.15,/,&
             16x,z32.16,1x,z32.16,:,/,&
             16x,i32,1x,i32,/,&
             16x,b32,1x,b32)
END SUBROUTINE printit

SUBROUTINE bisec(ia, n, what, rc)
implicit none
integer, intent(in)  :: n, ia(n), what
integer, intent(out) :: rc
integer j, value
integer low, high
rc = 0
low = 1
high = n

LOOP: do
  value = ia(low)
  if (what < value) exit LOOP
  value = ia(high)
  if (what > value) exit LOOP

  if (low < high) then
    j = (high + low)/2
  elseif (low == high) then
    j = low
  else
    exit LOOP
  endif

  value = ia(j)

  if (what == value) then
    rc = j
    exit LOOP
  elseif (what < value) then
    high = j-1
  else
    low  = j+1
  endif
enddo LOOP

END SUBROUTINE bisec
