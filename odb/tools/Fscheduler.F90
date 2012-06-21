!
! Fscheduler.F90 : An alternative to scheduler.c, when your
!                  C-compiler doesn't support OpenMP, but Fortran90 does
!                  (OpenMP commented out by SS/13-Sep-2006; use export ODB_PARAL=<ncpus>)
!

PROGRAM fscheduler
USE PARKIND1  ,ONLY : JPIM
implicit none
!-- Maximum number of characters in a Fortran90 string (i.e. character(len=maxstrlen))
!   (see also odb/module/odbshared.F90 definition)
INTEGER(KIND=JPIM), parameter :: maxstrlen = 32767 ! 65536
INTEGER(KIND=JPIM) :: iu, nfiles, j, j1, j2, ncmd, ilen, ipos, numthr, ompthr, k, kount, rc
INTEGER(KIND=JPIM) :: iargc
#if 0
INTEGER(KIND=JPIM) :: get_max_threads
#endif
character(len=512) :: file
logical LLclose_file
INTEGER(KIND=JPIM) :: nmaxcmd, numargs
character(len=20) :: cmaxcmd
character(len=maxstrlen), allocatable :: cmd(:)
INTEGER(KIND=JPIM), allocatable :: ilencmd(:)
INTEGER(KIND=JPIM), allocatable :: iecho(:)
INTEGER(KIND=JPIM), allocatable :: pid(:)

#if 0
numthr = max(1,get_max_threads())
CALL util_igetenv('OMP_NUM_THREADS', numthr, ompthr)
#else
numthr = 1
CALL util_igetenv('ODB_PARAL', numthr, ompthr)
#endif

!! Usage: fscheduler.x maxcmds [cmdfile_1 [cmdfile_2 ...]]

numargs = iargc()

if (numargs >= 1) then
  call getarg(1,cmaxcmd)
  read(cmaxcmd,'(i120)') nmaxcmd
  allocate(cmd(nmaxcmd))
  allocate(ilencmd(nmaxcmd))
  allocate(iecho(nmaxcmd))
else
  write(0,*) 'Usage: fscheduler.x maxcmds [cmdfile_1 [cmdfile_2 ...]]'
  call exit(1)
endif

nfiles = numargs - 1
if (nfiles >= 1) then
  iu = 1
  LLclose_file = .TRUE.
else
  iu = 5
  LLclose_file = .FALSE.
endif

ncmd = 0
j2 = max(1,nfiles)
j1 = min(1,j2)
do j=j1,j2
  if (LLclose_file) then
    call getarg(j+1,file)
    open(iu,file=trim(file),status='old',err=99) ! ignore open errors
  endif
  do while (ncmd < nmaxcmd)
    read(iu,'(a)',end=98,err=98) cmd(ncmd + 1) ! ignore read & eof-errors
    ilen = len_trim(cmd(ncmd + 1))
    ! Do not accept empty lines or lines beginning with '#'
    if (ilen > 0 .and. cmd(ncmd + 1)(1:1) /= '#') then
      ncmd = ncmd + 1
      ilencmd(ncmd) = ilen ! cmd-length
      iecho(ncmd) = ilen ! how many chars echo'ed
      !search for double-pipe-char '||'
      ipos = scan(cmd(ncmd)(1:ilen),'|',back=.TRUE.)
      if (ipos > 1) then
        if (cmd(ncmd)(ipos-1:ipos-1) == '|') iecho(ncmd) = ipos - 2
      endif
    endif
  enddo
 98   continue
  if (LLclose_file) then
    close(iu)
  endif
 99   continue
enddo

#if 0
if (ompthr == numthr .and. LLactive) then
  kount = (ncmd/numthr)*numthr
!!OMP PARALLEL PRIVATE(j)
!!OMP DO SCHEDULE(DYNAMIC,1)
  do j=1,kount
    write(6,'(1x,a)') cmd(j)(1:iecho(j))
    call flush(6)
    call codb_system(cmd(j)(1:ilencmd(j)))
  enddo
!!OMP END DO
!!OMP END PARALLEL
  if (kount < ncmd) then ! The remainder is non-parallel to alleviate some intermittent problems
    do j=kount+1,ncmd
      write(6,'(1x,a)') cmd(j)(1:iecho(j))
      call flush(6)
      call codb_system(cmd(j)(1:ilencmd(j)))
    enddo
  endif
else ! The following will parallelize in chunks of 'ompthr' even if OMP wasn't available
#endif

  allocate(pid(ncmd))
  pid(:) = -1
  kount = 0 ! count of unfinished tasks
  do j=1,ncmd
    write(6,'(1x,a)') cmd(j)(1:iecho(j))
    call flush(6)
    call codb_subshell(cmd(j)(1:iecho(j)), pid(j)) ! fork() + system()
    kount = kount + 1
    ! The following arrangement allows a new subprocess to be launched as soon as another one has finished !
    ! In other words: we do NOT wait for ALL the previous 'ompthr'-tasks to finish first; just one
    do while (kount == ompthr .or. (j == ncmd .and. kount > 0))
      call codb_wait(-1, 1, rc) ! wait for any (child-)process; do not block/hang; rc may contain finished pid
      if (rc > 0) then ! rc indeed contains a finished pid
        LOOP: do k=1,j
          if (rc == pid(k)) then
            pid(k) = -1
            kount = kount - 1
            exit LOOP
          endif
        enddo LOOP
      else ! rc == 0 (rc == -1 has already been taken care of within codb_wait() by aborting)
        call sleep(1) ! take one second nap !
      endif      
    enddo
  enddo
  deallocate(pid)

#if 0
endif
#endif

deallocate(cmd)
deallocate(ilencmd)
deallocate(iecho)

END PROGRAM fscheduler
