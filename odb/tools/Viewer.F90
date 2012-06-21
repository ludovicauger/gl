#ifdef HPPA
subroutine hpbug_getarg(i,arg)
integer, intent(in) :: i
character(len=*),intent(out) :: arg
call getarg(i+1,arg)
end subroutine hpbug_getarg

#define getarg hpbug_getarg
#endif

PROGRAM viewer
USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM
USE odb_module
USE MPL_MODULE
implicit none

REAL(KIND=JPRB), allocatable :: A_matrix(:,:)
REAL(KIND=JPRB) :: A_buffer(10)

INTEGER(KIND=JPIM), parameter :: kmaxstrlen = 32

character(len=kmaxstrlen), allocatable ::ctables(:), cviews(:)
INTEGER(KIND=JPIM) :: ntables, nviews, nall
INTEGER(KIND=JPIM) :: maxcols, offset, jj

INTEGER(KIND=JPIM) :: h, npools, poolno, idx_poolno, lenview, idx_view
INTEGER(KIND=JPIM) :: i, j, rc, idx_assign
INTEGER(KIND=JPIM) :: channel = -1
INTEGER(KIND=JPIM) :: k, nrows, ncols, nalloc, idx, tmpsize, jlen
INTEGER(KIND=JPIM) :: jrows, jnext, jch, jcol, nchunks, nbytes

INTEGER(KIND=JPIM) :: iargc, numargs
character(len=256) dbname, output, viewname, tmpname
character(len=256) viewname_saved
character(len=256) viewfile, env, swapname, binary_file

logical is_binary, do_remove
INTEGER(KIND=JPIM) :: chunksize

INTEGER(KIND=JPIM), parameter :: maxsetvar = 100
INTEGER(KIND=JPIM) :: numsetvar = 0
character(len=40) setvar(maxsetvar), cthis
REAL(KIND=JPRB) :: zvalues(maxsetvar)

logical file_exist, is_table, has_poolno, has_plotter, has_reporter
logical sofile, is_pipe, will_pause
logical is_okay, is_env
logical :: write_recovery_file

INTEGER(KIND=JPIM) :: myproc, nproc, pid
INTEGER(KIND=JPIM) :: ntid, tid
INTEGER(KIND=JPIM) :: pe, who, recv_count, recv_from, recv_tag
INTEGER(KIND=JPIM) :: ista,iend

character(len=4096) path, line
character(len=50) cpid


!***  Start parallel processing and get proc ids

!WritE(0,*) "Starting"
rc = ODB_init(myproc=myproc, nproc=nproc, pid=pid, ntid=ntid, tid=tid)
if (myproc == 1) write(0,*) "rc, myproc, nproc, pid, ntid, tid=",&
                             rc, myproc, nproc, pid, ntid, tid

write(cpid,*) pid

!..   Check whether pipe is the preferred mechanism

CALL codb_getenv('ODB_EDITOR', env)
!WritE(0,*) "ODB_EDITOR="//trim(env)
is_pipe = (trim(env) == 'pipe' .or. trim(env) == ' ' .or. trim(env) == 'batch')

if (is_pipe) then
  call system('/bin/rm -f '//trim(output)//'/RecoverY')
#ifndef RS6K
  open(0,file='/dev/null',status='unknown')
#endif
endif

if (.not.is_pipe) CALL ps(0,pid,myproc,'BEGIN')

!**   Get number of args in the command line

!     Usage: viewer database_name output_file


if (myproc == 1) then
  numargs = iargc()
  if (numargs == 2) then
    CALL getarg(1, dbname)
    CALL getarg(2, output)
    path = ' '
    viewname = ' '
  else if (numargs == 3) then
    CALL getarg(1, dbname)
    CALL getarg(2, output)
    CALL getarg(3, path)
    viewname = ' '
  else if (numargs == 4) then
    CALL getarg(1, dbname)
    CALL getarg(2, output)
    CALL getarg(3, path)
    CALL getarg(4, viewname)
  else
    write(0,*)'Usage: viewer database_name output_dir [path [viewname]]'
    call ODB_abort('viewer(MAIN)',&
     &'Usage: viewer database_name output_dir [path [viewname]]')
    call exit(1)
  endif
  dbname = trim(sadjustl(dbname))
  output = trim(sadjustl(output))
  path   = trim(sadjustl(path))
  viewname = trim(sadjustl(viewname))
else
  dbname = ' '
  output = ' '
  path   = ' '
  viewname = ' '
endif

!      WritE(0,*)myproc,rc,'> dbname  ="'//trim(dbname)//'"'
rc = ODB_distribute(dbname)
!      write(0,*)myproc,rc,': dbname  ="'//trim(dbname)//'"'

!      WritE(0,*)myproc,rc,'> output  ="'//trim(output)//'"'
rc = ODB_distribute(output)
!      write(0,*)myproc,rc,': output  ="'//trim(output)//'"'

!      WritE(0,*)myproc,rc,'> path="'//trim(path)//'"'
rc = ODB_distribute(path)
!      write(0,*)myproc,rc,': path="'//trim(path)//'"'

!      WritE(0,*)myproc,rc,'> viewname="'//trim(viewname)//'"'
rc = ODB_distribute(viewname)
!      write(0,*)myproc,rc,': viewname="'//trim(viewname)//'"'

tmpname = viewname
viewname_saved = viewname

!**   Re-establish the $PATH (mpirun has re-set it to bad defaults)


if (path /= ' ') then
  CALL codb_putenv("PATH="//trim(path))
endif


!**   Open new ODB-database


h = ODB_open(dbname, 'readonly', npools)

if (h < 1) then
  write(0,*)'Invalid handle=',h
  call ODB_abort('viewer(MAIN)','Invalid handle',h)
  call exit(1)
endif

if (myproc == 1) then
  write(0,*)'DB="'//trim(dbname)//'" : handle, npools=',h, npools
endif


!**   Print all table names specified


ntables = ODB_getnames(h, '*', 'table')
allocate(ctables(ntables))
rc = ODB_getnames(h, '*', 'table', ctables)

if (myproc == 1) then
  write(0,*)'ODB_getnames[tables]: ntables=',ntables
  do j=1,ntables
    write(0,*)'ctables(',j,')="'//trim(ctables(j))//'"'
  enddo
endif

if (is_pipe) tmpname = ' '

!-- recovery file is written for the first FAILING view
!   only if the first view is NOT given via "-v" command line flag
write_recovery_file = (tmpname == ' ')

!..   Use pause mechanism at all ?


CALL codb_getenv('ODB_WILL_PAUSE', env)
will_pause = (trim(env) == '1')
if (myproc == 1) write(0,*) myproc,': ODB_WILL_PAUSE = '//trim(env)

if (nproc == 1) will_pause = .FALSE.


!..   Check if binary mode is the preferred output mode
!     If preferred, set $ODB_BINARY_CHUNKSIZE to indicate
!     how in many chunks (in terms of x_rows times ncols) data will be split up
!
!     Format of print is as follows (C-binaries):
!     nrows, ncols (both in total), no. of words
!     chunk number, nrows in this chunk
!       foreach column at a time : nrows in this chunk
!     next chunk number, nrows in this chunk
!       etc. 
!     finally two zeros to indicate end of data
!     All numbers/words are IEEE-754 64-bit floating point numbers
!     (even integers and 8-byte (hollerith) character strings)


chunksize = 0
CALL codb_getenv('ODB_BINARY_CHUNKSIZE', env)
read(env,*,end=88,err=88) chunksize
88   continue

is_binary = (chunksize > 0)

if (is_binary) then
  if (myproc == 1) then
    write(0,*) '*** ODB_BINARY_CHUNKSIZE = ',chunksize,' words'
    CALL codb_getenv('ODB_BINARY_FILE', env)
    if (trim(env) == ' ') then
      BINARY_FILE = '__odb_binary_file.'//trim(sadjustl(cpid))
      do_remove = .TRUE.
    else
      BINARY_FILE = trim(env)
      do_remove = .FALSE.
    endif
    BINARY_FILE = trim(sadjustl(BINARY_FILE))
    write(0,*) '*** ODB_BINARY_FILE = "'//trim(BINARY_FILE)//'"'
    CALL binary_open(channel, trim(BINARY_FILE), 'w', rc)
    if (rc < 0) then
       CALL ODB_abort('binary_open in viewer(MAIN)', &
                      'Unable to connect to "'//trim(BINARY_FILE)//'"', rc)
    endif
  endif
endif

!..   Start viewing loop


poolno = -1

FOREVER: do


!..   Check if plotting is to be bypassed

  CALL codb_getenv('ODB_PLOTTER', env)
  has_plotter = (env /= ' ' .AND. env /= '/dev/null')

  if (.not. has_plotter) then
    if (myproc == 1) then
      write(0,*) '*** Plotting will be bypassed; $ODB_PLOTTER not present.'
    endif
  endif

!..   Check if report file generation is to be bypassed

  CALL codb_getenv('ODB_REPORTER', env)
  has_reporter = (env /= ' ' .AND. env /= '/dev/null')

  if (.not. has_reporter) then
    if (myproc == 1) then
      write(0,*) '*** Reporting will be bypassed; $ODB_REPORTER not present.'
    endif
  endif

!..   Type in a new view


  sofile = .FALSE.

!--   Hibernate if PE > 1
  if (will_pause .AND. myproc > 1) then
    CALL apause(myproc,pid)
  endif

  if (myproc == 1) then
    if (tmpname == ' ') then
      write(0,'(a)') & ! ,advance='no')
       &'Enter new view name ('//&
       &trim(sadjustl(viewname_saved))//') ["." to exit] : '
      call flush(0)
      read(*,'(a)',end=98) tmpname
      if (tmpname == ' ') tmpname = trim(sadjustl(viewname_saved))
      if (tmpname == '.') goto 98 ! Finish up
      goto 97
      98 continue
      tmpname = ' '
    endif
  endif

  97 continue
  viewname = trim(sadjustl(tmpname))

!--   Wake up PEs > 1
  if (will_pause .AND. myproc == 1) then
    CALL wakeup(myproc, nproc)
  endif

  rc = ODB_distribute(viewname)
  if (viewname == ' ') goto 99

  if (viewname == '?') then
    if (myproc == 1) then
      call system('cd '//trim(output)//'; pwd; ls -ltrg ../*.{view,sql}')
    endif
    goto 96
  endif

  viewname = trim(sadjustl(viewname))
  lenview = len_trim(viewname)

!  if (myproc == 1) write(0,*)'==> viewname="'//trim(viewname)//'" <=='

  swapname = ' '
  if (viewname(1:1) == '>') then
    swapname = trim(sadjustl(viewname(2:)))
  else if (viewname(1:3) == '//>') then
    swapname = trim(sadjustl(viewname(4:)))
  endif

  if (swapname /= ' ') then
    if (myproc == 1) write(0,*)'==> Swapping out "'//trim(swapname)//'" ; poolno=',poolno
    rc = ODB_swapout(h,trim(swapname),poolno=poolno)
    goto 96
  endif

  if (viewname(1:2) == '//') viewname = viewname(3:)
  if (viewname == ' ') goto 96
  if (viewname == '.') goto 96

  idx_assign = index(viewname,'=')
!  if (idx_assign > 0 .and. idx_assign < lenview) then
  if (idx_assign > 0) then
    is_env = (viewname(1:1) /= '$')
    
    if (is_env) then
      call codb_putenv(viewname)
    else
      is_okay = (numsetvar < maxsetvar)
      if (is_okay) then
        cthis = viewname(1:idx_assign-1)
        idx = 0
        do j=1,numsetvar
          if (setvar(j) == cthis) then
            idx = j
            exit
          endif
        enddo
        if (idx == 0) then
          numsetvar = numsetvar + 1
          idx = numsetvar
        endif
        setvar(idx) = cthis
        read(viewname(idx_assign+1:),*,err=96,end=96) zvalues(idx)
      endif
    endif

    if (myproc == 1) then
      if (is_env) then
        write(0,*) '==> Updated ENV-variable '//trim(viewname)
      else if (is_okay) then
        write(0,*) '==> Updated SET-variable: '// &
          trim(setvar(numsetvar))//' = ',zvalues(numsetvar)
      endif
    endif

    goto 96
  endif

  idx_poolno = index(viewname,'/')
  has_poolno = (idx_poolno > 0 .and. idx_poolno < lenview)

  if (has_poolno) then
    read(viewname(idx_poolno+1:),*,err=96) poolno
    if (poolno > 0) then
      poolno = min(npools,max(1,poolno))
    else if (poolno < -1) then
      poolno = 0
    endif
    80 continue
    viewname(idx_poolno:) = ' '
    lenview = len_trim(viewname)
  endif

  idx_view = index(viewname,'.so ')
  if (idx_view == 0) then
    idx_view = lenview
  else
    idx_view = idx_view - 1
  endif

  if (myproc == 1) then
    write(0,*) myproc,' View/Table='//viewname(1:idx_view)
    write(0,*) myproc,' &&& Active poolno# ',poolno
  endif

  if (myproc == 1) then
    if (.not.is_pipe) then
      if (write_recovery_file) then
        open(1,file=trim(output)//'/RecoverY',status='unknown')
        write(1,'(a,i4)') viewname(1:idx_view)//'/',poolno
        close(1)
      else
        write_recovery_file = .true.
      endif
    endif
  endif

  is_table = (viewname(1:1) == '@')

  if (is_table) then

!..   Get tables printed

    TABLE_LOOP: do j=1,ntables
      if (viewname == ctables(j)) then

        if (.not.is_pipe) CALL ps(0,pid,myproc,'Before "'//trim(ctables(j))//'"')

        if (is_binary .AND. chunksize > 0) then
          CALL binmode(trim(ctables(j)))
          exit TABLE_LOOP
        else if (has_reporter) then
          rc = ODB_print(h, ctables(j),&
           &file=trim(output)//'/'//&
           &trim(ctables(j))//'.rpt'&
!     $           , replicate_PE=1
           &, poolno=poolno &
           &, setvars=setvar(1:numsetvar), values=zvalues(1:numsetvar) &
           &)
        endif

!--   Hibernate if PE > 1
        if (will_pause .AND. myproc > 1) then
          CALL apause(myproc,pid)
        endif

        if (.not.is_pipe) CALL ps(0,pid,myproc,'After "'//trim(ctables(j))//'"')

        if (myproc == 1 .and. has_reporter) then
          call system(&
           &'cd '//trim(output)//&
           &'; $ODB_REPORTER '//trim(ctables(j))//'.rpt &')
        endif

!--   Wake up PEs > 1
        if ( will_pause .AND. myproc == 1 ) then
          CALL wakeup(myproc, nproc)
        endif

        if (has_plotter) then
          call trajplot(h, pid, myproc, nproc, poolno,&
           &trim(ctables(j)), &
           &.TRUE.,is_pipe,&
           &trim(output), &
            numsetvar, setvar, zvalues, has_reporter)
        endif
        exit TABLE_LOOP
      endif
    enddo TABLE_LOOP
  else
    idx_view = index(viewname,'.so ')
    sofile = (idx_view > 0)

    if (sofile) then
      viewname(idx_view:) = ' '
      rc = ODB_addview(h, trim(viewname))
    else
      viewfile = trim(output)//'/../'//trim(viewname)//'.sql'

!--   Hibernate if PE > 1
      if (will_pause .AND. myproc > 1) then
        CALL apause(myproc,pid)
      endif

      if (myproc == 1) then
        if (is_pipe) then
          open(1, file=trim(viewfile), status='unknown')
          line = ' '
          do while (line(1:1) /= char(0) .AND. &
                    line(1:3) /= '//.')
            read(*,'(a)',end=95) line
            if (line(1:1) /= char(0) .AND. &
                line(1:3) /= '//.') then
              write(1,'(a)') trim(line)
            endif
          enddo
          95 continue
          close(1)
        else
          inquire(file=trim(viewfile), exist=file_exist)
          if (.not. file_exist) then
            open(1, file=trim(viewfile), status='new')
!            write(1,'(a/)')&
!             &"INCLUDE '$ODB_SRCPATH_"//&
!             &trim(dbname)//&
!             &"/"//trim(dbname)//".ddl_';"
            write(1,'((a))')&
             &"READONLY;",&
             &"CREATE VIEW "//trim(viewname)//" AS ",&
             &"     SELECT lat, lon",&
             &"// UNIQUEBY seqno",&
             &"       FROM hdr",&
             &"//    WHERE ?some_condition?",&
             &"//  ORDERBY lat, lon",&
             &";"
            close(1)
          endif
          call system('$ODB_EDITOR '//trim(viewfile))
        endif
      endif

!--   Wake up PEs > 1
      if (will_pause .AND. myproc == 1) then
        CALL wakeup(myproc, nproc)
      endif

      rc = ODB_addview(h, trim(viewname),viewfile=trim(viewfile))

    endif


!**   Print all view names specified


    nviews = ODB_getnames(h, '*', 'view')
    if (allocated(cviews)) deallocate(cviews)
    allocate(cviews(nviews))
    rc = ODB_getnames(h, '*', 'view', cviews)

    if (myproc == 1) then
      write(0,*)'ODB_getnames[views]: nviews=',nviews
      do j=1,nviews
        write(0,*)'cviews(',j,')="'//trim(cviews(j))//'"'
      enddo
    endif

    nall = ntables + nviews


!..   Get views printed


    VIEW_LOOP: do j=1,nviews
      if (viewname == cviews(j)) then

        if (.not.is_pipe) CALL ps(0,pid,myproc,'Before "'//trim(cviews(j))//'"')

        if (is_binary .AND. chunksize > 0) then
          CALL binmode(trim(cviews(j)))
          exit VIEW_LOOP
        else if (has_reporter) then
          rc = ODB_print(h, cviews(j),&
           &file=trim(output)//'/'//&
           &trim(cviews(j))//'.rpt'&
!     $           , replicate_PE=1
           &, poolno=poolno &
           &, setvars=setvar(1:numsetvar), values=zvalues(1:numsetvar) &
           &)
        endif

!--   Hibernate if PE > 1
        if (will_pause .AND. myproc > 1) then
          CALL apause(myproc,pid)
        endif

        if (.not.is_pipe) CALL ps(0,pid,myproc,'After "'//trim(cviews(j))//'"')

        if (myproc == 1 .and. has_reporter) then
          call system(&
           &'cd '//trim(output)//&
           &'; $ODB_REPORTER '//trim(cviews(j))//'.rpt &')
        endif

!--   Wake up PEs > 1
        if ( will_pause .AND. myproc == 1 ) then
          CALL wakeup(myproc, nproc)
        endif

        if (has_plotter) then
          call trajplot(h, pid, myproc, nproc, poolno,&
           &trim(cviews(j)), &
           &.FALSE.,is_pipe,&
           &trim(output), &
            numsetvar, setvar, zvalues, has_reporter)
        endif

        exit VIEW_LOOP
      endif
    enddo VIEW_LOOP
  endif

!..   End viewing loop

  viewname_saved = viewname

  96 continue
  tmpname = ' '

enddo FOREVER

99 continue

if (channel >= 0) then
  CALL binary_close(channel, rc)
!  if (rc < 0) then
!     CALL ODB_abort('binary_close in viewer(MAIN)', &
!                    'Unable to close "'//trim(BINARY_FILE)//'"', rc)
!  endif
  if (do_remove) then
    call system('rm -f '//trim(BINARY_FILE))
  endif
endif

!**   Close ODB-database


rc = ODB_close(h)
!      write(0,*)'ODB_close: rc=',rc
!CALL ps(0,pid,myproc,'After ODB_CLOSE')

if (.not.is_pipe) CALL ps(0,pid,myproc,'END')


!**   Finish up parallel processing


if (nproc > 1) then
  if (myproc == 1) then
    do pe=2,nproc
      call mpl_recv(who,ktag=11998)
      write(0,*)'>> PE#',who,' finished.'
    enddo
    write(0,*)'>> PE#',myproc,' finished.'
  else
    call mpl_send(myproc,kdest=1,ktag=11998)
  endif
endif

rc = ODB_end()

if (.not.is_pipe) then
  if (myproc == 1) stop '** PROGRAM viewer finished successfully **'
endif

CONTAINS

SUBROUTINE binmode(vt)
implicit none
character(len=*), intent(in) :: vt

rc = ODB_select(h, vt, nrows, ncols, nra=nalloc &
 &, poolno=poolno &
 &, setvars=setvar(1:numsetvar), values=zvalues(1:numsetvar) &
 &, replicate_PE=1 &
 &)

allocate(A_matrix(nalloc,0:ncols))
rc = ODB_get(h, vt, A_matrix, nrows, poolno=poolno)
rc = ODB_cancel(h, vt, poolno=poolno)

if (myproc == 1) then
  tmpsize = (chunksize + ncols - 1)/ncols ! chunksize in terms of rows for this request
  nchunks = (nrows + tmpsize - 1)/tmpsize
  A_buffer(1:3) = (/nrows, ncols, nchunks/)
  nbytes = 8 * 3
  CALL binary_put(channel, A_buffer, nbytes, rc)
  if (rc < 0) then
    CALL ODB_abort('binmode: binary_put(A_buffer[3 words])', 'Unable to put', rc)
  endif
  CALL binary_flush(channel, rc)
  if (rc < 0) then
    CALL ODB_abort('binmode: binary_flush(A_buffer[3 words])', 'Unable to flush', rc)
  endif
  jnext = 1
  do jch=1,nchunks
    jrows = min(tmpsize,nrows-jnext+1)
    A_buffer(1:2) = (/jch, jrows/)
    nbytes = 8 * 2
    CALL binary_put(channel, A_buffer, nbytes, rc)
    if (rc < 0) then
      CALL ODB_abort('binmode: binary_put(A_buffer[2 words])', 'Unable to put', rc)
    endif
    CALL binary_flush(channel, rc)
    if (rc < 0) then
      CALL ODB_abort('binmode: binary_flush(A_buffer[2 words])', 'Unable to flush', rc)
    endif
    nbytes = 8 * jrows
    do jcol=1,ncols
      CALL binary_put(channel, A_matrix(jnext,jcol), nbytes, rc)
      if (rc < 0) then
        CALL ODB_abort('binmode: binary_put(A_matrix)', 'Unable to put', rc)
      endif
    enddo
    CALL binary_flush(channel, rc)
    if (rc < 0) then
      CALL ODB_abort('binmode: binary_flush(A_buffer[3 words])', 'Unable to flush', rc)
    endif
    jnext = jnext + jrows
  enddo
  deallocate(A_matrix)
  A_buffer(1:2) = 0
  nbytes = 8 * 2
  CALL binary_put(channel, A_buffer, nbytes, rc)
  if (rc < 0) then
    CALL ODB_abort('binmode: binary_put(final)', 'Unable to put', rc)
  endif
  CALL binary_flush(channel, rc)
  if (rc < 0) then
    CALL ODB_abort('binmode: binary_flush(final)', 'Unable to flush', rc)
  endif
else
  deallocate(A_matrix)
!Hibernate if PE > 1
  if (will_pause .AND. myproc > 1) then
    CALL apause(myproc,pid)
  endif
endif
END SUBROUTINE binmode

END PROGRAM viewer


SUBROUTINE apause(myproc,pid)
USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM
USE MPL_MODULE
implicit none
INTEGER(KIND=JPIM) :: pause, pid, myproc, rc
if (myproc > 1) then
!         write(0,*) pid,myproc,': Hibernating ...'
  call codb_set_alarm()
  call mpl_send(pid,kdest=1,ktag=11999)
  call codb_pause()
  CALL codb_ignore_alarm()
!         write(0,*) pid,myproc,': Return from codb_pause() '
endif
END SUBROUTINE apause


SUBROUTINE wakeup(myproc, nproc)
USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM
USE MPL_MODULE
implicit none
INTEGER(KIND=JPIM) :: myproc, nproc
INTEGER(KIND=JPIM) :: j, rempid, rc
INTEGER(KIND=JPIM) :: recv_count, recv_from, recv_tag
if (myproc == 1 .AND. nproc > 1) then
  do j=2,nproc
    CALL mpl_recv(rempid,ksource=j,ktag=11999,kfrom=recv_from)
    CALL codb_send_alarm(rempid)
  enddo
endif
END SUBROUTINE wakeup


SUBROUTINE ps(io, pid, myproc, str)
USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM
implicit none
INTEGER(KIND=JPIM), intent(in) :: io, pid, myproc
character(len=*), intent(in) :: str
INTEGER(KIND=JPIM), save :: last_pid = -1
character(len=80), save :: cmd = ' '
if (myproc == 1) then
  if (pid /= last_pid) then
    write(cmd,*) "ps -lp ",pid
    last_pid = pid
  endif
  write(0,*) '*** ps@'//str
  call system(cmd)
endif
END SUBROUTINE ps


SUBROUTINE trajplot(h, pid, myproc, nproc, poolno,cview, &
                    is_table, is_pipe, output, &
                    numsetvar, setvar, pvalues, has_reporter)
USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPRM
USE odb_module
USE MPL_MODULE
implicit none
INTEGER(KIND=JPIM),        intent(in) :: h, pid, myproc, nproc, poolno
INTEGER(KIND=JPIM),        intent(in) :: numsetvar
character(len=*), intent(in) :: setvar(numsetvar)
REAL(KIND=JPRB),           intent(in) :: pvalues(numsetvar)
logical,          intent(in) :: is_table, is_pipe, has_reporter
character(len=*), intent(in) :: cview, output
character(len=len(cview)+len(output) + 10) :: plotfile
INTEGER(KIND=JPIM), parameter :: root = 1
INTEGER(KIND=JPIM), parameter :: comm = 0
INTEGER(KIND=JPIM), parameter :: sync = 0
INTEGER(KIND=JPIM), parameter :: block = 0
INTEGER(KIND=JPIM) :: ncols, nrows, rc, j, nalloc, nrsum, ndupl
INTEGER(KIND=JPIM) :: recv_count, recv_from, recv_tag, ofs
character(len=32) names(3)
character(len=256) env, options
character(len=80) text
logical :: color_map = .FALSE.
logical opened
character(len=256) color_map_file
REAL(KIND=JPRM) :: color_default = 4.5_JPRM
REAL(KIND=JPRM), allocatable :: value2color(:)
REAL(KIND=JPRM) :: value_min, value_max, value, color
INTEGER(KIND=JPIM) :: idx(3), true_nrows, iidx(3), nrows_saved
INTEGER(KIND=JPIM) :: nrglb(nproc), nwrap(nproc), nextra, kk
logical has_coord, has_obstype, has_varno, has_codetype
logical dupl_removal
logical, allocatable :: colget(:)
REAL(KIND=JPRB) :: rvalue, tol(2)
REAL(KIND=JPRB), allocatable :: d(:,:)
REAL(KIND=JPRB), allocatable :: latlon(:,:)
REAL(KIND=JPRM), allocatable :: temp(:)
INTEGER(KIND=JPIM), allocatable :: dupl_with(:), idxvec(:)
INTEGER(KIND=JPIM) :: ista,iend
! REAL_B rad2deg, deg2rad, x
! rad2deg(x) = 0.01745329251994329512D0 * x
! deg2rad(x) = 57.295779513082323D0 * x
REAL(KIND=JPRB) :: RAD2DEG, x
RAD2DEG(x) = 57.295779513082323_JPRB * x

names(1) = 'lat@hdr'
names(2) = 'lon@hdr'
rc = ODB_varindex(h, cview, names(1:2), idx(1:2))
has_coord = (idx(1) > 0.and. idx(2) > 0)

if (.not. has_coord) then
  if (myproc == 1) then
    write(0,*)'*** Warning: Unable to produce plot'
    write(0,*)'             (lat,lon) @ hdr were not present'
  endif
  return
else
  if (myproc == 1) then
    write(0,*)'*** Generating observation marker plot'
  endif
endif

call codb_getenv('ODB_VIEWER_COLOR_MAP_FILE', env)
color_map = (env /= ' ')
opened = .FALSE.
color_default = 4.5_JPRM
if (color_map) then
  color_map_file = trim(adjustl(env))
  if (myproc == 1) &
      write(0,*)'Opening ODB_VIEWER_COLOR_MAP_FILE="'//trim(color_map_file)//'" ...'
  open(1, file=trim(color_map_file), status='old', err=123)
  opened = .TRUE.
  read(1,'(a)',end=123,err=123) names(3)
  names(3) = trim(adjustl(names(3)))
  if (myproc == 1) &
      write(0,*)'==> Reference column="'//trim(names(3))//'"'
  read(1,*,end=123,err=123) color_default
  if (myproc == 1) &
      write(0,*)'==> Color default = ',color_default
  read(1,*,end=123,err=123) value_min, value_max
  if (myproc == 1) &
      write(0,*)'==> Data value range (min & max) = ',value_min, value_max
  if (value_min <= value_max .AND. abs(value_max - value_min) < 100000) then
    allocate(value2color(int(value_min)-1:int(value_max)+1))
    value2color(:) = color_default
    do
      read(1,*,end=124,err=123) value, color
      if (value >= value_min .and. value <= value_max) then
        value2color(int(value)) = color
        if (myproc == 1) &
           write(0,*)'==> Data value = ',int(value),' : color index =',color
      endif
    enddo
  else 
    goto 123
  endif
  goto 124
 123  continue
  color_map = .FALSE.
 124  continue
endif
if (opened) close(1)

idx(3) = 0
if (color_map) then
  rc = ODB_varindex(h, cview, names(3:3), idx(3:3))
  color_map = (idx(3) > 0) ! corresponding column indeed found in the view
endif

call codb_getenv('ODB_VIEWER_REMOVE_DUPLICATES', env)
dupl_removal = (env /= '0')

do j=1,numsetvar
  write(0,*) j,setvar(j),pvalues(j)
enddo

rc = ODB_select(h, cview, nrows, ncols, &
                poolno=poolno, nra=nalloc, &
                setvars=setvar(:), values=pvalues(:))
write(0,*)myproc,': nrows, ncols=',nrows, ncols

nrglb(:) = 0
nrglb(myproc) = nrows
CALL ODBMP_global('SUM', nrglb)

nrows_saved = sum(nrglb(:))

allocate(d(nalloc, 0:ncols))
allocate(colget(ncols))
colget(:) = .FALSE.
colget(idx(1)) = .TRUE.
colget(idx(2)) = .TRUE.
if (color_map) colget(idx(3)) = .TRUE.
rc = ODB_get(h, cview, d, nrows, sorted=.FALSE., poolno=poolno)
rc = ODB_cancel(h, cview, poolno=poolno)

if (is_table) then
  rc = ODB_swapout(h, cview, poolno=poolno)
endif

call codb_getenv('ODB_VIEWER_RAD2DEG', env)
if (env == '1') then
  if (myproc == 1) write(0,*)"*** Warning: Converting (lat,lon) from radians to degrees"
  do j=1,nrows
    d(j,idx(1)) = RAD2DEG(d(j,idx(1)))
    d(j,idx(2)) = RAD2DEG(d(j,idx(2)))
  enddo
else
  if (myproc == 1) write(0,*)"*** Warning: Assuming (lat,lon) are already in degrees"
endif

tol(1) = 0.1_JPRB
tol(2) = 0.1_JPRB

!---  Test with zero tol
tol(:) = 0
!      tol(:) = 0.0001D0

if (dupl_removal .and. tol(2) > 0) then
!if (dupl_removal) then
  kk = 0
  do j=1,nrows
    if ( d(j,idx(2)) >= -180D0.and. d(j,idx(2)) <= -180D0 + tol(2) ) then
      kk = kk + 1
    endif
  enddo

  nwrap(:) = 0
  nwrap(myproc) = kk

  write(0,*)myproc,': nwrap(myproc)=',nwrap(myproc)

  CALL ODBMP_global('SUM', nwrap)
  nextra = sum(nwrap)
else
  nextra = 0
endif

if (myproc == 1) then
  nrsum = sum(nrglb(:))

  write(0,*)myproc,': nrglb(1:nproc)=',nrglb(:)
  write(0,*)myproc,': nrsum =',nrsum

  write(0,*)myproc,': lat/lon tolerances =',tol(:)

  nalloc = nrsum + nextra
  nalloc = nalloc + mod(nalloc+1,2)

  if (color_map) then
    allocate(latlon(nalloc, 3))
  else
    allocate(latlon(nalloc, 2))
  endif

  iidx(1) = 1 ! Lat
  iidx(2) = 2 ! Lon
  if (color_map) iidx(3) = 3 ! if color
  ofs = 0
  do j=2,nproc
    if (ODBMP_testready(j)) then
!--   Lat
      ista=ofs+1
      iend=ista+nrglb(j)-1
      CALL mpl_recv(latlon(ista:iend,iidx(1)),ksource=j, ktag=100+j,&
       &kount=recv_count, kfrom=recv_from, krecvtag=recv_tag)
    endif
    if (ODBMP_testready(j)) then
!--   Lon
      ista=ofs+1
      iend=ista+nrglb(j)-1
      CALL mpl_recv(latlon(ista:iend,iidx(2)),ksource=j, ktag=200+j,&
       &kount=recv_count, kfrom=recv_from, krecvtag=recv_tag)
    endif
    if (color_map) then
      if (ODBMP_testready(j)) then
!--   Color
        ista=ofs+1
        iend=ista+nrglb(j)-1
        CALL mpl_recv(latlon(ista:iend,iidx(3)),ksource=j, ktag=300+j,&
         &kount=recv_count, kfrom=recv_from, krecvtag=recv_tag)
      endif
    endif
    ofs = ofs + recv_count
  enddo

  latlon(ofs+1:ofs+nrows,iidx(1)) = d(1:nrows,idx(1))
  latlon(ofs+1:ofs+nrows,iidx(2)) = d(1:nrows,idx(2))
  if (color_map) latlon(ofs+1:ofs+nrows,iidx(3)) = d(1:nrows,idx(3))

  ofs = ofs + nrows
  if (ofs /= nrsum) then
    CALL ODB_abort(&
     &'trajplot',&
     &'Invalid no. of (lat,lon) values received',&
     &ofs)
  endif

  if (nextra > 0) then
    write(0,*)&
     &'*** Preparing the wrap-around zone. '//&
     &'No. of extra points =',&
     &nextra

    kk = 0
    do j=1,nrsum
      if ( latlon(j,iidx(2)) >= -180D0.and.&
       &latlon(j,iidx(2)) <= -180D0 + tol(2) ) then
        kk = kk + 1
      endif
    enddo

    if (kk /= nextra) then
      CALL ODB_abort(&
       &'trajplot',&
       &'Invalid no. of (lat,lon) values at wrap-around zone',&
       &kk)
    endif

    kk = 0
    do j=1,nrsum
      if ( latlon(j,iidx(2)) >= -180D0.and.&
       &latlon(j,iidx(2)) <= -180D0 + tol(2) ) then
        kk = kk + 1
        latlon(nrsum + kk, iidx(2)) =latlon(j, iidx(2)) + 360D0
        latlon(nrsum + kk, iidx(1)) =latlon(j, iidx(1))
      endif
    enddo
  endif
else
  if (ODBMP_testready(-root)) then
!--   Lat
    CALL mpl_send(d(1:nrows,idx(1)),kdest=root,ktag=100+myproc)
  endif
  if (ODBMP_testready(-root)) then
!--   Lon
    CALL mpl_send(d(1:nrows,idx(2)),kdest=root,ktag=200+myproc)
  endif
  if (color_map) then
    if (ODBMP_testready(-root)) then
!--   Color
      CALL mpl_send(d(1:nrows,idx(3)),kdest=root,ktag=300+myproc)
    endif
  endif
endif

if (.not.is_pipe) CALL ps(0,pid,myproc,'trajplot: HighWaterMark (HWM) memory usage ?')

deallocate(d)

if (myproc /= 1) goto 99

nrows = nrsum + nextra
write(0,*)'*** No. of plotting markers = ',nrows

plotfile = trim(output)//'/'//trim(cview)//'.obs'
open(1, file=trim(plotfile), status='unknown', form='unformatted')
call codb_getenv('ODB_VIEWER_TEXT_1',text)
if (text == ' ') then
  if (is_table) then
    text = ' Table : '//trim(cview(2:))
  else
    text = ' View  : '//trim(cview)
  endif
else
  if (text == '<EMPTY>') text = ' '
endif
write(1) text

call codb_getenv('ODB_VIEWER_TEXT_2',text)
if (text == ' ') then
  write(text,*) 'Size  : ',nrows_saved,' observations'
else
  if (text == '<EMPTY>') text = ' '
endif
write(1) text
!      if (has_varno) then
!         write(1,*) 'Color = varno'
!      else if (has_codetype) then
!         write(1,*) 'Color = codetype'
!      else if (has_obstype) then
!         write(1,*) 'Color = obstype'
!      else
call codb_getenv('ODB_VIEWER_TEXT_3',text)
if (text == '<EMPTY>') text = ' '
write(1) text
!      endif

if (dupl_removal) then
  write(0,*)'*** Duplicate removal : Set size =',nrows,' ...'

  allocate(dupl_with(nrows))

  ndupl = ODB_duplchk(&
   &latlon, nrows, size(latlon,dim=2), size(tol(1:2)),&
   &iidx(1:2), tol(1:2), dupl_with)

  rvalue = 0
  rvalue = huge(rvalue)

  true_nrows = 0
  do j=1,nrows
    if (dupl_with(j) == 0) then
      true_nrows = true_nrows + 1
    else
      latlon(j,iidx(1)) = rvalue ! To be discarded
    endif
  enddo

  deallocate(dupl_with)

  write(0,*)'*** Keysorting : Set size =',nrows,' ...'
  allocate(idxvec(nrows))
  CALL keysort(rc, latlon, nrows, key=iidx(1), method=1,&
   &index=idxvec, init=.TRUE.)

  nrows = true_nrows
  write(0,*)'*** No. of markers = ',nrows

  do j=1,nrows
    kk = idxvec(j)
    if (latlon(kk,iidx(2)) > 180) then
      latlon(kk,iidx(2)) = latlon(kk,iidx(2)) - 360
    endif
  enddo
endif

write(1) nrows

if (has_coord) then
  allocate(temp(nrows))
  if (allocated(idxvec)) then
    temp(1:nrows) = latlon(idxvec(1:nrows),iidx(1))
    write(1) temp
    temp(1:nrows) = latlon(idxvec(1:nrows),iidx(2))
    write(1) temp
    if (color_map) then
      temp(1:nrows) = color_default
      where (latlon(idxvec(1:nrows), iidx(3)) >= value_min .AND. &
             latlon(idxvec(1:nrows), iidx(3)) <= value_max)
        temp(1:nrows) = value2color(int(latlon(idxvec(1:nrows), iidx(3))))
      end where
    else
      temp(1:nrows) = color_default
    endif
    write(1) temp
  else
    temp(1:nrows) = latlon(1:nrows,iidx(1))
    write(1) temp
    temp(1:nrows) = latlon(1:nrows,iidx(2))
    write(1) temp
    if (color_map) then
      temp(1:nrows) = color_default
      where (latlon(1:nrows, iidx(3)) >= value_min .AND. &
             latlon(1:nrows, iidx(3)) <= value_max)
        temp(1:nrows) = value2color(int(latlon(1:nrows, iidx(3))))
      end where
    else
      temp(1:nrows) = color_default
    endif
    write(1) temp
  endif
  deallocate(temp)
  1000 format((e15.7,1x,e15.7,1x,f4.1))
endif

close(1)

99 continue

if (allocated(idxvec)) deallocate(idxvec)
if (allocated(d))      deallocate(d)
if (allocated(latlon)) deallocate(latlon)
if (allocated(value2color)) deallocate(value2color)

if (myproc == 1) then
  options = '-dGIF -l'//trim(cview)
  if (.not.has_reporter) options = trim(options)//' -s' ! show-options to run 'xv'
  call system(&
   &'cd '//trim(output)//&
   &'; $ODB_PLOTTER '//trim(options)//' -b'//trim(plotfile))
endif

END SUBROUTINE trajplot
