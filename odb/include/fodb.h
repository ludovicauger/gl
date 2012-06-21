#if INT_VERSION == 4

#define GEN_TYPE       INTEGER_M
#define GEN_GET        ODB_iget
#define GEN_PUT        ODB_iput
#define GEN_GETNAME   'ODB_iget'
#define GEN_PUTNAME   'ODB_iput'
#define GEN_CODB_GET  cODB_iget
#define GEN_CODB_PUT  cODB_iput
#define GEN_INC        1
#define GEN_CTRLW_SORT ODB_ictrlw_sort

#elif REAL_VERSION == 4

#define GEN_TYPE       REAL_M
#define GEN_GET        ODB_rget
#define GEN_PUT        ODB_rput
#define GEN_GETNAME   'ODB_rget'
#define GEN_PUTNAME   'ODB_rput'
#define GEN_CODB_GET  cODB_rget
#define GEN_CODB_PUT  cODB_rput
#define GEN_INC        1
#define GEN_CTRLW_SORT ODB_rctrlw_sort

#elif REAL_VERSION == 8

#define GEN_TYPE       REAL_B
#define GEN_GET        ODB_dget
#define GEN_PUT        ODB_dput
#define GEN_GETNAME   'ODB_dget'
#define GEN_PUTNAME   'ODB_dput'
#define GEN_CODB_GET  cODB_dget
#define GEN_CODB_PUT  cODB_dput
#define GEN_INC        2
#define GEN_CTRLW_SORT ODB_dctrlw_sort

#else

#error No datatype given

#endif

#if defined(INT_VERSION) || defined(REAL_VERSION)

FUNCTION GEN_GET(handle, dtname, d, nrows, ncols,&
    &poolno, colget, colpack, index, sorted)&
    &RESULT(rc)

INTEGER_M, intent(in)           :: handle
character(len=*), intent(in)  :: dtname
GEN_TYPE, intent(inout)       :: d(:,0:)
INTEGER_M, intent(inout)        :: nrows
INTEGER_M, intent(inout), optional :: ncols
INTEGER_M, intent(in), optional :: poolno
logical, intent(in), optional :: colget(:), colpack(:)
INTEGER_M, intent(out),optional :: index(:)
logical, intent(in), optional :: sorted
INTEGER_M :: rc, ipoolno
INTEGER_M :: i, j, nra, nview_info, jcol
INTEGER_M :: nrows_in, ncols_out, offset, info(3)
INTEGER_M :: nrows_out, ireplicate_PE
INTEGER_M :: ldimd, nlastrow, targetPE
INTEGER_M :: scalef, ndupl, view_info(1)
INTEGER_M, allocatable :: iflag(:)
logical  , allocatable :: takethis(:)
INTEGER_M :: npes
logical is_table, has_index, want_sorted, has_anyflp, is_replicated
logical has_select_distinct
INTEGER_M :: nkey, maxbits, vhandle
INTEGER_M, allocatable :: mkeys(:)
INTEGER_M, allocatable  :: nrowvec(:)
GEN_TYPE, allocatable :: dtmp(:,:)
GEN_TYPE, allocatable :: tol(:)
INTEGER_M, allocatable :: colidx(:), dupl_with(:), dupl_index(:), k(:)
INTEGER_M, allocatable :: opponent(:)
INTEGER_M :: joppo, noppo, istart_proc
INTEGER_M :: fast_physproc, xfast
fast_physproc(xfast) = mod(xfast-1,ODBMP_nproc)+1

has_select_distinct = .FALSE.
has_index = present(index)
if (has_index) then
  if (size(index) < nrows_out) then
    CALL ODB_abort(&
         &GEN_GETNAME,&
         &'Index vector supplied is too short in VIEW="'//&
         &trim(dtname)//'"',&
         &size(index) - nrows_out)
    rc = -4
    return
  endif
endif

is_table = .FALSE.
if (len(dtname) >= 1) then
  is_table = (dtname(1:1) == '@')
endif

#if defined(INT_VERSION)

!--   Verify that no FLOATING POINT NUMBERS or STRINGs will be
!     attempted to fetch into the INTEGER user space, since
!     this cannot be done w/o truncation/loss of precision

rc = ODB_getprecision(handle, dtname, maxbits, has_anyflp)

if (maxbits > 32 .or. has_anyflp) then
  CALL ODB_abort(&
       &GEN_GETNAME,&
       &'Data precision inconsistency. '//&
       &'Illegal attempt to get (REAL-)data VIEW/TABLE="'//&
       &trim(dtname)//'" into INTEGER-buffer',&
       &rc)
  return
endif
#endif

rc = 0
ldimd = size(d, dim=1)
ncols_out = size(d, dim=2) - 1
if (present(ncols)) then
  ncols_out = min(ncols,ncols_out)
endif
nrows_in = nrows
nrows_out = 0
ireplicate_PE = 0
offset = 0

if (ldimd < nrows_in) then
  rc = ldimd - nrows_in
  CALL ODB_abort(&
       &GEN_GETNAME,&
       &'The actual no. of rows is less than specified in TABLE/VIEW="'//&
       &trim(dtname)//'"',&
       &rc)
  return
endif

want_sorted = .TRUE.
if (present(sorted)) want_sorted = sorted

if (db_trace) then
  info(1) = ldimd
  info(2) = nrows_in
  info(3) = ncols_out
  CALL cODB_trace(handle, 1,&
         &GEN_GETNAME//':'//trim(dtname), info, size(info))
endif

if (check(handle, GEN_GETNAME)) then
  allocate(iflag(ncols_out))

  if (present(colget) .or. present(colpack)) then
    iflag(:) = 0
  else
    iflag(:) = def_flag
  endif

  if (present(colget)) then
    do i=1,min(ncols_out,size(colget))
      if (colget(i)) iflag(i) = iflag(i) + flag_get
    enddo
  endif

  if (present(colpack)) then
    do i=1,min(ncols_out,size(colpack))
      if (colpack(i)) iflag(i) = iflag(i) + flag_pack
    enddo
  endif

  allocate(takethis(0:ncols_out))
  takethis(0) = .TRUE.
  do i=1,ncols_out
    takethis(i) = (IAND(iflag(i),flag_get) == flag_get)
  enddo

  scalef = db(handle)%scalef

  ipoolno = get_poolno(handle, poolno)

  nview_info = 0
  view_info(:) = 0

  if (is_table) then
    has_select_distinct = .FALSE.
    npes = 0
  else
    CALL cODB_get_view_info(handle, dtname, view_info, size(view_info), nview_info)
    has_select_distinct = (nview_info >= 1 .AND. view_info(1) > 0)
    vhandle = ODB_gethandle(handle, dtname)
    CALL cODB_restore_peinfo(vhandle, ireplicate_PE, npes)
  endif

  is_replicated = (ireplicate_PE /= 0)

  if (npes == 0) then
    CALL & 
       GEN_CODB_GET &
            &(handle, ipoolno,&
            &dtname, d(1,0), offset, ldimd,&
            &nrows_in, ncols_out, &
            &scalef, iflag, -1,&
            &rc)

    if (rc < 0) then
      CALL ODB_abort(&
             &GEN_GETNAME,&
             &'Cannot get data for VIEW/TABLE="'//&
             &trim(dtname)//'"',&
             &rc)
      return
    endif

    nrows_out = rc
  else

    if (is_replicated) then
      CALL cODB_get_rowvec(handle, ipoolno,&
            &dtname,&
            &nrows_in, 1,&
            &rc)
      npes = ODBMP_nproc
      allocate(nrowvec(npes))
      nrowvec(:) = 0
      nrowvec(ODBMP_myproc) = nrows_in
      CALL ODBMP_global('SUM', nrowvec)
    else
      allocate(nrowvec(npes))
      CALL cODB_get_rowvec(handle, ipoolno,&
            &dtname,&
            &nrowvec, npes,&
            &rc)
    endif

    nrows_in = maxval(nrowvec(:))
    nra = nrows_in + mod(nrows_in+1,2)
    allocate(dtmp(nra,0:ncols_out))

    if (nrows_in > 0) then
      dtmp(1:nrows_in,0) = 0
      do jcol=1,ncols_out
        if (.not.takethis(jcol)) dtmp(1:nrows_in,jcol) = 0
      enddo
    endif

    nlastrow = 0

    if (is_replicated) then
      CALL &
         GEN_CODB_GET &
             &(handle, ipoolno,&
             &dtname, dtmp, offset, nra,&
             &nrowvec(ODBMP_myproc), ncols_out, &
             &scalef, iflag, 1,&
             &rc)

      if (rc /= nrowvec(ODBMP_myproc)) then
        CALL ODB_abort(&
                &GEN_GETNAME,&
                &'Cannot get local replicated data for VIEW="'//&
                &trim(dtname)//'"',&
                &ipoolno)
        rc = -2
        return
      endif

      CALL ODBMP_exchange2(d,nlastrow,dtmp,nrowvec,ncols_out,takethis)
    else
      allocate(opponent(ODBMP_nproc+1))

      nlastrow = 0
      istart_proc = 0
      OPPONENT_LOOP: do while (istart_proc < npes)
        noppo = ODBMP_setup_exchange(opponent, start_proc=istart_proc)
        istart_proc = istart_proc + ODBMP_nproc

        do joppo=1,noppo
          j = opponent(joppo)
          if (j > 0 .and. j <= npes) then
            targetPE = fast_physproc(j)

            CALL &
               GEN_CODB_GET &
                 &(handle, ipoolno,&
                 &dtname, dtmp, offset, nra,&
                 &nrowvec(j), ncols_out, &
                 &scalef, iflag, j,&
                 &rc)

            if (rc /= nrowvec(j)) then
              CALL ODB_abort(&
                   &GEN_GETNAME,&
                   &'Cannot get parallel data for VIEW="'//&
                   &trim(dtname)//'"',&
                   &j)
              rc = -2
              return
            endif

            CALL ODBMP_exchange1(targetPE,&
                                 d,nlastrow,&
                                 dtmp,nrowvec(j),ncols_out,takethis)
          endif

          if (istart_proc < npes .OR. joppo < noppo) then
!-- Do all but very last barrier
            CALL ODBMP_sync()
          endif
        enddo ! do joppo=1,noppo
      enddo OPPONENT_LOOP

      deallocate(opponent)
    endif

    deallocate(dtmp)
    deallocate(nrowvec)

    nrows_out = nlastrow

    rc = nlastrow

    if (nlastrow /= nrows) then
      rc = nrows - nlastrow
      CALL ODB_abort(&
             &GEN_GETNAME, &
             &'Unable to get ALL parallel data in VIEW="'//&
             &trim(dtname)//'"',&
             &rc)
      rc = -3
      return
    endif

    call ODB_ctrlw_sort(d, nrows_out, takethis)
  endif

  if (has_select_distinct .AND. &
!-wrong      (ireplicate_PE == ODBMP_myproc .OR. ireplicate_PE == -1) .AND. &
      nrows_out > 0 .AND. ncols_out > 0) then

     allocate(colidx(ncols_out))
     allocate(tol(ncols_out))
     allocate(dupl_with(nrows_out))
     allocate(dupl_index(nrows_out))

     do j=1,ncols_out
       colidx(j) = j
       tol(j) = 0
     enddo

     if (has_index) then
       do i=1,nrows_out
         dupl_index(i) = index(i)
       enddo
     else
       do i=1,nrows_out
         dupl_index(i) = i
       enddo
     endif

     ndupl = ODB_duplchk(d(:,1:), nrows_out, ncols_out, ncols_out, &
                         colidx, tol, dupl_with, idx=dupl_index)

!     write(0,*)'---> ndupl=',ndupl

     if (ndupl > 0) then
       nra = (nrows_out - ndupl) + mod((nrows_out - ndupl)+1,2)
       allocate(dtmp(nrows_out - ndupl, 0:ncols_out))
       allocate(k(ncols_out))

       do j=1,ncols_out
         k(j) = 0
         do i=1,nrows_out
           if (dupl_with(i) == 0) then
             k(j) = k(j) + 1
             dtmp(k(j),j) = d(i,j) 
           endif
         enddo
       enddo

       ! if (ANY(k(:) != nrows_out - ndupl)) then abort

       deallocate(k)
       nrows_out = nrows_out - ndupl

       do j=1,ncols_out
         do i=1,nrows_out
           d(i,j) = dtmp(i,j)
         enddo
       enddo
       !-- This not supposed to be updatable, so put control word to zero
       d(1:nrows_out,0) = 0

       !-- And this is how much valid data we have left in the d-matrix
       nrows = nrows_out

       deallocate(dtmp)
     endif

     deallocate(colidx)
     deallocate(tol)
     deallocate(dupl_with)
     deallocate(dupl_index)
  endif

  if (want_sorted) then
    CALL cODB_sortkeys(handle, dtname, 0, idummy, nkey)
  else
    nkey = -1
  endif

  if (nkey > 0 .and. .not. is_table) then
    allocate(mkeys(nkey))
    mkeys(:) = 0
    CALL cODB_sortkeys(handle, dtname, nkey, mkeys, rc)

!--   Plus one to account the col#0
!     Accumulate only active columns in the range of [1..ncols_out] or [-ncols_out..-1]
    nkey = 0
    do j=1,size(mkeys)
      if (mkeys(j) ==     0) cycle
      if (mkeys(j) >  ncols_out) cycle
      if (mkeys(j) < -ncols_out) cycle
      if (.not.takethis(abs(mkeys(j)))) cycle
      nkey = nkey + 1
      if (mkeys(j) > 0) then
        mkeys(nkey) = mkeys(j) + 1 ! Ascending sort
      else if (mkeys(j) < 0) then
        mkeys(nkey) = mkeys(j) - 1 ! Descending sort
      endif
    enddo

    if (nkey > 0) then
      if (has_index) then
        CALL keysort(rc, d, nrows_out, &
               &multikey=mkeys(1:nkey), method=1,&
               &index=index(1:nrows_out), init=.TRUE.)
      else
        CALL keysort(rc, d, nrows_out, &
               &multikey=mkeys(1:nkey), method=1)
      endif
    endif

    deallocate(mkeys)
  endif

  if (allocated(iflag))    deallocate(iflag)
  if (allocated(takethis)) deallocate(takethis)
endif ! if (check(handle, GEN_GETNAME))

if (present(ncols)) ncols = ncols_out

CALL cODB_trace(handle, 0,&
    &GEN_GETNAME//':'//trim(dtname), idummy, 0)
END FUNCTION GEN_GET


FUNCTION GEN_PUT(handle, dtname, d, nrows, ncols,&
    &poolno, colput, colpack, sorted) &
    &RESULT(rc)
INTEGER_M, intent(in)           :: handle
character(len=*), intent(in)  :: dtname
GEN_TYPE, intent(inout)       :: d(:,0:)
INTEGER_M, intent(in)              :: nrows
INTEGER_M, intent(inout), optional :: ncols
INTEGER_M, intent(in), optional :: poolno
logical, intent(in), optional :: colput(:), colpack(:)
logical, intent(in), optional :: sorted
INTEGER_M :: rc, ipoolno
INTEGER_M :: i, j, jcol
INTEGER_M :: nrows_out, nra
INTEGER_M :: nrows_in, ncols_out, offset
INTEGER_M :: ldimd, ireplicate_PE, info(3)
INTEGER_M :: scalef, icount, npes, nlastrow
logical is_table, is_replicated, do_sort
GEN_TYPE :: rnumber
INTEGER_M :: glbNpools, targetPE
GEN_TYPE, allocatable :: dtmp(:,:)
INTEGER_M, allocatable :: ipool(:), npoollen(:), npoolptr(:)
INTEGER_M, allocatable :: nrowvec(:)
INTEGER_M, allocatable :: iflag(:)
logical  , allocatable :: takethis(:)
INTEGER_M, allocatable :: opponent(:)
INTEGER_M :: joppo, noppo, istart_proc
INTEGER_M :: fast_physproc, xfast
INTEGER_M :: ipoolno_save
fast_physproc(xfast) = mod(xfast-1,ODBMP_nproc)+1

is_table = .FALSE.
if (len(dtname) >= 1) then
  is_table = (dtname(1:1) == '@')
endif

rc = 0
ireplicate_PE = 0
offset = 0

ipoolno = get_poolno(handle, poolno)

if ( is_table .and. (&
    &.not. valid_pool(ipoolno) .or. ipoolno == -1) ) then
  CALL ODB_abort(&
       &GEN_PUTNAME,&
       &'A valid local pool is required for TABLE put : "'//&
       &trim(dtname)//'"',&
       &ipoolno,&
       &.FALSE.)
  rc = -1
  return
endif

ipoolno_save = ipoolno

ldimd = size(d, dim=1)
nrows_in = nrows
ncols_out = size(d, dim=2) - 1
if (present(ncols)) then
  ncols_out = min(ncols,ncols_out)
endif
rnumber = 0

if (ldimd < nrows_in) then
  rc = ldimd - nrows_in
  CALL ODB_abort(&
       &GEN_PUTNAME,&
       &'The actual no. of rows is less than specified in TABLE/VIEW="'//&
       &trim(dtname)//'"',&
       &rc)
  return
endif

do_sort = .FALSE.
if (present(sorted)) do_sort = sorted

if (db_trace) then
  info(1) = ldimd
  info(2) = nrows_in
  info(3) = ncols_out
  CALL cODB_trace(handle, 1,&
       &GEN_PUTNAME//':'//trim(dtname), info, size(info))
endif

if (check(handle, GEN_PUTNAME)) then
  allocate(iflag(ncols_out))

  if (present(colput) .or. present(colpack)) then
    iflag(:) = 0
  else
    iflag(:) = def_flag
  endif

  if (present(colput)) then
    do i=1,min(ncols_out,size(colput))
      if (colput(i)) iflag(i) = iflag(i) + flag_put
    enddo
!== Not putting back anything ==> skip extra processing
    if (ALL(iflag(:) == 0)) goto 9999
  endif

  if (present(colpack)) then
    do i=1,min(ncols_out,size(colpack))
      if (colpack(i)) iflag(i) = iflag(i) + flag_pack
    enddo
  endif

  allocate(takethis(0:ncols_out))
  takethis(0) = .TRUE.
  do i=1,ncols_out
    takethis(i) = (IAND(iflag(i),flag_put) == flag_put)
  enddo

  scalef = db(handle)%scalef

  if (is_table) then
!--   A table

!..   Note: Control word (column#0) is overwritten in the case of a table

    if (nrows_in > 0) then
      CALL cODB_put_control_word(d(1,0), GEN_INC, &
                                 0, nrows_in, 0, &
                                 ipoolno, scalef, 0)
    endif

    npes = 0
  else
    CALL cODB_get_npes(handle, ipoolno,&
          &dtname, ireplicate_PE, rc)
    is_replicated = (ireplicate_PE /= 0)

    if (rc < 0) then
      CALL ODB_abort(&
             & GEN_PUTNAME, &
             &'Cannot get NPES for VIEW="'//&
             &trim(dtname)//'"',&
             &rc)
      return
    endif

    npes = rc

    if (is_replicated .or. npes == 0) then
!--   A replicated view; forget the "ipoolno"; it'll be determined 
!     from the control word, column#0
!     Note: Only local pools with local data mods will be affected
!           thus no message passing is involved

      icount = 0      
      if (nrows_in > 0) then
        allocate(ipool(nrows_in))
        CALL cODB_get_poolnos(d(1,0), GEN_INC, &
                              0, nrows_in, 0, &
                              scalef, ipool)

        do j=1,nrows_in
          ipoolno = ipool(j)
          if (fast_physproc(ipoolno) /= ODBMP_myproc) then
            icount = icount + 1
            ipool(j) = -1
          endif
        enddo

        if (icount > 0) then
          CALL cODB_mask_control_word(d(1,0), GEN_INC, &
                                      0, nrows_in, 0, &
                                      ipool)
        endif

        deallocate(ipool)
      endif

!-- Try to avoid unnecessary sorting and you will possibly save 
!   a considerable amount of memory !!

      if (do_sort .or. icount > 0 .or. is_replicated) then
        call ODB_ctrlw_sort(d, nrows_in, takethis)
        nrows_in = nrows_in - icount
      endif
    else
      call ODB_ctrlw_sort(d, nrows_in, takethis)

      allocate(npoollen(npes))
      allocate(npoolptr(npes))

      if (nrows_in > 0) then
        allocate(ipool(nrows_in))
        CALL cODB_get_poolnos(d(1,0), GEN_INC, &
            & 0, nrows_in, 0, &
            & scalef, ipool)
        do ipoolno=1,npes
          npoollen(ipoolno) = count(ipool(:) == ipoolno)
        enddo
        deallocate(ipool)
      else
        npoollen(:) = 0
      endif

      npoolptr(1) = 0
      do ipoolno=2,npes
        npoolptr(ipoolno) = npoolptr(ipoolno-1) + npoollen(ipoolno-1)
      enddo

      allocate(nrowvec(npes))

      CALL cODB_get_rowvec(handle, -1,&
             &dtname,&
             &nrowvec, npes,&
             &rc)

      nrows_in = sum(nrowvec(:))

      CALL ODBMP_global('SUM', nrowvec)

      nrows_out = 0
      do j=1,npes
        if (fast_physproc(j) == ODBMP_myproc) then
          nrows_out = nrows_out + nrowvec(j)
        endif
      enddo

      deallocate(nrowvec)

      nra = nrows_out + mod(nrows_out+1,2)
      allocate(dtmp(nra,0:ncols_out))

      if (nrows_out > 0) then
        dtmp(1:nrows_out,0) = 0
        do jcol=1,ncols_out
          if (.not.takethis(jcol)) dtmp(1:nrows_out,jcol) = 0
        enddo
      endif

      allocate(opponent(ODBMP_nproc+1))

      nlastrow = 0
      istart_proc = 0
      OPPONENT_LOOP: do while (istart_proc < npes)
        noppo = ODBMP_setup_exchange(opponent, start_proc=istart_proc)
        istart_proc = istart_proc + ODBMP_nproc

        do joppo=1,noppo
          j = opponent(joppo)
          if (j > 0 .and. j <= npes) then
            targetPE = fast_physproc(j)

            CALL ODBMP_exchange1(targetPE,&
                            &dtmp,nlastrow,&
                            &d(npoolptr(j)+1:npoolptr(j)+npoollen(j),:),&
                            &npoollen(j),ncols_out,takethis)
          endif

          if (istart_proc < npes .OR. joppo < noppo) then
!-- Do all but very last barrier
            CALL ODBMP_sync()
          endif
        enddo ! do joppo=1,noppo
      enddo OPPONENT_LOOP

      deallocate(opponent)
      deallocate(npoollen)
      deallocate(npoolptr)

      if (nlastrow == nrows_out) then
        if (nlastrow > 0) then
          CALL ODB_ctrlw_sort(dtmp, nlastrow, takethis)

          offset = 0
          ipoolno = -1
          CALL &
            GEN_CODB_PUT &
                &(handle, ipoolno,&
                &dtname, dtmp, offset, nra,&
                &nlastrow, ncols_out, &
                &scalef, iflag, -1,&
                &rc)

          if (rc /= nlastrow) then
            CALL ODB_abort(&
                  &GEN_PUTNAME, &
                  &'Cannot put parallel data for VIEW="'//&
                  &trim(dtname)//'"',&
                  &rc)
            rc = -2
            return
          endif
        endif
      else
        write(0,*)'nrows_out, nlastrow=',nrows_out, nlastrow
        CALL ODB_abort(&
                &GEN_PUTNAME, &
                &'Unable to put ALL parallel data in VIEW="'//&
                &trim(dtname)//'"',&
                &nrows_out-nlastrow)
        rc = -3
        return
      endif

      deallocate(dtmp)

      rc = nrows_out

      nrows_in = 0 ! Put already performed
    endif ! if (is_replicated .or. npes == 0) then ... else
  endif ! if (is_table) then ... else

  if (nrows_in > 0) then

!--   This is for TABLEs or replicated VIEWs or non-shuffled VIEWs only

    if (nrows_in >= scalef) then
      rc = scalef - nrows_in
      CALL ODB_abort(&
             &GEN_PUTNAME, &
             &'Too many rows vs. scalef VIEW/TABLE="'//&
             &trim(dtname)//'"',&
             &rc)
      return
    endif

    CALL &
       GEN_CODB_PUT &
          &(handle, ipoolno_save,&
          &dtname, d(1,0), offset, ldimd,&
          &nrows_in, ncols_out,             &
          &scalef, iflag, -1,&
          &rc)

    if (rc < 0) then
      CALL ODB_abort(&
             &GEN_PUTNAME, &
             &'Cannot put data for VIEW/TABLE="'//&
             &trim(dtname)//'"',&
             &rc)
      return
    endif
  endif

9999 continue
  if (allocated(iflag))    deallocate(iflag)
  if (allocated(takethis)) deallocate(takethis)
endif ! if (check(handle, GEN_PUTNAME))

if (present(ncols)) ncols = ncols_out

CALL cODB_trace(handle, 0,&
    &GEN_PUTNAME//':'//trim(dtname), idummy, 0)
END FUNCTION GEN_PUT

SUBROUTINE GEN_CTRLW_SORT(d, nrows_in, takethis)
implicit none
GEN_TYPE, intent(inout) :: d(:,0:)
INTEGER_M, intent(in)   :: nrows_in
logical, intent(in)     :: takethis(0:)
INTEGER_M :: ctrlw(nrows_in), ctrlw_index(nrows_in)
INTEGER_M :: rc, j, imaxcol
if (nrows_in > 0) then
  CALL cODB_get_control_word(d(1,0), GEN_INC, 0, nrows_in, 0, ctrlw)
  CALL keysort(rc, ctrlw, nrows_in, method=1, &
               index=ctrlw_index, init=.TRUE.)
  imaxcol = min(size(d,dim=2),size(takethis)) - 1
  do j=0,imaxcol
    if (j > 0 .and. .not. takethis(j)) cycle
!OCL NOVREC
    d(1:nrows_in,j) = d(ctrlw_index(1:nrows_in),j)
  enddo
endif
END SUBROUTINE GEN_CTRLW_SORT

#ifndef NO_UNDEF
#undef GEN_TYPE
#undef GEN_GET
#undef GEN_PUT
#undef GEN_GETNAME
#undef GEN_PUTNAME
#undef GEN_CODB_GET
#undef GEN_CODB_PUT
#undef GEN_INC
#undef GEN_CTRLW_SORT
#endif

#endif
