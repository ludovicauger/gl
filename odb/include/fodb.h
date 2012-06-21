#if INT_VERSION == 4

#define GEN_TYPE       INTEGER(KIND=JPIM)
#define GEN_GET        ODB_iget
#define GEN_PUT        ODB_iput
#define GEN_GETNAME   'ODB_iget'
#define GEN_PUTNAME   'ODB_iput'
#define GEN_CODB_GET  cODB_iget
#define GEN_CODB_PUT  cODB_iput
#define GEN_INC        1
#define GEN_CTRLW_SORT ODB_ictrlw_sort
#define GEN_CTRLW_SORTNAME 'ODB_ictrlw_sort'
#define GEN_AE_DUMP_DATATYPE INT_VERSION

#elif REAL_VERSION == 8

#define GEN_TYPE       REAL(KIND=JPRB)
#define GEN_GET        ODB_dget
#define GEN_PUT        ODB_dput
#define GEN_GETNAME   'ODB_dget'
#define GEN_PUTNAME   'ODB_dput'
#define GEN_CODB_GET  cODB_dget
#define GEN_CODB_PUT  cODB_dput
#define GEN_INC        2
#define GEN_CTRLW_SORT ODB_dctrlw_sort
#define GEN_CTRLW_SORTNAME 'ODB_dctrlw_sort'
#define GEN_AE_DUMP_DATATYPE (REAL_VERSION * 100)

#else

#error No datatype given

#endif

#if defined(INT_VERSION) || defined(REAL_VERSION)

FUNCTION GEN_GET(handle, dtname, d, nrows, ncols,&
    &poolno, colget, colpack, index, sorted)&
    &RESULT(rc)

INTEGER(KIND=JPIM), intent(in)           :: handle
character(len=*), intent(in)  :: dtname
GEN_TYPE, intent(inout)       :: d(:,0:)
INTEGER(KIND=JPIM), intent(inout)        :: nrows
INTEGER(KIND=JPIM), intent(inout), optional :: ncols
INTEGER(KIND=JPIM), intent(in), optional :: poolno
logical, intent(in), optional :: colget(:), colpack(:)
INTEGER(KIND=JPIM), intent(out),optional :: index(:)
logical, intent(in), optional :: sorted
INTEGER(KIND=JPIM) :: rc, ipoolno
INTEGER(KIND=JPIM) :: i, j, nra, nview_info, jcol
INTEGER(KIND=JPIM) :: nrows_in, ncols_out, offset, info(3)
INTEGER(KIND=JPIM) :: nrows_out, ireplicate_PE
INTEGER(KIND=JPIM) :: ldimd, nlastrow, targetPE
INTEGER(KIND=JPIM) :: scalef, ndupl, view_info(1)
INTEGER(KIND=JPIM), allocatable :: iflag(:)
logical  , allocatable :: takethis(:)
INTEGER(KIND=JPIM) :: npes, nrows_in_arr(1)
INTEGER(KIND=JPIM) :: idummy, idummy_arr(0)
logical is_table, has_index, want_sorted, has_anyflp, is_replicated
logical has_select_distinct, LLsync, LLmpex1debug
character(len=1) env
INTEGER(KIND=JPIM) :: nkey, maxbits, vhandle
INTEGER(KIND=JPIM), allocatable :: mkeys(:)
INTEGER(KIND=JPIM), allocatable  :: nrowvec(:)
GEN_TYPE, allocatable :: dtmp(:,:)
GEN_TYPE, allocatable :: tol(:)
INTEGER(KIND=JPIM), allocatable :: colidx(:), dupl_with(:), dupl_index(:), k(:)
INTEGER(KIND=JPIM) :: opponent(ODBMP_NPROC+1)
     INTEGER(KIND=JPIM) :: joppo, noppo, loopcnt, jloop, ndata
INTEGER(KIND=JPIM) :: fast_physproc, xfast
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
         &GEN_GETNAME//':'//dtname, info, size(info))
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
    CALL cODB_get_view_info(handle, ctrim(dtname), view_info, size(view_info), nview_info)
    has_select_distinct = (nview_info >= 1 .AND. view_info(1) > 0)
    vhandle = ODB_gethandle(handle, dtname)
    CALL cODB_restore_peinfo(vhandle, ireplicate_PE, npes)
  endif

  is_replicated = (ireplicate_PE /= 0)

  if (npes == 0) then
    if (nrows_in > 0) then
      CALL init_region(d, size(d) * ODB_SIZEOF_INT * GEN_INC, UNDEFDB_actual)
      CALL & 
        GEN_CODB_GET &
            &(handle, ipoolno,&
            &ctrim(dtname), d(1,0), offset, ldimd,&
            &nrows_in, ncols_out, &
            &scalef, iflag, -1,&
            &rc)
      CALL cODB_ae_dump(handle, 1, scalef, ipoolno, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                        ldimd, nrows_in, ncols_out, d(1,0))
    endif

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
      nrows_in_arr(1) = 0
      CALL cODB_get_rowvec(handle, ipoolno,&
            &ctrim(dtname),&
            &nrows_in_arr, 1,&
            &rc)
      nrows_in = nrows_in_arr(1)
      npes = ODBMP_nproc
      allocate(nrowvec(npes))
      nrowvec(:) = 0
      nrowvec(ODBMP_myproc) = nrows_in
      CALL ODBMP_global('SUM', nrowvec)
    else
      allocate(nrowvec(npes))
      CALL cODB_get_rowvec(handle, ipoolno,&
            &ctrim(dtname),&
            &nrowvec, npes,&
            &rc)
    endif

    nrows_in = maxval(nrowvec(:))
    nra = ODB_lda(nrows_in)
    allocate(dtmp(nra,0:ncols_out))

    !-- do only the necessary initializations
    dtmp(:,0) = 0 ! control-word

    nlastrow = 0

    if (is_replicated) then
      CALL &
         GEN_CODB_GET &
             &(handle, ipoolno,&
             &ctrim(dtname), dtmp, offset, nra,&
             &nrowvec(ODBMP_myproc), ncols_out, &
             &scalef, iflag, 1,&
             &rc)

      CALL cODB_ae_dump(handle, 2, scalef, ipoolno, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                        nra, nrowvec(ODBMP_myproc), ncols_out, dtmp)

      if (rc /= nrowvec(ODBMP_myproc)) then
        CALL ODB_abort(&
                &GEN_GETNAME,&
                &'Cannot get local replicated data for VIEW="'//&
                &trim(dtname)//'"',&
                &ipoolno)
        rc = -2
        return
      endif

      if (nrows_in > 0) CALL ODBMP_exchange2(d,nlastrow,dtmp,nrowvec,ncols_out,takethis)
    else
      !*** Note: npes is a kind of no. of pools over all procs

      CALL cODB_getenv('ODB_MPEXCHANGE1_DEBUG', env)
      LLmpex1debug = (env == '1')

      loopcnt = (npes + ODBMP_nproc - 1)/ODBMP_nproc
      noppo = ODBMP_setup_exchange(opponent)

      LLsync = (npes < ODBMP_nproc   .OR. &
                noppo /= ODBMP_nproc .OR. &
                mod(npes,ODBMP_nproc) /= 0)

      if (LLmpex1debug) then
        write(6,*) ODBMP_myproc,';'//GEN_GETNAME//': ODBMP_nproc, ODBMP_myproc, npes, loopcnt, noppo, LLsync=', &
                                                     ODBMP_nproc, ODBMP_myproc, npes, loopcnt, noppo, LLsync
        write(6,*) ODBMP_myproc,';'//GEN_GETNAME//': view='//ctrim(dtname)
        write(6,*) ODBMP_myproc,';'//GEN_GETNAME//': opponent(:)=',opponent(:)
        write(6,*) ODBMP_myproc,';'//GEN_GETNAME//': size(nrowvec), nrowvec(:)=',size(nrowvec), nrowvec(:)
        write(6,*) ODBMP_myproc,';'//GEN_GETNAME//': size & shape of d   =',size(d)   , shape(d)
        write(6,*) ODBMP_myproc,';'//GEN_GETNAME//': size & shape of dtmp=',size(dtmp), shape(dtmp)
        call flush(6)
      endif

      CALL ODBMP_sync(where=0)
      do jloop=1,loopcnt
        if (LLmpex1debug) then
          write(6,*) ODBMP_myproc,';'//GEN_GETNAME//': >jloop=',jloop
          call flush(6)
        endif
        do joppo=1,noppo
          targetPE = opponent(joppo)
          if (LLmpex1debug) then
            write(6,*) ODBMP_myproc,';'//GEN_GETNAME//': >>>joppo, targetPE=',joppo,targetPE
            call flush(6)
          endif
          if (targetPE >= 1 .and. targetPE <= ODBMP_nproc) then
            j = targetPE + (jloop-1)*ODBMP_nproc !*** Pools j assigned in a round-robin fashion
            if (LLmpex1debug) then
              write(6,*) ODBMP_myproc,';'//GEN_GETNAME//': j, npes=',j,npes
              call flush(6)
            endif
            if (j <= npes) then
              if (LLmpex1debug) then
                write(6,*) ODBMP_myproc,';'//GEN_GETNAME//': j, nrowvec(j)=',j, nrowvec(j)
                call flush(6)
              endif
              CALL &
                 GEN_CODB_GET &
                 &(handle, ipoolno,&
                 &ctrim(dtname), dtmp, offset, nra,&
                 &nrowvec(j), ncols_out, &
                 &scalef, iflag, j,&
                 &rc)

              CALL cODB_ae_dump(handle, 3, scalef, ipoolno, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                                nra, nrowvec(j), ncols_out, dtmp)

              if (rc /= nrowvec(j)) then
                CALL ODB_abort(&
                     &GEN_GETNAME,&
                     &'Cannot get parallel data for VIEW="'//&
                     &trim(dtname)//'"',&
                     &j)
                rc = -2
                return
              endif
              ndata = nrowvec(j)
            else
              ndata = 0
            endif ! if (j <= npes) then ... else ..
            if (LLmpex1debug) then
              write(6,*) ODBMP_myproc,';'//GEN_GETNAME//': ==> j, nlastrow, ndata=',j, nlastrow, ndata
              call flush(6)
            endif
            CALL ODBMP_exchange1(targetPE,&
                                 d,nlastrow,&
                                 dtmp,ndata,ncols_out,takethis,LLmpex1debug)
            if (LLmpex1debug) then
              write(6,*) ODBMP_myproc,';'//GEN_GETNAME//': <== j, nlastrow, ndata=',j, nlastrow, ndata
              call flush(6)
            endif
          endif ! if (targetPE >= 1 .and. targetPE <= ODBMP_nproc) then ...
          if (LLsync) CALL ODBMP_sync(where=joppo)
        enddo ! do joppo=1,noppo
        if (.not.LLsync) CALL ODBMP_sync(where=jloop)
      enddo ! do jloop=1,loopcnt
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
    endif ! if (is_replicated) then ... else ...

    CALL cODB_ae_dump(handle, 4, scalef, ipoolno, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                      ldimd, nrows_out, ncols_out, d)

    call ODB_ctrlw_sort(d, nrows_out, takethis)

    CALL cODB_ae_dump(handle, 5, scalef, ipoolno, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                      ldimd, nrows_out, ncols_out, d)

  endif ! if (npes == 0) then ... else ...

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
       nra = ODB_lda(nrows_out - ndupl)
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

       CALL cODB_ae_dump(handle, 6, scalef, ipoolno, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                         ldimd, nrows_out, ncols_out, d)

       deallocate(dtmp)
     endif

     deallocate(colidx)
     deallocate(tol)
     deallocate(dupl_with)
     deallocate(dupl_index)
  endif

  if (want_sorted) then
    CALL cODB_sortkeys(handle, ctrim(dtname), 0, idummy_arr, nkey)
  else
    nkey = -1
  endif

  if (nkey > 0 .and. .not. is_table) then
    allocate(mkeys(nkey))
    mkeys(:) = 0
    CALL cODB_sortkeys(handle, ctrim(dtname), nkey, mkeys, rc)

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

        CALL cODB_ae_dump(handle, 7, scalef, ipoolno, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                          ldimd, nrows_out, ncols_out, d)
      else
        CALL keysort(rc, d, nrows_out, &
               &multikey=mkeys(1:nkey), method=1)

        CALL cODB_ae_dump(handle, 8, scalef, ipoolno, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                          ldimd, nrows_out, ncols_out, d)
      endif
    endif

    deallocate(mkeys)
  endif

  if (allocated(iflag))    deallocate(iflag)
  if (allocated(takethis)) deallocate(takethis)
endif ! if (check(handle, GEN_GETNAME))

if (present(ncols)) ncols = ncols_out

CALL cODB_trace(handle, 0,&
    &GEN_GETNAME//':'//dtname, idummy_arr, 0)
END FUNCTION GEN_GET


FUNCTION GEN_PUT(handle, dtname, d, nrows, ncols,&
    &poolno, colput, colpack, sorted) &
    &RESULT(rc)
INTEGER(KIND=JPIM), intent(in)           :: handle
character(len=*), intent(in)  :: dtname
GEN_TYPE, intent(inout)       :: d(:,0:)
INTEGER(KIND=JPIM), intent(in)              :: nrows
INTEGER(KIND=JPIM), intent(inout), optional :: ncols
INTEGER(KIND=JPIM), intent(in), optional :: poolno
logical, intent(in), optional :: colput(:), colpack(:)
logical, intent(in), optional :: sorted
INTEGER(KIND=JPIM) :: rc, ipoolno
INTEGER(KIND=JPIM) :: i, j, jcol
INTEGER(KIND=JPIM) :: nrows_out, nra
INTEGER(KIND=JPIM) :: nrows_in, ncols_out, offset
INTEGER(KIND=JPIM) :: ldimd, ireplicate_PE, info(3)
INTEGER(KIND=JPIM) :: scalef, icount, npes, nlastrow
logical is_table, is_replicated, do_sort, LLsync, LLmpex1debug
character(len=1) env
GEN_TYPE :: rnumber
INTEGER(KIND=JPIM) :: glbNpools, targetPE
INTEGER(KIND=JPIM) :: idummy, idummy_arr(0), nkey
GEN_TYPE, allocatable :: dtmp(:,:)
INTEGER(KIND=JPIM), allocatable :: ipool(:), npoollen(:), npoolptr(:)
INTEGER(KIND=JPIM), allocatable :: nrowvec(:)
INTEGER(KIND=JPIM), allocatable :: iflag(:)
INTEGER(KIND=JPIM), allocatable :: intd(:)
logical  , allocatable :: takethis(:)
INTEGER(KIND=JPIM) opponent(ODBMP_nproc+1)
INTEGER(KIND=JPIM) :: joppo, noppo, loopcnt, jloop, ipoolptr1, ipoolptr2, ndata
INTEGER(KIND=JPIM) :: fast_physproc, xfast
INTEGER(KIND=JPIM) :: ipoolno_save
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
       &GEN_PUTNAME//':'//dtname, info, size(info))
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
      allocate(intd(nrows_in))
      CALL cODB_put_control_word(intd, &
                                 0, nrows_in, 0, &
                                 ipoolno, scalef, 0)
      d(1:nrows_in,0) = intd(1:nrows_in)
      deallocate(intd)
    endif

    npes = 0
  else
    CALL cODB_get_npes(handle, ipoolno,&
          &ctrim(dtname), ireplicate_PE, rc)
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
        allocate(intd(nrows_in))
        intd(1:nrows_in) = d(1:nrows_in,0)
        CALL cODB_get_poolnos(intd, &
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
          CALL cODB_mask_control_word(intd, &
                                      0, nrows_in, 0, &
                                      ipool)
          d(1:nrows_in,0) = intd(1:nrows_in)
        endif

        deallocate(ipool)
        deallocate(intd)
      endif

!-- Was sorted i.e. ORDERBY/SORTBY was present ? If yes ==> *must* sort
     CALL cODB_sortkeys(handle, ctrim(dtname), 0, idummy_arr, nkey)

!-- Try to avoid unnecessary sorting and you will possibly save 
!   a considerable amount of memory !!

      if (do_sort .or. icount > 0 .or. is_replicated .or. nkey > 0) then
        CALL cODB_ae_dump(handle, -1, scalef, ipoolno_save, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                          ldimd, nrows_in, ncols_out, d)

        call ODB_ctrlw_sort(d, nrows_in, takethis)
        nrows_in = nrows_in - icount
      endif
    else
      CALL cODB_ae_dump(handle, -2, scalef, ipoolno_save, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                        ldimd, nrows_in, ncols_out, d)

      call ODB_ctrlw_sort(d, nrows_in, takethis)

      allocate(npoollen(npes))
      allocate(npoolptr(npes))

      if (nrows_in > 0) then
        allocate(ipool(nrows_in))
        allocate(intd(nrows_in))
        intd(1:nrows_in) = d(1:nrows_in,0)
        CALL cODB_get_poolnos(intd, &
            & 0, nrows_in, 0, &
            & scalef, ipool)
        do ipoolno=1,npes
          npoollen(ipoolno) = count(ipool(:) == ipoolno)
        enddo
        deallocate(ipool)
        deallocate(intd)
      else
        npoollen(:) = 0
      endif

      npoolptr(1) = 0
      do ipoolno=2,npes
        npoolptr(ipoolno) = npoolptr(ipoolno-1) + npoollen(ipoolno-1)
      enddo

      CALL cODB_getenv('ODB_MPEXCHANGE1_DEBUG', env)
      LLmpex1debug = (env == '1')

      allocate(nrowvec(npes))

      CALL cODB_get_rowvec(handle, -1,&
             &ctrim(dtname),&
             &nrowvec, npes,&
             &rc)

      nrows_in = sum(nrowvec(:))

      if (LLmpex1debug) then
        write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//':   nrows_in, npes, nrowvec(1:npes) [local]=',&
                   nrows_in, npes, nrowvec(:)
        call flush(6)
      endif

      CALL ODBMP_global('SUM', nrowvec)

      nrows_out = 0
      do j=1,npes
        if (fast_physproc(j) == ODBMP_myproc) then
          nrows_out = nrows_out + nrowvec(j)
        endif
      enddo

      if (LLmpex1debug) then
        write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': nrows_out, npes, nrowvec(1:npes) [global]=',&
                   nrows_out, npes, nrowvec(:)
        call flush(6)
      endif

      nra = ODB_lda(nrows_out)
      allocate(dtmp(nra,0:ncols_out))
      !-- do only the necessary initializations
      dtmp(:,0) = 0 ! control-word

      !*** Note: npes is a kind of no. of pools over all procs

      loopcnt = (npes + ODBMP_nproc - 1)/ODBMP_nproc
      noppo = ODBMP_setup_exchange(opponent)

      LLsync = (npes < ODBMP_nproc   .OR. &
                noppo /= ODBMP_nproc .OR. &
                mod(npes,ODBMP_nproc) /= 0)

      if (LLmpex1debug) then
        write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': ODBMP_nproc, ODBMP_myproc, npes, loopcnt, noppo, LLsync=', &
                                                     ODBMP_nproc, ODBMP_myproc, npes, loopcnt, noppo, LLsync
        write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': view='//ctrim(dtname)
        write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': opponent(:)=',opponent(:)
        write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': size(npoolptr), npoolptr(:)=',size(npoolptr), npoolptr(:)
        write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': size(npoollen), npoollen(:)=',size(npoollen), npoollen(:)
        write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': size & shape of d   =',size(d)   , shape(d)
        write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': size & shape of dtmp=',size(dtmp), shape(dtmp)
        call flush(6)
      endif

      CALL ODBMP_sync(where=0)
      nlastrow = 0
      do jloop=1,loopcnt
        if (LLmpex1debug) then
          write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': >jloop=',jloop
          call flush(6)
        endif
        do joppo=1,noppo
          targetPE = opponent(joppo)
          if (LLmpex1debug) then
            write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': >>> joppo, targetPE=',joppo,targetPE
            call flush(6)
          endif
          if (targetPE >= 1 .and. targetPE <= ODBMP_nproc) then
            j = targetPE + (jloop-1)*ODBMP_nproc !*** Pools j assigned in a round-robin fashion
            if (LLmpex1debug) then
              write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': j, npes=',j,npes
              call flush(6)
            endif
            if (j <= npes) then
              if (LLmpex1debug) then
                write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': j,nlastrow,npoolptr(j),npoollen(j)=',&
                                                             j,nlastrow,npoolptr(j),npoollen(j)
                call flush(6)
              endif
              if (npoollen(j) > 0) then
                ipoolptr1 = npoolptr(j)+1
                ipoolptr2 = npoolptr(j)+npoollen(j)
                ndata = npoollen(j)
              else
                ipoolptr1 = 0
                ipoolptr2 = 0
                ndata = 0
              endif
            else
              ipoolptr1 = 0
              ipoolptr2 = 0
              ndata = 0
            endif ! if (j <= npes) then ...
            if (LLmpex1debug) then
              write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': ==> j,nlastrow,ndata,ipoolptr1,ipoolptr2=',&
                                                               j,nlastrow,ndata,ipoolptr1,ipoolptr2
              call flush(6)
            endif
            CALL ODBMP_exchange1(targetPE,&
                              &dtmp,nlastrow,&
                              &d(ipoolptr1:ipoolptr2,:),&
                              &ndata,ncols_out,takethis,LLmpex1debug)
            if (LLmpex1debug) then
              write(6,*) ODBMP_myproc,';'//GEN_PUTNAME//': <== j,nlastrow,ndata,ipoolptr1,ipoolptr2=',&
                                                               j,nlastrow,ndata,ipoolptr1,ipoolptr2
              call flush(6)
            endif
          endif ! if (targetPE >= 1 .and. targetPE <= ODBMP_nproc) then ...
          if (LLsync) CALL ODBMP_sync(where=-joppo)
        enddo ! do joppo=1,noppo
        if (.not.LLsync) CALL ODBMP_sync(where=-jloop)
      enddo ! do jloop=1,loopcnt

      deallocate(npoollen)
      deallocate(npoolptr)

      if (nlastrow == nrows_out) then
        if (nlastrow > 0) then
          CALL cODB_ae_dump(handle, -3, scalef, ipoolno, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                            nra, nlastrow, ncols_out, dtmp)

          CALL ODB_ctrlw_sort(dtmp, nlastrow, takethis)

          CALL cODB_ae_dump(handle, -4, scalef, ipoolno, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                            nra, nlastrow, ncols_out, dtmp)

          offset = 0
          ipoolno = -1
          CALL &
            GEN_CODB_PUT &
                &(handle, ipoolno,&
                &ctrim(dtname), dtmp, offset, nra,&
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
      deallocate(nrowvec)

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

    if (nrows_in > 0) then
      CALL cODB_ae_dump(handle, -5, scalef, ipoolno_save, ctrim(dtname), GEN_AE_DUMP_DATATYPE, &
                        ldimd, nrows_in, ncols_out, d(1,0))

      CALL &
        GEN_CODB_PUT &
          &(handle, ipoolno_save,&
          &ctrim(dtname), d(1,0), offset, ldimd,&
          &nrows_in, ncols_out,             &
          &scalef, iflag, -1,&
          &rc)
    endif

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
    &GEN_PUTNAME//':'//dtname, idummy_arr, 0)
END FUNCTION GEN_PUT

SUBROUTINE GEN_CTRLW_SORT(d, nrows_in, takethis)
implicit none
GEN_TYPE, intent(inout) :: d(:,0:)
INTEGER(KIND=JPIM), intent(in)   :: nrows_in
logical, intent(in)     :: takethis(0:)
INTEGER(KIND=JPIM), allocatable :: ctrlw(:), ctrlw_index(:) ! can be large >> 100,000 elements
GEN_TYPE , allocatable :: zbuf(:)
INTEGER(KIND=JPIM) :: rc, j, imaxcol
if (nrows_in > 0) then
  CALL ODBMP_helber('Begin '//GEN_CTRLW_SORTNAME)
  allocate(ctrlw(nrows_in), ctrlw_index(nrows_in), zbuf(nrows_in))
  ctrlw_index(1:nrows_in) = d(1:nrows_in,0) ! ctrlw_index temporarely the same as the usual intd()
  CALL cODB_get_control_word(ctrlw_index, 0, nrows_in, 0, ctrlw)
  CALL keysort(rc, ctrlw, nrows_in, method=1, &
               index=ctrlw_index, init=.TRUE.)
  imaxcol = min(size(d,dim=2),size(takethis)) - 1
  do j=0,imaxcol
    if (j > 0 .and. .not. takethis(j)) cycle
    zbuf(1:nrows_in) = d(ctrlw_index(1:nrows_in),j)
    d(1:nrows_in,j) = zbuf(1:nrows_in)
  enddo
  deallocate(ctrlw, ctrlw_index, zbuf)
  CALL ODBMP_helber('End '//GEN_CTRLW_SORTNAME)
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
#undef GEN_CTRLW_SORTNAME
#undef GEN_AE_DUMP_DATATYPE
#endif

#endif
