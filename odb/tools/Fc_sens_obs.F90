PROGRAM fc_sens_obs
!*** fc_sens_obs.F90 ***
USE odb_module
USE parkind1, only : JPIM, JPRB
implicit none
type ListSeqno
  integer(kind=JPIM)       :: poolno
  integer(kind=JPIM)       :: nrows
  real(kind=JPRB), pointer :: x(:,:)
  type(ListSeqno), pointer :: next
  type(ListSeqno), pointer :: prev
end type ListSeqno

INTEGER(KIND=JPIM), parameter:: nvind=2147483647
REAL(kind=JPRB), ALLOCATABLE :: y(:,:), max_body(:,:)
type(ListSeqno), pointer     :: list_all, current, prev, next
INTEGER(kind=JPIM)           :: myproc,nproc,npools,h
INTEGER(kind=JPIM)           :: nrows_loc, nrows_op, ncols, nra, rc
INTEGER(kind=JPIM)           :: nc, jp, ii, jj, jj_next, jj_prev, kk, kk_old
LOGICAL                      :: first, found, finished
character(len=64)            :: dbname, verify

nullify(list_all)
rc = ODB_init(myproc=myproc,nproc=nproc)
dbname='CCMA'
npools = 0 ! Gets true value from ODB_open()
h = ODB_open(dbname,'OLD',npools)

first = .true.
verify = 'fc_sens_obs'
do  jp=npools/2, 1, -1
  rc = ODB_select(h,verify,nrows_loc,ncols, poolno=jp, replicate_pe=-1) ! work on all pools
!  write(0,*) 'jp = ', jp, 'nrows_loc = ', nrows_loc
  if (nrows_loc > 0) then
    if (first) then
      allocate(list_all)
      nullify(list_all%next)
      nullify(list_all%prev)
      list_all%poolno = jp
      current => list_all
      first = .false.
    else
      allocate(current)
      current%poolno = jp
      current%next => list_all
      list_all%prev => current
      nullify(current%prev)
      list_all => current
    endif
    ALLOCATE(current%x(nrows_loc,0:ncols))
    current%nrows = nrows_loc
    rc = ODB_get(h,verify,current%x,nrows_loc,ncols,poolno=jp)   ! get fc_sens_obs from CCMA.loc
!*AFwrite(0,*) 'nrows_loc', nrows_loc, ncols
    rc = ODB_cancel(h,verify,poolno=jp)
  endif
enddo
write(0,*) 'Now start processing...'
do  jp=npools/2+1, npools
! Copy in the operational CCMA
  rc = ODB_select(h,verify,nrows_op,ncols,poolno=jp) ! work on all pools you own
    write(0,*) 'processing pool ', jp, ' norows_op = ',nrows_op
  if (nrows_op > 0) then
    ALLOCATE(y(nrows_op,0:ncols))
    rc = ODB_get(h,verify,y,nrows_op,ncols,poolno=jp)   ! get fc_sens_obs from CCMA.op 

  
    ii = 1
    do while (ii <= nrows_op) 
      jj = 1
      found=.false.
      y(ii, 4) = -nvind
      current => list_all
      do while (associated(current) .and. current%poolno /= jp-npools/2)
        current => current%next
      enddo
      prev => current%prev
      next => current%next
      do while (.not. found .and. jj <= current%nrows)
        if (y(ii, 1) == current%x(jj, 1) .and. y(ii, 2) == current%x(jj, 2)) then   ! seqno and entryno identicals
          y(ii, 4) = current%x(jj, 4)
          found=.true.
        else
          jj = jj + 1
        endif
      end do
      if (.not. found .and. y(1,3) /=1 ) then ! not useful to search elsewhere if distribtype=1
        jj_prev=1
        jj_next=1
        do while (.not. found .and. (associated(prev) .or. associated(next))) 
          if (associated(prev)) then
           if (y(ii, 1) == prev%x(jj_prev, 1) .and. y(ii, 2) == prev%x(jj_prev, 2)) then
             y(ii, 4) = prev%x(jj_prev, 4)
             found=.true.
           else
            jj_prev = jj_prev + 1
            if (jj_prev > prev%nrows) prev => prev%prev
           endif
          endif
          if (associated(next)) then
           if (y(ii, 1) == next%x(jj_next, 1) .and. y(ii, 2) == next%x(jj_next, 2)) then
             y(ii, 4) = next%x(jj_next, 4)
             found=.true.
           else
            jj_next = jj_next + 1
            if (jj_next > next%nrows) next => next%next
           endif
          endif
        enddo
      endif
      ii = ii + 1
  end do

! The following would update data in memory, not on disk
   rc = ODB_put(h,verify,y,nrows_op,ncols,poolno=jp)
   rc = ODB_cancel(h,verify,poolno=jp)
   DEALLOCATE(y)
endif
enddo
rc = ODB_close(h,save=.TRUE.) ! Goes to disk only now
rc = ODB_end()

END PROGRAM fc_sens_obs
