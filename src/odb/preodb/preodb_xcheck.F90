SUBROUTINE preodb_xcheck(h, andate, antime, nmsgs, source, version, iret)
USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE odb, ONLY : ODB_addview, ODB_select, &
                ODB_cancel, ODB_swapout
USE odbgetput, ONLY : ODB_get
USE odbprint, ONLY : ODB_print
USE odbutil, ONLY : ODB_varindex
USE odbshared, ONLY : ODB_abort
USE str, only : sadjustl, sadjustr
implicit none
INTEGER(KIND=JPIM), intent(in) :: h
character(len=*), intent(in) :: source
INTEGER(KIND=JPIM), intent(in) :: andate, antime
INTEGER(KIND=JPIM), intent(in) :: nmsgs, version
INTEGER(KIND=JPIM), intent(out):: iret

character(len=*), parameter :: view = 'xcheck'
INTEGER(KIND=JPIM), parameter :: n = 5
character(len=32) expect(n)
character(len= 8) cltmp
INTEGER(KIND=JPIM) :: idx(n)
INTEGER(KIND=JPIM) :: j, nra, nr, nc, rc
logical match
REAL(KIND=JPRB), allocatable :: d(:,:)

iret = 0

rc = ODB_addview(h, view)

expect(1) = 'andate@desc'
expect(2) = 'antime@desc'
expect(3) = 'LINKLEN(hdr)@desc' ! Against nmsgs
expect(4) = 'source@desc'
expect(5) = 'version@desc'

rc = ODB_varindex(h, view, expect, idx)

if (any(idx(:) <= 0)) then
  do j=1,n
    write(0,'(1x,2i10,3x,a)') j,idx(j),expect(j)
  enddo
  CALL ODB_abort(&
   &'preodb_xcheck',&
   &'Requested columns for view "'//&
   &trim(view)//'" not found')
endif

rc = ODB_select(h, view, nr, nc)

if (nr == 0) return       ! Presumably a new database

nra = nr + mod(nr+1,2)
allocate(d(nra, 0:nc))

rc = ODB_get(h, view, d, nr)
rc = ODB_cancel(h, view)

rc = ODB_swapout(h, '@desc')

1000 format(1x,i4," : ",2x,i8.8,2x,i6.6,2x,i8,2x,"""",a,"""",2x,i5)
  write(0,1000) 0, andate, antime, nmsgs, source, version
do j=1,nr
  cltmp = transfer(d(j,idx(4)), cltmp)
  write(0,1000) &
  j, int(d(j,idx(1))), int(d(j,idx(2))), int(d(j,idx(3))), cltmp
enddo

do j=1,nr
  match = (andate == d(j,idx(1)))
  if (.not. match) cycle
  match = (antime == d(j,idx(2)))
  if (.not. match) cycle
  match = (nmsgs == d(j,idx(3)))
  if (.not. match) cycle
  match = (version == d(j,idx(5)))
  if (.not. match) cycle
  cltmp = transfer(d(j,idx(4)), cltmp)
  match = (cltmp == source)
  if (.not. match) cycle
  if (match) then
    iret = j
    exit
  endif
enddo

deallocate(d)

if (iret > 0) then
  write(0,*)'PREODB_XCHECK: Matching entry already found in desc-row# ',iret
  rc = ODB_print(h, view)
endif
END SUBROUTINE preodb_xcheck

