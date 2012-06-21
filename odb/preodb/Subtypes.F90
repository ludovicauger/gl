program subtypes
!
!-- This ODB-routine calculates per source & BUFR subtype basis:
!   * no. of reports (hdr) 
!   * no. of datums (body) 
!   * length of (single subset) BUFR-messages
!   * average no. of (unique) pressure levels
!
!
!-- Author: Sami Saarinen, ECMWF, 18-Nov-1999 for ERA-40 project
!
use odb
use odbutil
implicit none
integer, parameter :: sizeof_int = 4
character(len=20) dbname, view1, view2
integer npools, h, rc, i, j, k, jj, gid
integer io, nrows, ncols, nby, ngrp
real(8), allocatable :: d(:,:), grplist(:,:)
real(8), allocatable :: reports(:), bodies(:), bufrs(:), avgplevs(:)
integer, allocatable :: poolids(:), group_by(:)
integer, allocatable :: andate(:), antime(:)
integer target_report, target_bufrlen
integer target_bodylen, target_numlev
integer nlocid, dbglevel
integer month, year, errflg
character(len=8) cdate(2)
character(len=255) arg
integer numargs, iargc
character(len=8) source
real(8) totrep(0:255), totbod(0:255), totbuf(0:255), totavg(0:255)

!
!-- Initialize and open database
!

npools = 0
dbname = 'PREODB'
h = ODB_open(dbname,'READONLY',npools)

io = 0
totrep(:) = 0
totbod(:) = 0
totbuf(:) = 0
totavg(:) = 0

!
!-- Get arguments
!

errflg = 0

dbglevel = 0
month = 0
year = 0

numargs = iargc()
do j=1,numargs-1
  call getarg(j,arg)
  if (arg(1:2) == '-d') then
    read(arg(3:),*,end=88,err=88) dbglevel
  else if (arg(1:2) == '-m') then
    read(arg(3:),*,end=88,err=88) month
  else if (arg(1:2) == '-y') then
    read(arg(3:),*,end=88,err=88) year
  else
    goto 88
  endif
  cycle
88 continue
  errflg = errflg + 1
enddo

if (numargs > 0) then
  call getarg(numargs, source)
  source = adjustr(source)
else
  errflg = errflg + 1
endif

if (month <    1 .or. month >   12) errflg = errflg + 1
if (year  < 1900 .or. year  > 2100) errflg = errflg + 1

if (errflg > 0) then
  call getarg(0,arg)
  j = scan(arg,'/',back=.true.)
  if (j > 0) then 
    j = j + 1
    if (j > len(arg)) j = 1
  else
    j = 1
  endif
  write(0,*)'Usage: '//trim(arg(j:))//' [-ddebuglevel] [-mmonth] [-yyear] source'
  call exit(1)
endif

write(cdate(1),'(i4.4,i2.2,i2.2)') year,month,1

if (month < 12) then
  write(cdate(2),'(i4.4,i2.2,i2.2)') year,month+1,1
else
  write(cdate(2),'(i4.4,i2.2,i2.2)') year+1,mod(month+1,12),1
endif

write(io,*)'==> Processing against source = "'//source//'"'
write(io,*)'    Time range from '//cdate(1)//' (inclusive)'
write(io,*)'                 to '//cdate(2)//' (exclusive)'

!
!-- Find out the local pool ids (= owned by this processor element (PE))
!

nlocid = ODB_poolinfo(h)
allocate(poolids(nlocid))
nlocid = ODB_poolinfo(h, poolids)

allocate(andate(nlocid))
allocate(antime(nlocid))

!
!-- Grab date & time information for each local pool
!

view1 = 'sdtinfo'
rc = ODB_addview(h, view1, &
                 select='andate, antime', &
                 from='desc', &
                 where='source = "'//source//'"'// &
                       ' AND '//cdate(1)//' <= andate < '//cdate(2))

do jj=1,nlocid
  j = poolids(jj)
  rc = ODB_select(h, view1, nrows, ncols, poolno=j)
  if (nrows > 0) then
    allocate(d(nrows,0:ncols))
    rc = ODB_get(h, view1, d, nrows, poolno=j)
    if (dbglevel >= 2) then
      write(io,'((1x,i8,2x,i8.8,2x,i6.6))') &
           (j, int(d(i,1)), int(d(i,2)),i=1,nrows)
    endif
    andate(jj) = int(d(1,1))
    antime(jj) = int(d(1,2))
    deallocate(d)
  else
    andate(jj) = -1 ! No matches
    antime(jj) = 0
  endif
  rc = ODB_cancel(h, view1, poolno=j)
enddo

!
!-- Grab data for aggregate calculations
!

view2 = 'subtypes'
rc = ODB_addview(h, view2, &
                 select='subtype, bufr.len, body.len, numlev', &
                 from='desc, hdr', &
                 where='source = "'//source//'"'// &
                       ' AND '//cdate(1)//' <= andate < '//cdate(2))

nby = 1
allocate(group_by(nby))
group_by(1) = 1 ! subtype

target_report  = 1 ! any column# would do
target_bufrlen = 2 ! bufr.len
target_bodylen = 3 ! body.len
target_numlev  = 4 ! numlev

write(io,*) 'Gathering summary data. Wait ...'

do jj=1,nlocid
  if (andate(jj) == -1) cycle  ! No matches to be expected

  j = poolids(jj)
  rc = ODB_select(h, view2, nrows, ncols, poolno=j)

  if (dbglevel >= 1) then
    write(io,*)
    write(io,'(1x,a,i6,a,i8.8,a,i6.6,a,i12,a)') &
         '>Poolno#',j,&
         ' : Date=',andate(jj), ', Time=',antime(jj),&
         ' : ',nrows,' matches'
  endif

  if (nrows == 0) then
    rc = ODB_cancel(h, view2, poolno=j)
    rc = ODB_swapout(h, view2, poolno=j)
    cycle
  endif

  allocate(d(nrows,0:ncols))
  rc = ODB_get(h, view2, d, nrows, poolno=j)
  rc = ODB_cancel(h, view2, poolno=j)
  rc = ODB_swapout(h, view2, poolno=j)

!
!-- No. of unique (source, subtype)-pairs
!

  ngrp = ODB_aggregate('COUNT',d(:,1:),nrows,&
                       target_report, group_by=group_by)

  if (dbglevel >= 1) then
    write(io,*)'No. of groups : ',ngrp
  endif

  allocate(reports(ngrp))
  allocate(bodies(ngrp))
  allocate(bufrs(ngrp))
  allocate(avgplevs(ngrp))
  allocate(grplist(ngrp,nby))

!
!-- Get count of reports per (source, subtype)-pair
!

  ngrp = ODB_aggregate('COUNT',d(:,1:),nrows,&
                       target_report, group_by=group_by,&
                       result=reports, grplist=grplist)

!
!-- Get sum of bodies (body lengths) per (source, subtype)-pair
!

  ngrp = ODB_aggregate('SUM',d(:,1:),nrows,&
                       target_bodylen, group_by=group_by,&
                       result=bodies, grplist=grplist)

!
!-- Get sum of (single subset) BUFR-lengths per (source, subtype)-pair
!

  ngrp = ODB_aggregate('SUM',d(:,1:),nrows,&
                       target_bufrlen, group_by=group_by,&
                       result=bufrs, grplist=grplist)
  bufrs(:) = bufrs(:) * sizeof_int

!
!-- Get average no. of levels per (source, subtype)-pair
!

  ngrp = ODB_aggregate('AVG',d(:,1:),nrows,&
                       target_numlev, group_by=group_by,&
                       result=avgplevs, grplist=grplist)

!
!-- Print and deallocate
!

  if (dbglevel >= 1) then
    write(io,'(1x,a8,2x,a8,2x,3a15,2x,a)') &
          'Group#', 'Subtype', &
          'No. of msgs', 'No. of obs.', &
          'BUFR length', 'Avg. no. of levels'
  
    do k=1,ngrp
      write(io,'(1x,i8,2x,i8,2x,3f15.0,2x,f15.2)') &
            k, int(grplist(k,1)), &
            reports(k), bodies(k), bufrs(k), avgplevs(k)
    enddo

    write(io,'(1x,i8,2x,a8,2x,3f15.0,2x,f15.2)') &
          huge(ngrp), 'Subtotal', &
          sum(reports(:)), sum(bodies(:)), sum(bufrs(:)), &
          sum(avgplevs(:))/sum(reports(:))
  endif

  do k=1,ngrp
    gid = grplist(k,1)
    if (gid >= 0 .and. gid <= 255) then
      totrep(gid) = totrep(gid) + reports(k)
      totbod(gid) = totbod(gid) + bodies(k)
      totbuf(gid) = totbuf(gid) + bufrs(k)
      totavg(gid) = totavg(gid) + avgplevs(k) * reports(k)
    endif
  enddo

  deallocate(reports)
  deallocate(bodies)
  deallocate(bufrs)
  deallocate(avgplevs)
  deallocate(grplist)
  deallocate(d)
enddo

!
!-- Grand total
!

write(io,'(/,1x,a,i4,a,i2)') &
     '******** Source = "'//source//'" : Year=',year,', Month=',month
write(io,'(3x,a8,2x,3a15,2x,a)') &
     'Subtype', &
     'No. of msgs', 'No. of obs.', &
     'BUFR length', 'Avg. no. of levels'
do k=0,255
  if (totrep(k) > 0) then
  write(io,'(3x,i8,2x,3f15.0,2x,f15.2)') &
        k, &
        totrep(k), totbod(k), totbuf(k), totavg(k)/totrep(k)
  endif
enddo

!
!-- Close database
!

rc = ODB_close(h)

end program subtypes
