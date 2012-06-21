program duplchk
use odb
use odbmp, only : ODBMP_nproc, ODBMP_myproc
implicit none
!
! This program will find duplicate BUFR-messages
! from PREODB based on various criterias
!
! Duplicates are found from one pool at a time
!

#define physproc(x) mod(x-1,ODBMP_nproc)+1

character(len=6) :: dbname = 'PREODB'
integer npools, h, rc, j, poolno, io
character(len=20) :: outfile

rc = ODB_init()

h = ODB_open(dbname, 'READONLY', npools)

! Add view only
io = 10
write(outfile,'(a,i2.2)') 'duplchk.',ODBMP_myproc
write(0,*)'Opening file="'//outfile//'"'
open(io,file=outfile,status='unknown')
CALL duplobs(io,.TRUE.,h,0)

! Perform duplicate checking 

do j=1,npools
  poolno = j
  if (physproc(poolno) == ODBMP_myproc) then
    CALL duplobs(io,.FALSE.,h,poolno)
  endif
enddo

! Finish up the processing

close(io)
rc = ODB_close(h)

rc = ODB_end()

end program duplchk


subroutine duplobs(io,addview,h,poolno)
use odb
use odbutil, only : ODB_duplchk, ODB_varindex
use odbsort, only : keysort
implicit none
logical, intent(in) :: addview
integer, intent(in) :: io,h, poolno
integer rc, nrows, ncols, nra, i, j, k, ndupl, master, kk
integer seqno, idate, itime, numlev, iobt, icdt, nbodies
integer subtype, bufrtype, rdbtype, subclass, nbufr, prec
real(8), allocatable :: d(:,:)
integer, allocatable :: dupl_with(:), idx(:)
integer, parameter :: ntypes = 8
integer            :: obstype(ntypes)
character(len=10)  :: cnames(ntypes)
character(len=32)  :: cvars(1)
real(8)            :: zvalues(size(cvars))
character(len=32),save,allocatable :: colname(:), units(:)
integer,save,allocatable           :: colidx(:)
real(8),save,allocatable           :: tol(:)
integer, save      :: npkcols = 5
character(len=8) source, statid
character(len=6) cstr
integer mkey(4)
type set_t
  SEQUENCE
  integer :: size
  integer :: next
! col=1 : index
! col=2 : prec(edence)
! col=3 : number of distinct pressure levels
! col=4 : number of bodies
! col=5 : sequence number
  integer, pointer :: itemprec(:,:) 
end type set_t
type(set_t), allocatable :: set(:)

if (addview) then
  write(io,*)'duplobs: Adding view "sdupl_obs"'
  rc = ODB_addview(h, 'sdupl_obs', &
       select='source, andate, antime, hdr.len', &
       from='desc', &
       where='source != " "')

  write(io,*)'duplobs: Adding view "dupl_obs"'
  cvars(1) = '$obstype = -1'
  rc = ODB_addview(h, 'dupl_obs', &
       set=cvars(1:1), &
       select='source, statid, subclass, seqno, date, time, numlev, body.len, bufr.len,'// &
              char(10)//'obstype, obschar.codetype, subtype, bufrtype, rdbtype, '//&
              'lat, lon, stalt', &
       from='desc, hdr', &
       where='source != " " AND obstype = $obstype')
  npkcols = 5
  if (allocated(colname)) deallocate(colname)
  if (allocated(units))   deallocate(units)
  if (allocated(colidx))  deallocate(colidx)
  if (allocated(tol))     deallocate(tol)
  allocate(colname(npkcols))
  allocate(units(npkcols))
  allocate(colidx(npkcols))
  allocate(tol(npkcols))
  colname(1) = 'date@hdr'  ; tol(1) = 0   ; units(1) = 'days'
  colname(2) = 'time@hdr'  ; tol(2) = 3600; units(2) = 'sec'
  colname(3) = 'lat@hdr'   ; tol(3) = 0.1 ; units(3) = 'deg'
  colname(4) = 'lon@hdr'   ; tol(4) = 0.1 ; units(4) = 'deg'
  colname(5) = 'stalt@hdr' ; tol(5) = 0.1 ; units(5) = 'm'
  colidx(:) = 0
  rc = ODB_varindex(h, 'dupl_obs', colname, colidx)
  do k=1,npkcols
    write(io,'(1x,i3,2x,a,2x,i4,2x,f12.3,1x,a)') &
      k,colname(k),colidx(k),tol(k),units(k)
  enddo

  return
endif

!-- obstypes
obstype(1) = 1 ; cnames(1) = 'SYNOP'
obstype(2) = 2 ; cnames(2) = 'AIREP'
obstype(3) = 4 ; cnames(3) = 'DRIBU'
obstype(4) = 5 ; cnames(4) = 'TEMP'
obstype(5) = 6 ; cnames(5) = 'PILOT'
obstype(6) = 8 ; cnames(6) = 'PAOB'
obstype(7) = 3 ; cnames(7) = 'SATOB'
obstype(8) = 7 ; cnames(7) = 'SATEM'

cvars(1) = '$obstype'
do i=1,ntypes
  write(io,*)'Processing obstype ',obstype(i), ' : '//trim(cnames(i))

  rc = ODB_select(h, 'sdupl_obs', &
                  nrows, ncols, nra, poolno=poolno)
  if (nrows > 0) then
    allocate(d(nra,0:ncols))
    rc = ODB_get(h, 'sdupl_obs', d, nrows, poolno=poolno)
    do j=1,nrows
      write(io,'(2x,a8,2x,i8.8,2x,i6.6,2x,i10)') &
        d(j,1), int(d(j,2)), int(d(j,3)), int(d(j,4))
    enddo
    deallocate(d)
  endif
  rc = ODB_cancel(h, 'sdupl_obs', poolno=poolno)

  zvalues(1) = obstype(i)
  
  rc = ODB_select(h, 'dupl_obs', &
                  nrows, ncols, nra, poolno=poolno, &
                  setvars=cvars(1:1), values=zvalues(1:1))

  write(io,*)'nrows, ncols, nra=',nrows, ncols, nra

  if (nrows > 0) then
    allocate(d(nra,0:ncols))
    rc = ODB_get(h, 'dupl_obs', d(:,0:ncols), nrows, poolno=poolno)

    allocate(dupl_with(nrows))

    ndupl = ODB_duplchk(d(:,1:), nrows, ncols, npkcols, &
                        colidx, tol, dupl_with)
    
    write(io,*)'ndupl=',ndupl

    if (ndupl > 0) then
      call codb_trace(-1, 1, 'keysort:dupl_with', i, 1)

      allocate(idx(nrows))
      call keysort(rc, dupl_with, nrows, &
           index=idx, init=.TRUE.)

      call codb_trace(-1, 0, 'keysort:dupl_with', i, 1)

      write(io,1100)'      ','Prec','Source','Statid', 'Cls', &
                    'Seq#', 'Date', 'Time', 'NLEV', ' BDY', 'BFR', &
                    'OBT', 'CDT', 'SUB','BFT', 'RDB', &
                    'Lat','Lon','Stalt'

      allocate(set(nrows))

      set(:)%size = 0
      do k=1,nrows
        kk = idx(k)
        if (dupl_with(kk) > 0) then
          master = dupl_with(kk)
          set(master)%size = set(master)%size + 1
        endif
      enddo

      set(:)%next = 0
      do k=1,nrows
        kk = idx(k)
        if (dupl_with(kk) > 0) then
          master = dupl_with(kk)
          if (set(master)%next == 0) then
            allocate(set(master)%itemprec(0:set(master)%size,1+size(mkey)))
            j = 0
            set(master)%itemprec(j,1) = master
            source = transfer(d(master,1), source)
            call get_prec(source, prec)
            set(master)%itemprec(j,2) = prec
            numlev = d(master,7)
            set(master)%itemprec(j,3) = numlev
            nbodies = d(master,8)
            set(master)%itemprec(j,4) = nbodies
            seqno = d(master,4)
            set(master)%itemprec(j,5) = seqno
          endif
          set(master)%next = set(master)%next + 1
          j = set(master)%next
          set(master)%itemprec(j,1) = kk
          source = transfer(d(kk,1), source)
          call get_prec(source, prec)
          set(master)%itemprec(j,2) = prec
          numlev = d(kk,7)
          set(master)%itemprec(j,3) = numlev
          nbodies = d(kk,8)
          set(master)%itemprec(j,4) = nbodies
          seqno = d(kk,4)
          set(master)%itemprec(j,5) = seqno
        endif
      enddo
      
      call codb_trace(-1, 1, 'process:keysort', i, 1)

      do master=1,nrows
        if (set(master)%size > 0) then
          mkey(1) = -3  ! weight to (max) no. of distinct press levels
          mkey(2) = -4  ! ..then (max) no. of bodies
          mkey(3) = +2  ! precedence index (lower the better)
          mkey(4) = -5  ! sequence number (highest the better)
          call keysort(rc, set(master)%itemprec(0:,:), 1+set(master)%size, &
                       multikey=mkey)
        endif
      enddo

      call codb_trace(-1, 0, 'process:keysort', i, 1)

      do master=1,nrows
        if (set(master)%size > 0) then
          cstr='MASTER'
          write(io,*) set(master)%size,' duplicates ***'
          do j=0,set(master)%size
            kk = set(master)%itemprec(j,1)
            source = transfer(d(kk,1), source)
            statid = transfer(d(kk,2), statid)
            subclass = d(kk,3)
            seqno = d(kk,4)
            prec = set(master)%itemprec(j,2)
            idate = d(kk,5)
            itime = d(kk,6)
            numlev = d(kk,7)
            nbodies = d(kk, 8)
            nbufr = d(kk, 9)
            iobt = d(kk, 10)
            icdt = d(kk, 11)
            subtype = d(kk, 12)
            bufrtype = d(kk, 13)
            rdbtype = d(kk, 14)
            write(io,1000)cstr,prec,source,statid, subclass, &
                          seqno, idate, itime, numlev, nbodies, nbufr, &
                          iobt, icdt, subtype, bufrtype, rdbtype, &
                          d(kk,15:ncols)
 1000       format(1x,a,2x,i4,2x,a8,2x,a8,2x,i3,2x,i8,2x,i8.8,2x,i6.6,2x,3i4,&
                  " (",i3,4(",",i3),")  (",f8.3,",",f8.3,") ",f10.3)
 1100       format(1x,a,2x,a4,2x,a8,2x,a8,2x,a3,2x,a8,2x,a8  ,2x,a6  ,2x,3a4,&
                  " (",a3,4(",",a3),")   ",a8  ," ",a8  ,"  ",a10)
            cstr = ' slave'
          enddo ! do j=0,set(master)%size
          deallocate(set(master)%itemprec)
        endif
      enddo

      deallocate(idx, set)
    endif

    !*** rc = ODB_put(h, 'dupl_obs', d(:,0:ncols), nrows, poolno=poolno)

    deallocate(d, dupl_with)
  endif

  rc = ODB_cancel(h, 'dupl_obs', poolno=poolno)

  !***rc = ODB_swapout(h, 'dupl_obs', poolno=poolno, save=.TRUE.)
  if (i == ntypes) rc = ODB_swapout(h, 'dupl_obs', poolno=poolno)
enddo

end subroutine duplobs

subroutine get_prec(source, prec)
implicit none
character(len=*), intent(in) :: source
integer, intent(out) :: prec
integer, parameter :: big = 2147483647
integer, parameter :: nsrcs = 24
integer j
character(len=8), save :: srcs(0:nsrcs) = (/&
      '   mars2', &
      '   coads', 'jmaera15', 'jmaera40' , ' jma_gms', 'antrctic', &
      'winantrc', 'ussrsnow', ' cansnow' , '    paob', 'bom_ship', &
      'bom_surf', 'bom_temp', ' ncepsfc' , ' ncepupa', 'ncepcrft', &
      'ncepacar', ' ncepcmw', ' us_navy' , ' subduct', ' taobuoy' , &
      ' toga_ds', 'toga_bds', ' toga_rs' , '  fgge2b'/)
integer, save :: sprec(0:nsrcs) = (/&
               4, &
               5,          7,          7 ,          7,        big, &
             big,          2,          1 ,        big,        big, &
             big,        big,          6 ,          6,          6, &
               6,          6,        big ,        big,        big, &
             big,        big,        big ,          3/)
prec = big
do j=0,nsrcs
  if (srcs(j) == source) then
    prec = sprec(j) 
    return
  endif
enddo
end subroutine get_prec
