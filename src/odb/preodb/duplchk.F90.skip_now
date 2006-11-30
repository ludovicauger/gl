      PROGRAM duplchk
      USE odb
      USE strhandler, only : sadjustl
c
c...  A program to find a perfect match among obs
c     that have a common (date,time,lat,lon) @ hdr
c
      implicit none

      integer, parameter :: ncol = 6
      integer, parameter :: ncheck = 4

      integer iargc, numargs, kcheck, kc
      integer rc, h, myproc, nproc, ndupl, i, j, npools
      character(len=80) dbname
      character(len=32) expect(ncol)
      integer idx(ncol), nr, nc, nra
      real(8), allocatable :: d(:,:)
      real(8) tol(ncheck)
      integer, allocatable :: dupl_with(:)
      character(len=*), parameter :: view = 'duplchk_1'
      character(len=80) extern_src
      logical LLext

      rc = ODB_init(myproc, nproc=nproc)

      numargs = iargc()
      if (numargs /= 1) then
         CALL ODB_abort(
     $        'MAIN',
     $        'Usage: duplchk database_name')
      endif

      LLext = .FALSE.
      if (myproc == 1) then
         call getenv('EXTERN_SRC', extern_src)
         if (extern_src /= ' ') then
            open(1,file=trim(extern_src), status='old')
            nc = 2
            read(1,*) nr
            allocate(d(nr,nc+1))
            do i=1,nr
               read(1,*) (d(i,j),j=1,nc)
            enddo
            close(1)
            idx(1) = 1
            idx(2) = 2
            LLext = .TRUE.
         endif
      endif

      if (LLext) goto 8888

      call getarg(1,dbname)
      dbname = trim(sadjustl(dbname))

      h = ODB_open(dbname, 'READONLY', npools)

      if (h < 1) then
         CALL ODB_abort(
     $        'MAIN',
     $        'Unable to access database "'//
     $        trim(dbname)//'"')
      endif

      rc = ODB_addview(h, view,
     $     select='date, time, lat, lon, flag.dupl_1, seqno',
     $     from='hdr',
     $     sortby='date, time, lat, lon')

      expect(1) = 'date@hdr'
      expect(2) = 'time@hdr'
      expect(3) = 'lat@hdr'
      expect(4) = 'lon@hdr'
      expect(5) = 'seqno@hdr'
      expect(6) = 'flag.dupl_1@hdr'

      rc = ODB_varindex(h, view, expect, idx)

      if (any(idx(:) <= 0)) then
         CALL ODB_abort(
     $        'MAIN',
     $        'Unable to locate all requested column names')
      endif

c--   Get data

      rc = ODB_select(h, view, nr, nc, nra=nra, replicate_PE=1)
      kc = nc
      if (myproc == 1) kc = kc + 1
      allocate(d(nra,0:kc))
      rc = ODB_get(h, view, d, nr)

      rc = ODB_cancel(h, view)

      if (myproc > 1) goto 9999

      d(1:nr,nc+1) = 0 ! A placeholder for "duplicate with"

c--   Perform duplicate check over (date,time,lat,lon) @ hdr

 8888 continue
      allocate(dupl_with(nr))

      if (LLext) then
         tol(1) = 0.1D0         ! Lat: 0.1 deg
         tol(2) = 0.1D0         ! Lon: 0.1 deg
         kcheck = 2
      else
         tol(1) = 0             ! Date: must be exact
         tol(2) = 60            ! Time: <= 60 sec
         tol(3) = 0.1D0         ! Lat: 0.1 deg
         tol(4) = 0.1D0         ! Lon: 0.1 deg
         kcheck = 4
      endif

      ndupl = ODB_duplchk(
     $     d(:,1:), nr, nc, size(idx(1:kcheck)),
     $     idx(1:kcheck), tol(1:kcheck), dupl_with)

      d(1:nr,nc+1) = dupl_with(1:nr)

      write(0,*)'No. of duplicates found =',ndupl

      if (LLext) then
 1004    format(1x,i5,2x,2f10.3,2x,i8)
         do j=1,nr
            write(0,1004)
     $           j,
     $           d(j,idx(1)),
     $           d(j,idx(2)),
     $           int(d(j,nc+1))
         enddo
      else
 1008    format(1x,i5,2x,i8.8,2x,i6.6,2x,2f10.3,2x,3i8)
         do j=1,nr
            write(0,1008)
     $           j,
     $           int(d(j,idx(1))),
     $           int(d(j,idx(2))),
     $           d(j,idx(3)),
     $           d(j,idx(4)),
     $           int(d(j,idx(5))),
     $           int(d(j,idx(6))),
     $           int(d(j,nc+1))
         enddo
      endif

 9999 continue
      if (allocated(d))         deallocate(d)
      if (allocated(dupl_with)) deallocate(dupl_with)

      rc = ODB_end()

      END PROGRAM duplchk
