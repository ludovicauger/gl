       program hires_topog_gather_tiles_convert
!=======================================================================
!  Program to read unpacked GMTED2010 (lon,lat,elevation)
!  data written in simple ascii files and write out in
!  format expected by PGD; i.e., in 2 files, first a
!  "header" file.hdr file, then a "data" or file.dir file.
!  GMTED2010-data comes in 30x20 degrees lon/lat tif-files that
!  are first converted to ascii with program gdal_translate.
!
!  Method is to open one box at a time, starting at NW,
!  working eastwards then southwards.
!  From each box, extract elevation points and put all points in
!  a final big array that contains all points of the chosen area.
!  Write first the header file and then the data file.
!  The program takes four arguments; the north, south, east and
!  west boundaries of the files to be read.
!
!=======================================================================

!=======================================================================
!    Declarations:
!=======================================================================

       implicit none

       integer, parameter :: gran_xdim=14400, gran_ydim=9600
       integer, parameter :: box_xdim=14399, box_ydim=9599
       integer, parameter :: gran_lons=30, gran_lats=20 ! number of lats and lons (deg) in each box

       real*8, parameter  :: deltax=0.002083333333333,                  &
     &                       deltay=0.002083333333333

       real*8                 ::  lon_in, lat_in
       integer*4              ::  npts_ns, npts_ew, npts_ns_f, npts_ew_f
       integer*4              ::  i,j,jy,k,ios,jlim
       integer*4              ::  iw,ie,js,jn
       integer*4              ::  nbox_x, nbox_y, ibox_x, ibox_y
       integer*4              ::  latbox_id,lonbox_id
       integer*4, allocatable ::  box_elev(:,:,:)
       integer*4, allocatable ::  elevation(:)
       integer*2, allocatable ::  elev_hm(:,:)
       integer                ::  count
       integer                ::  north_f, south_f, east_f, west_f
       integer                ::  north, south, east, west
       real                   ::  north_in, south_in, east_in, west_in
       real                   ::  box_x,box_y
       character*24           ::  fname_asc_curr
       character*1            ::  charid
       character*32           ::  arg
       character*50           ::  caux
       logical                ::  file_exists
       integer*2              ::  idata
       character*2            ::  cdata, ctmp

       equivalence (idata, cdata)

       data fname_asc_curr /'**N***E_gmted_mea075.xyz'/
!
!=======================================================================
!    Start of code execution:
!=======================================================================

       count = iargc()

       if(count .ne. 4)then
          write(*,*)'Program needs 4 arguments: north south east west, '&
     &  ,'whole degrees'
          call abort
       endif

       call getarg(1,arg)
       read(arg,*)north_in
       call getarg(2,arg)
       read(arg,*)south_in
       call getarg(3,arg)
       read(arg,*)east_in
       call getarg(4,arg)
       read(arg,*)west_in

       east_f = int(east_in) + 1
       west_f = int(west_in) - 1
       north_f = int(north_in) + 1
       south_f = int(south_in) - 1

       write(*,*)'Your domain: ', north_in, south_in, east_in, west_in

       box_x = (east_in - west_in)/float(gran_lons)

       if(mod(west_in,30.) .ne. 0 .or. mod(box_x,1.) .ne. 0 .or.        &
     &    box_x .lt. 1.)then

          do while(mod(west_in,30.) .ne. 0)

             west_in = west_in - 1.

          enddo

          do while(mod(east_in,30.) .ne. 0)

             east_in = east_in + 1.

          enddo

       endif

       east = int(east_in)
       west = int(west_in)
       nbox_x = (east - west)/gran_lons

       box_y = (north_in - south_in)/float(gran_lats)

       if(mod((south_in+10.),20.) .ne. 0 .or. mod(box_y,1.) .ne. 0 .or. &
     &    box_y .lt. 1.)then

          do while(mod((south_in+10.),20.) .ne. 0)

             south_in = south_in - 1.

          enddo

          do while(mod((north_in+10.),20.) .ne. 0)

             north_in = north_in + 1.

          enddo

       endif

       north = int(north_in)
       south = int(south_in)
       nbox_y = (north - south)/gran_lats

       write(*,*)'Limits for ascii-files: ',north,south,east,west

       write(*,*)'nbox_x: ',nbox_x
       write(*,*)'nbox_y: ',nbox_y

       npts_ew = nint(float(east - west)/deltax)-nbox_x+1
       npts_ns = nint(float(north - south)/deltay)-nbox_y+1

       npts_ew_f = nint(float(east_f - west_f)/deltax)-nbox_x+1
       npts_ns_f = nint(float(north_f - south_f)/deltay)-nbox_y+1

       write(*,*)'npts_ew: ',npts_ew
       write(*,*)'npts_ns: ',npts_ns
       write(*,*)'npts_ew_f: ',npts_ew_f
       write(*,*)'npts_ns_f: ',npts_ns_f

       allocate (elevation(npts_ew))
       allocate (elev_hm(npts_ew,npts_ns))
       allocate (box_elev(gran_xdim,gran_ydim,nbox_x))

!  Start of main (outer) loop over all GMTED boxes

       jy = 0

       do ibox_y = 1,nbox_y       ! from north to south

          write(*,*) 'Starting to process Lat. box ', ibox_y

          do ibox_x = 1,nbox_x    ! from west to east

             write(*,*) '    Starting to process Lon. box ', ibox_x

             latbox_id = north - ibox_y*gran_lats ! actual lat. in ascii filename
             lonbox_id = west + (ibox_x-1)*gran_lons ! actual lon. in ascii filename

             if(lonbox_id .lt. 0) then ! Handle lon. being west or east of 0
                lonbox_id = -lonbox_id
                charid = 'W'
             else
                charid = 'E'
             endif
             write(*,*)'lat, lon box ids are:',                         &
     &            latbox_id,charid,lonbox_id

!  Fill in variable bits of ascii data file-name:

             write(fname_asc_curr(1:2),'(i2.2)') latbox_id
             write(fname_asc_curr(7:7),'(a1)') charid
             write(fname_asc_curr(4:6),'(i3.3)') lonbox_id

             inquire(FILE=fname_asc_curr,EXIST=file_exists)

             if(file_exists) then
                open(22,file=fname_asc_curr,form='formatted',           &
     &               status='old')
                write(*,*) "File ",fname_asc_curr,                      &
     &               " opened for reading..."

!  Internal loop over lon, lat within each granule box:

                do j = 1,gran_ydim
                   do i = 1,gran_xdim
                      read(22,*) lon_in, lat_in, box_elev(i,j,ibox_x)
                   enddo
                enddo
                close(22)

             else
                write(*,*) "File ",fname_asc_curr                       &
     &               ," not available, stop this run"
                call abort
             endif

!  So we have box_elev(:,:,ibox_x) filled.

          enddo                 ! end of loop over ibox_x

!  Now we're at end of latitude row, fill in elevation for complete row:

          if(ibox_y .eq. nbox_y) then
             jlim = gran_ydim
          else
             jlim = box_ydim
          endif

          do j = 1,jlim

             jy = jy + 1

             do k = 1,nbox_x

                do i = 1,box_xdim
                   elevation(i + (k-1)*box_xdim) = box_elev(i,j,k)
                enddo

             enddo

             elevation(box_xdim*nbox_x+1) = box_elev(gran_xdim,j,nbox_x)
             elev_hm(:,jy) = elevation(:)

          enddo

       enddo                    ! End of main outer loop over ibox_y (all boxes)

       deallocate(box_elev,elevation)

!    Header file for Harmonie:

       open(unit=23,file="gmted2010.hdr",form='formatted',              &
     &      status='new',IOSTAT=ios)

       if(ios .eq. 0) then
          write(23,FMT='(A)') "GMTED2010 topography model"
          write(23,FMT='(A)') "nodata: -9999"
          write(caux,*) north_f
          write(23,FMT='(A)') "north: "//adjustl(trim(caux))
          write(caux,*) south_f
          write(23,FMT='(A)') "south: "//adjustl(trim(caux))
          write(caux,*) west_f
          write(23,FMT='(A)') "west: "//adjustl(trim(caux))
          write(caux,*) east_f
          write(23,FMT='(A)') "east: "//adjustl(trim(caux))
          write(caux,*) npts_ns_f
          write(23,FMT='(A)') "rows: "//adjustl(trim(caux))
          write(caux,*) npts_ew_f
          write(23,FMT='(A)') "cols: "//adjustl(trim(caux))
          write(23,FMT='(A)') "recordtype: integer 16 bits"
       else
          write(*,*) "Problem opening gmted2010.hdr; must quit!"
          call abort
       endif
       close(23)

!  Byte-swap from little to big-endian (for sake of Harmonie build...):

       do j = 1,npts_ns
          do i = 1,npts_ew
             idata = elev_hm(i,j)
             ctmp(1:1) = cdata(1:1)
             cdata(1:1) = cdata(2:2)
             cdata(2:2) = ctmp(1:1)
             elev_hm(i,j) = idata
          enddo
       enddo
!
       open(unit=24,file="gmted2010.dir",form="unformatted",            &
     &      access="direct",recl=npts_ns_f*npts_ew_f*2,                 &
     &      status="new",err=999)

       iw = 1 + int(float(west_f - west)/deltax) + 1
       ie = npts_ew - int(float(east - east_f)/deltax) - 1
       jn = 1 + int(float(north - north_f)/deltay) + 1
       js = npts_ns - int(float(south_f - south)/deltay) - 1

       write(*,*)iw,ie,js,jn

!     j=jn is northmost limit:
!     Write starting from NW corner, working east, then south one row:

       write(24,rec=1) ((elev_hm(i,j),i=iw,ie), j=jn,js)

       close(24)

       deallocate(elev_hm)
!
       stop 'Normal end'

 999   continue
       write(*,*)'Problem opening gmted2010.dir file.  Quitting.'
       call abort

       end

