      PROGRAM PLOTOBS
!
!     F. Bouttier 15 Jan 93 sur Sun 'Apollon' de GMAP
!     H. Jarvinen 26 Oct 95 (SGI)
!     S. Saarinen 31 Jan 96 to plot from AUX-file
!     S. Saarinen 27 Feb 96 to superimpose observations over a field
!     S. Saarinen 11 Aug 98 a rudimentay obs. plotter for ODB-data
!     S. Saarinen 11 Nov 99 read in from binary data file
!
!-----------------------------
!
      implicit none

      integer iargc, numargs
      external iargc, getarg
      character(len=2) ch
      character(len=30) device
      character(len=30), allocatable :: scolor(:)
      real(4), allocatable :: lat(:), lon(:), value(:)
      real(4), allocatable :: smintab(:), smaxtab(:)
      integer, allocatable :: smarker(:)
      integer j, nobs, ncolor
      character(len=80) headers(3)
      character(len=255) param, binfile
      character(len=30) land_shade_color
      integer ishade_land
      real(4) OBNLAT, OBSLAT, OBWLON, OBELON
      real(4) LATDELTA, LONDELTA
      integer errflg, ierr, io
      logical binmode

!------------------

      numargs = iargc()
      io = 5
      errflg = 0
      binmode = .FALSE.

      call getenv('MAGICS_DEVICE',device)
      if (device == ' ') device = 'PS_COL'

      do j=1,numargs
         call getarg(j,param)
         if (param(1:2) == '-d') then
            device = trim(adjustl(param(3:)))
         else if (param(1:2) == '-b') then
            binmode = .TRUE.
            binfile = trim(adjustl(param(3:)))
         else
            print *,'***Error: Unrecognized option "'//trim(param)//'"'
            errflg = errflg + 1
         endif
      enddo

      if (errflg > 0) then
         print *,'Usage: plotobs.x [-d device_name] [-b binary_file]'
         goto 9999
      endif

      if (binmode) then
         io = 8
         open(unit=io,file=trim(binfile),status='old',&
              form='unformatted',err=911,iostat=ierr)
 911     continue
         if (ierr /= 0) then
            errflg = ierr
            goto 9999
         endif
      endif

      call popen
      call psetc('WORKSTATION_1',device)
      if (device == 'X2b') then
         call psetc('SEGMENTATION','ON')
      endif

      ncolor = 10
      allocate(scolor(ncolor), smintab(ncolor), smaxtab(ncolor))
      scolor( 1) = 'RED'     ; smintab( 1) = 0; smaxtab( 1) = 1
      scolor( 2) = 'YELLOW'  ; smintab( 2) = 1; smaxtab( 2) = 2
      scolor( 3) = 'GREEN'   ; smintab( 3) = 2; smaxtab( 3) = 3
      scolor( 4) = 'MAGENTA' ; smintab( 4) = 3; smaxtab( 4) = 4
      scolor( 5) = 'BLUE'    ; smintab( 5) = 4; smaxtab( 5) = 5
      scolor( 6) = 'GREY'    ; smintab( 6) = 5; smaxtab( 6) = 6
      scolor( 7) = 'CYAN'    ; smintab( 7) = 6; smaxtab( 7) = 7
      scolor( 8) = 'BROWN'   ; smintab( 8) = 7; smaxtab( 8) = 8
      scolor( 9) = 'ORANGE'  ; smintab( 9) = 8; smaxtab( 9) = 9
      scolor(10) = 'PURPLE'  ; smintab(10) = 9; smaxtab(10) =10 

      allocate(smarker(ncolor))
      smarker( 1) =  0
      smarker( 2) =  1
      smarker( 3) =  2
      smarker( 4) =  4
      smarker( 5) =  5
      smarker( 6) = 15
      smarker( 7) = 17
      smarker( 8) = 18
      smarker( 9) = 11
      smarker(10) =  3

      OBNLAT =    90.000  
      OBSLAT =   -90.000 
      OBWLON =  -180.000
      OBELON =   180.000
      LATDELTA =  30.000
      LONDELTA =  60.000
!-      ishade_land = 1
      ishade_land = 0
      land_shade_color = 'CREAM'

      if (binmode) then
         do j=1,size(headers)
            read(io)headers(j)
            print *,trim(headers(j))
         enddo

         read(io) nobs
      
         allocate(lat(nobs))
         allocate(lon(nobs))
         allocate(value(nobs))
         if (nobs > 0) then
            read(io) lat(:)
            read(io) lon(:)
            read(io) value(:)
         endif
      else
         do j=1,size(headers)
            read(io,'(a)') headers(j)
            print *,trim(headers(j))
         enddo

         read(io,*) nobs
         
         allocate(lat(nobs))
         allocate(lon(nobs))
         allocate(value(nobs))
         if (nobs > 0) then
            read(io,*) lat(:)
            read(io,*) lon(:)
            read(io,*) value(:)
         endif
      endif

      close(io)

      print *,nobs,' observation markers read in.'

      do j=1,ncolor
         print *,'Color#',j,' : '//scolor(j)//' , range=[',                 &
     &            smintab(j),',',smaxtab(j),'), marker#',smarker(j)
      enddo
      
!==   Plot layout
      call psetc('PLOT_START','TOP')
      call psetc('PLOT_DIRECTION','HORIZONTAL')
      call psetr('SUPER_PAGE_Y_LENGTH',20.)
      call psetr('SUPER_PAGE_X_LENGTH',29.)
      call psetr('PAGE_Y_LENGTH',20.)
      call psetr('PAGE_X_LENGTH',29.)
      call psetc('PAGE_FRAME','ON')
      call psetc('PAGE_ID_LINE','ON')
      
!==   Limited area & map projection
      call psetc('SUBPAGE_MAP_AREA_DEFINITION','CORNERS')
      call psetc('SUBPAGE_MAP_HEMISPHERE','NORTH')
      call psetr('SUBPAGE_LOWER_LEFT_LONGITUDE ',OBWLON)
      call psetr('SUBPAGE_LOWER_LEFT_LATITUDE  ',OBSLAT)
      call psetr('SUBPAGE_UPPER_RIGHT_LONGITUDE',OBELON)
      call psetr('SUBPAGE_UPPER_RIGHT_LATITUDE ',OBNLAT)
      call psetr('MAP_GRID_LATITUDE_INCREMENT',LATDELTA)
      call psetr('MAP_GRID_LONGITUDE_INCREMENT',LONDELTA)
      
!==   Coastline settings
      call psetc('MAP_COASTLINE_RESOLUTION','MEDIUM')
      call psetc('MAP_COASTLINE_COLOUR','BLACK')
      if (ishade_land > 0) then
         call psetc('MAP_COASTLINE_LAND_SHADE','ON')
         call psetc('MAP_COASTLINE_LAND_SHADE_COLOUR', &
              trim(land_shade_color))
      else
         call psetc('MAP_COASTLINE_LAND_SHADE','OFF')
      endif
         
!==   Text
      call psetc('TEXT_QUALITY','LOW')
      call pseti('TEXT_LINE_COUNT',size(headers))
      
      call preset('TEXT_REFERENCE_CHARACTER_HEIGHT')
      call preset('TEXT_JUSTIFICATION')
      
      do j=1,size(headers)
         ch = adjustl(char(j + ichar('0')))
         call preset('TEXT_LINE_HEIGHT_RATIO_'//ch)
         call preset('TEXT_LINE_'//ch)
      enddo
      
!     call psetr('TEXT_LINE_HEIGHT_RATIO_1',0.3)
!     call psetr('TEXT_LINE_HEIGHT_RATIO_2',0.75)
!     call psetr('TEXT_LINE_HEIGHT_RATIO_3',0.5)

      do j=1,size(headers)
         ch = adjustl(char(j + ichar('0')))
         call psetc('TEXT_LINE_'//ch,trim(headers(j)))
      enddo

!==   Markers
      call psetc('SYMBOL_POSITION_MODE','GEOGRAPHIC')
      call psetc('SYMBOL_TABLE_MODE','ON')
      call psetc('SYMBOL_TYPE','MARKER')
      call psetr('SYMBOL_HEIGHT',0.10)
      call pset1i('SYMBOL_MARKER_TABLE',smarker, size(smarker))
      if (nobs > 0) then
         call pset1r('SYMBOL_INPUT_X_POSITION',lon,nobs)
         call pset1r('SYMBOL_INPUT_Y_POSITION',lat,nobs)
         call pset1c('SYMBOL_COLOUR_TABLE',scolor,size(scolor))
         call pset1r('SYMBOL_MIN_TABLE', smintab, size(smintab))
         call pset1r('SYMBOL_MAX_TABLE', smaxtab, size(smaxtab))
         call pset1r('SYMBOL_INPUT_NUMBER_LIST', value, nobs)
      endif

!==   Actions

      call pcoast

      call ptext

      if (nobs > 0) call psymb

!==   New page
      call pnew('PAGE')

      call pclose

      if (nobs > 0) then
         deallocate(lat, lon, value)
      endif

 9999 continue

      call exit(errflg)

      end program plotobs
