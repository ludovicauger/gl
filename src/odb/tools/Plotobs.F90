!#ifdef RS6K
!@PROCESS NOEXTNAME
!#endif
      PROGRAM PLOTOBS
!
!-----------------------------
!
      USE PARKIND1  ,ONLY : JPIM ,JPRB, JPRM
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

      implicit none
      REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-- These two following lines are for the only "real*4" variables left
      REAL(KIND=JPRM), allocatable :: tmp_r4(:)
      REAL(KIND=JPRM) :: r4min, r4max, r4scale(1:5)

      INTEGER(KIND=JPIM) iargc, numargs
      external iargc, getarg
      character(len=2) ch
      character(len=30) device
      character(len=30), allocatable :: scolor(:)
      REAL(KIND=JPRB), parameter :: eps = 1.0e-8_JPRB
      REAL(KIND=JPRB), parameter :: bigeps = 1.0e-3_JPRB
      INTEGER(KIND=JPIM), parameter :: maxint = 2147483647
      REAL(KIND=JPRB), allocatable :: lat(:), lon(:), value1(:), value2(:)
      REAL(KIND=JPRB), allocatable :: smintab(:), smaxtab(:), sheight(:)
      INTEGER(KIND=JPIM), allocatable :: smarker(:), nrows(:)
      INTEGER(KIND=JPIM) j, k, nskip, nobs, ncolor, npes, jpe, jj, jlat, jlon, jdot
      character(len=80) headers(3), cline, display
      character(len=255) param, binfile, txtfile, label
      character(len=256) user_text
      character(len=30) land_shade_color, projection, projection_params
      INTEGER(KIND=JPIM) ishade_land
      REAL(KIND=JPRB) OBNLAT, OBSLAT, OBWLON, OBELON
      REAL(KIND=JPRB) LATDELTA, LONDELTA
      REAL(KIND=JPRB) value_min, value_max, scale(0:5)
      REAL(KIND=JPRB) delta, pixel_scaling
      REAL(KIND=JPRB) grid_spacing,  rdummy
      REAL(KIND=JPRB) minvalue_t, maxvalue_t
      REAL(KIND=JPRB) minvalue_u, maxvalue_u
      REAL(KIND=JPRB) minvalue_v, maxvalue_v
      INTEGER(KIND=JPIM) errflg, ierr, io, iptr, nobstot, iscale
      logical binmode, wind_arrows, contour_shading, marker_plot, LLdebug
      logical accumulate, transform_latlon, read_report_file
      logical gif_conv, show_plot, filled, label_given
      logical number_marker, zero_marker, scan_mode, has_legend, has_scaling
      REAL(KIND=JPRB), allocatable :: t(:,:), u(:,:), v(:,:)
      INTEGER(KIND=JPIM) mlon, mlat
      REAL(KIND=JPRB) rstep, rlonstart, rlatstart, mdi, zero
      REAL(KIND=JPRB) origin_lat, origin_lon
      REAL(KIND=JPRB) ll_latlon(2), ur_latlon(2) ! lower-left & upper-right
      REAL(KIND=JPRB) spacing_lat, spacing_lon
      REAL(KIND=JPRB) scale_symbol_ht
      REAL(KIND=JPRB) ZARG, rad2deg
      rad2deg(ZARG) =  57.295779513082323d0 * ZARG
      INTEGER(KIND=JPIM) ipools, jpool, icnt
      INTEGER(KIND=JPIM) nobs_actual, nobstot_actual
      character(len=20) psfile

!------------------

      LHOOK = .FALSE. ! Change this explicitly if you want Dr.Hook traces
      IF (LHOOK) CALL DR_HOOK('PLOTOBS',0,ZHOOK_HANDLE)

      numargs = iargc()
      io = 5
      errflg = 0
      label = 'myplot'
      txtfile = ' '
      binfile = ' '
      binmode = .FALSE.
      projection = 'CYLINDRICAL'
      projection_params = ' '
      wind_arrows = .FALSE.
      contour_shading = .FALSE.
      grid_spacing = 5
      accumulate = .FALSE.
      mdi = -1e20_JPRB
      zero = 0
      transform_latlon = .FALSE.
      read_report_file = .FALSE.
      marker_plot = .TRUE.
      gif_conv = .FALSE.
      show_plot = .FALSE.
      filled = .FALSE.
      label_given = .FALSE.
      number_marker = .FALSE.
      zero_marker = .FALSE.
      ll_latlon(1) = -90
      ll_latlon(2) = -180
      ur_latlon(1) =  90
      ur_latlon(2) =  180
      spacing_lat = 30
      spacing_lon = 30
      scale_symbol_ht = 1
      pixel_scaling = 1
      iscale = 0
      scale(:) = 0
      LLdebug = .FALSE.
#ifdef NEW_MAGICS
      psfile = 'magics_output.ps'
#else
      psfile = 'ps'
#endif
      call getenv('MAGICS_DEVICE',device)
      if (device == ' ') device = 'PS_COL'
!      if (device == ' ') device = 'PNG'
      
!      do j=0,numargs
!         call getarg(j,param)
!         print *,trim(param)
!      enddo

      do j=1,numargs
         call getarg(j,param)
         if (param(1:2) == '-d') then
            device = trim(adjustl(param(3:)))
         else if (param(1:2) == '-D') then
            LLdebug = .TRUE.
         else if (param(1:2) == '-l') then
            label = trim(adjustl(param(3:)))
            label_given = .TRUE.
         else if (param(1:2) == '-b') then
            binmode = .TRUE.
            binfile = trim(adjustl(param(3:)))
            if (.not.label_given) then
               jj = index(binfile,'/',back=.true.)
               if (jj == 0) jj = 1
               jdot = index(binfile,'.',back=.true.)
               if (jdot == 0) jdot = len_trim(binfile)
               label = binfile(jj:jdot-1)
               label_given = .TRUE.
            endif
         else if (param(1:2) == '-i') then
            binmode = .FALSE.
            txtfile = trim(adjustl(param(3:)))
            if (.not.label_given) then
               jj = index(txtfile,'/',back=.true.)
               if (jj == 0) jj = 1
               jdot = index(txtfile,'.',back=.true.)
               if (jdot == 0) jdot = len_trim(txtfile)
               label = txtfile(jj:jdot-1)
               label_given = .TRUE.
            endif
         else if (param(1:2) == '-p') then
            projection = trim(adjustl(param(3:)))
         else if (param(1:2) == '-g') then
            param = trim(adjustl(param(3:)))
            if (param /= ' ') read(param,*) grid_spacing
            if (grid_spacing < 1) grid_spacing = 1
         else if (param == '-W') then
            wind_arrows = .TRUE.
         else if (param == '-C') then
            contour_shading = .TRUE.
         else if (param == '-A') then
            accumulate = .TRUE.
            mdi = 0
         else if (param == '-T') then
            transform_latlon = .TRUE.
         else if (param == '-R') then
            read_report_file = .TRUE.
            binmode = .FALSE.
         else if (param == '-M') then
            marker_plot = .FALSE.
         else if (param == '-N') then
            number_marker = .TRUE.
         else if (param == '-z') then
            zero_marker = .TRUE.
         else if (param == '-s') then
            call getenv('DISPLAY',display)
            show_plot = (display /= ' ')
         else if (param(1:2) == '-a') then
            param = trim(adjustl(param(3:)))
            if (param /= ' ') read(param,*) ll_latlon(1:2),ur_latlon(1:2)
         else if (param(1:2) == '-S') then
            param = trim(adjustl(param(3:)))
            if (param /= ' ') read(param,*) spacing_lat, spacing_lon
         else if (param(1:2) == '-x') then
            param = trim(adjustl(param(3:)))
            if (param /= ' ') read(param,*) scale_symbol_ht
            if (scale_symbol_ht < 0) scale_symbol_ht = 1
         else
            print *,'***Error: Unrecognized option "'//trim(param)//'"'
            errflg = errflg + 1
         endif
      enddo

      if (errflg > 0) then
         print *,'Usage: plotobs.x [-ddevice_name] [-ljob_label]'
         print *,'                 [-bbinary_input_file] [-itext_input_file]'
         print *,'                 [-pprojection_name]'
         print *,'                 [-W(ind_arrows)] [-C(ontour_shading)]'
         print *,'                 [-ggrid_spacing_degrees_in_Wind_arrows/Contours]'
         print *,'                 [-A(ccumulate_values, instead_of_averaging)]'
         print *,'                 [-T(ransform_latlon_to_degrees)]'
         print *,'                 [-R(ead_style_as_reading_from_report_file)]'
         print *,'                 [-M(marker_plot_OFF)]'
         print *,'                 [-s(how plot immediately via xv)]'
         print *,'                 [-N(umbers/values_used_as_markers)]'
         print *,'                 [-z(ero_markers_used_unless -N given)]'
         print *,'                 [-xmarker_scaling_factor]'
         print *,'                 [-aOBSLAT,OBWLON,OBNLAT,OBELON ; default: -a-90,-180,90,180]'
         print *,'                 [-Slat_spacing,lon_spacing ; default: -S30,30]'
         print *,'                 [< text_input_file]'
         goto 9999
      endif

      if (binmode) then
         io = 8
         open(unit=io,file=trim(binfile),status='old',&
              form='unformatted',err=911,iostat=ierr)
 911     continue
         if (ierr /= 0) then
            write(0,*)'***Error: Cannot open binfile "'//trim(binfile)//'" : iostat=',ierr
            errflg = ierr
            goto 9999
         endif
      else if (txtfile /= ' ') then
         io = 9
         open(unit=io,file=trim(txtfile),status='old',&
              err=912,iostat=ierr)
 912     continue
         if (ierr /= 0) then
            write(0,*)'***Error: Cannot open txtfile "'//trim(binfile)//'" : iostat=',ierr
            errflg = ierr
            goto 9999
         endif
      endif

      call popen

#ifndef NEW_MAGICS
      if (device == 'GIF') then
         gif_conv = .TRUE.
!         device = 'PNG'
         device = 'PS_COL'
      endif
#endif

      if (device(1:2) == 'PS') then
         call psetc('WORKSTATION_1',device)
      else
#ifdef NEW_MAGICS
         if (device == 'GIF') then
            CALL PSETC('DEVICE','GD')
            CALL PSETC ('GD_FORMAT',    'GIF')
            CALL PSETC ('GD_FILE_NAME', 'myplot.1.gif')
         else if (device == 'JPEG') then
            CALL PSETC('DEVICE','GD')
            CALL PSETC ('GD_FORMAT',    'JPEG')
            CALL PSETC ('GD_FILE_NAME', 'myplot.1.jpg')
         else if (device == 'PNG') then
            CALL PSETC('DEVICE','GD')
            CALL PSETC ('GD_FORMAT',    'PNG')
            CALL PSETC ('GD_FILE_NAME', 'myplot.1.png')
         else
            CALL PSETC('DEVICE',device)
         endif
#else
         CALL PSETC('DEVICE',device)
      !CALL PSETC('DEVICE','JPEG')
#endif
      endif
      CALL PSETC('DEVICE_FILE_NAME','myplot')
      !CALL PSETI('DEVICE_WIDTH',800)
      !CALL PSETI('DEVICE_QUALITY_LEVEL',-1)  sets quality level for JPEG

!      call psetc('WORKSTATION_1',device)
!      if (device == 'X2b') then
!         call psetc('SEGMENTATION','ON')
!      endif

      OBNLAT =  ur_latlon(1)
      OBSLAT =  ll_latlon(1)
      OBWLON =  ll_latlon(2)
      OBELON =  ur_latlon(2)
      origin_lat = (ur_latlon(1) + ll_latlon(1))/2
      origin_lon = (ur_latlon(2) + ll_latlon(2))/2
      pixel_scaling = 0.5_JPRB*(180._JPRB/(OBNLAT-OBSLAT+eps) + 360._JPRB/(OBELON-OBWLON+eps))
      pixel_scaling = max(1._JPRB,pixel_scaling)
      print *,'>>Pixel scaling : ',pixel_scaling
      LATDELTA =  spacing_lat
      LONDELTA =  spacing_lon
      ishade_land = 1
!--     ishade_land = 0
      land_shade_color = 'GREY'

      if (binmode) then
         scan_mode = .TRUE.
         ipools = 2147483647
         icnt = 0
 100     continue
         rewind(io)
         print *,'Plotfile rewound; scan_mode is now ',scan_mode

         nobstot = 0
         nobstot_actual = 0
         iptr = 0
         SCAN_LOOP: do jpool=1,ipools
            if (scan_mode) then
              read(io,end=110) nobs, nobs_actual
            else
              read(io) nobs, nobs_actual
            endif
            icnt = icnt + 1
            nobstot = nobstot + nobs
            nobstot_actual = nobstot_actual + nobs_actual
!            print *,'nobstot, nobs, iptr, scan_mode=',nobstot,nobs,iptr,scan_mode

            do j=1,size(headers)
               read(io) headers(j)
            enddo
            read(io) r4min, r4max, iscale
            value_min = r4min
            value_max = r4max
            scale(0) = iscale
            read(io) r4scale(1:5)
            scale(1:5) = r4scale(1:5)
            read(io) user_text

            has_legend = (iscale >= 0 .and. headers(size(headers)) /= ' ')
            has_scaling = (iscale > 0)

            if (.not. scan_mode .and. jpool == ipools) then
               write(headers(2),'(a,1x,i20)') 'No. of data points ',nobstot_actual
               do j=1,size(headers)
                  if (headers(j) /= ' ') then
                     print *,'>> '//trim(headers(j))
                  endif
               enddo
            endif

            if (scan_mode) then
               if (nobs > 0) then
                  allocate(tmp_r4(nobs))
                  read(io) tmp_r4(:)
                  read(io) tmp_r4(:)
                  read(io) tmp_r4(:)
                  if (wind_arrows) then
                     read(io) tmp_r4(:)
                  endif
                  deallocate(tmp_r4)
               endif
            else
               if (nobs > 0) then
                  allocate(tmp_r4(nobs))
                  read(io) tmp_r4(:)
                  lat(iptr+1:iptr+nobs) = tmp_r4(:)
                  read(io) tmp_r4(:)
                  lon(iptr+1:iptr+nobs) = tmp_r4(:)
                  read(io) tmp_r4(:)
                  value1(iptr+1:iptr+nobs) = tmp_r4(:)
                  filled = .TRUE.
                  if (wind_arrows) then
                     read(io) tmp_r4(:)
                     value2(iptr+1:iptr+nobs) = tmp_r4(:)
                  else
                     value2(iptr+1:iptr+nobs) = 0
                  endif
                  deallocate(tmp_r4)
               endif ! if (nobs > 0) then
            endif ! if (scan_mode) then
            iptr = iptr+nobs
         enddo SCAN_LOOP ! do jpool=1,ipools

 110     continue
         if (scan_mode) then
            print *,'>>Total no. of (lat,lon)-obs. markers    : ',nobstot
            ipools = icnt
            print *,'>>Total no. of pools (data chunks) found : ',ipools
            allocate(lat(nobstot))
            allocate(lon(nobstot))
            allocate(value1(nobstot))
            allocate(value2(nobstot))
            scan_mode = .FALSE.
            goto 100
         endif

         nobs = nobstot

      else
         if (read_report_file) then
            do j=1,size(headers)
               headers(j) = ' '
            enddo
         else
            do j=1,size(headers)
               read(io,'(a)') headers(j)
!               print *,trim(headers(j))
            enddo
         endif

         if (read_report_file) then
            read(io,'(1x,a)') cline
            read(cline,*) nskip, npes
            allocate(nrows(npes))
            nrows(:) = 0
            read(cline,*) nskip, npes, (nrows(jpe),jpe=1,npes)
            nobs = sum(nrows(:))
!            print *,'nskip=',nskip
            if (wind_arrows) nskip = (nskip - 3) + 2
!            print *,'nskip=',nskip
            if (label_given) then
               headers(1) = label
               write(headers(2),*)' No. of data points : ',sum(nrows)
            endif
         else
            read(io,*) nobs
         endif
         
         allocate(lat(nobs))
         allocate(lon(nobs))
         allocate(value1(nobs))
         allocate(value2(nobs))

         if (nobs > 0) then
            if (read_report_file) then
               value1(:) = 0
               value2(:) = 0
               k = 0
               do jpe=1,npes
                  read(io,*)
                  read(io,*)
                  read(io,*)
                  read(io,*)
                  read(io,*)
                  if (wind_arrows) then
                     do j=1,nrows(jpe)
                        k = k + 1
                        read(io,*) lat(k),lon(k),value1(k),(rdummy,jj=1,nskip),value2(k)
                     enddo
                  else if (contour_shading) then
                     do j=1,nrows(jpe)
                        k = k + 1
                        read(io,*) lat(k),lon(k),value1(k)
                     enddo
                  else 
                     if (nskip > 2) then
                        do j=1,nrows(jpe)
                           k = k + 1
                           read(io,*) lat(k),lon(k),value1(k)
                        enddo
                     else
                        do j=1,nrows(jpe)
                           k = k + 1
                           read(io,*) lat(k),lon(k)
                        enddo
                     endif
                  endif
               enddo ! do jpe=1,npes
               if (.not.wind_arrows .and. .not.contour_shading .and. nskip > 2) then
!                  do k=1,nobs
!                     value1(k) = mod(value1(k) - 1, real(ncolor,kind=JPRB)) + 1
!                  enddo
                  filled = .TRUE.
               endif
            else
               read(io,*) lat(:)
               read(io,*) lon(:)
               if (contour_shading) then
                  read(io,*) value1(:)
               else
                  value1(:) = 0
               endif
               if (wind_arrows) then
                  read(io,*) value2(:)
               else
                  value2(:) = 0
               endif
            endif
         endif
      endif

      close(io)

      print *,nobs,' pixels read in.'

      call getenv('TEXT_LINE_1',cline)
      if (cline /= ' ') headers(1) = cline
      call getenv('TEXT_LINE_2',cline)
      if (cline /= ' ') headers(2) = cline

      do j=1,size(headers)
         print *,trim(headers(j))
      enddo

      if (transform_latlon) then
         do j=1,nobs
           lat(j) = rad2deg(lat(j))
           lon(j) = rad2deg(lon(j))
         enddo
      endif

      ncolor = 1
      if (has_legend) ncolor = 8
      allocate(scolor(ncolor), smintab(ncolor), smaxtab(ncolor))

      allocate(sheight(ncolor))
      sheight(:) =  0.1_JPRB * scale_symbol_ht * pixel_scaling

      scolor( 1) = 'NAVY'
      if (has_legend) then
         scolor( 2) = 'BLUE'
         scolor( 3) = 'CYAN'
         scolor( 4) = 'GREEN'
         scolor( 5) = 'YELLOW'
         scolor( 6) = 'ORANGE'
         scolor( 7) = 'RED'
         scolor( 8) = 'PURPLE'
      endif

      allocate(smarker(ncolor))
      if (zero_marker) then
         smarker(:) =  0
      else
!         smarker(:) = 18
         smarker(:) = 15
      endif

!==   Plot layout

      call psetc('LAYOUT','POSITIONAL')
      call psetc('PLOT_START','TOP')
      call psetc('PLOT_DIRECTION','HORIZONTAL')
      call psetr('PAGE_Y_LENGTH',20._JPRB)
      call psetr('PAGE_X_LENGTH',29._JPRB)
!      call psetr('SUPER_PAGE_Y_LENGTH',20._JPRB)
!      call psetr('SUPER_PAGE_X_LENGTH',29._JPRB)

!-      call psetc('PAGE_FRAME','ON')
      call psetc('PAGE_FRAME','OFF')

      call psetc('PAGE_ID_LINE','ON')
!-      call psetc('PAGE_ID_LINE','OFF')

      call psetc('PAGE_ID_LINE_QUALITY','HIGH')

      call psetc('PAGE_ID_LINE_SYSTEM_PLOT','ON')
      call psetc('PAGE_ID_LINE_DATE_PLOT','ON')
      call psetc('PAGE_ID_LINE_ERRORS_PLOT','OFF')
      call psetc('PAGE_ID_LINE_LOGO_PLOT','ON')

      call psetc('PAGE_ID_LINE_USER_TEXT_PLOT','ON')
      call psetc('PAGE_ID_LINE_USER_TEXT','   '//trim(user_text))
     
!==   Limited area & map projection

      call psetc('SUBPAGE_FRAME','OFF')
      call psetc('SUBPAGE_MAP_AREA_DEFINITION','CORNERS')
      call psetr('SUBPAGE_LOWER_LEFT_LATITUDE  ',OBSLAT)
      call psetr('SUBPAGE_LOWER_LEFT_LONGITUDE ',OBWLON)
      call psetr('SUBPAGE_UPPER_RIGHT_LATITUDE ',OBNLAT)
      call psetr('SUBPAGE_UPPER_RIGHT_LONGITUDE',OBELON)

      if (projection == 'AITOFF') then
        call psetc('SUBPAGE_MAP_PROJECTION','AITOFF')
        call psetr('SUBPAGE_MAP_VERTICAL_LONGITUDE',origin_lon)
      else if (projection == 'POLAR_STEREOGRAPHIC' .or. &
              &projection == 'POLAR') then
        call psetc('SUBPAGE_MAP_PROJECTION','POLAR_STEREOGRAPHIC')
        call psetc('SUBPAGE_MAP_AREA_DEFINITION', 'CENTRE')
        call psetr('SUBPAGE_MAP_CENTRE_LONGITUDE', origin_lon)
        call psetr('SUBPAGE_MAP_CENTRE_LATITUDE', origin_lat)
        call psetr('SUBPAGE_MAP_SCALE', 35.E6_JPRB)
      else
        call psetc('SUBPAGE_MAP_PROJECTION','CYLINDRICAL')
      endif

      call psetc('MAP_GRID_COLOUR','BLACK')
      call psetr('MAP_GRID_LATITUDE_INCREMENT',LATDELTA)
      call psetr('MAP_GRID_LONGITUDE_INCREMENT',LONDELTA)

      call psetc('MAP_LABEL','ON')
      call psetc('MAP_LABEL_QUALITY','HIGH')
      call psetr('MAP_LABEL_HEIGHT', 0.2_JPRB)
      
!==   Coastline settings

      call psetc('MAP_COASTLINE_RESOLUTION','HIGH')
      call psetc('MAP_COASTLINE_COLOUR','BLACK')
      if (ishade_land > 0) then
         call psetc('MAP_COASTLINE_LAND_SHADE','ON')
         call psetc('MAP_COASTLINE_LAND_SHADE_COLOUR', trim(land_shade_color))
      else
         call psetc('MAP_COASTLINE_LAND_SHADE','OFF')
      endif
         
!==   Text

      call psetc('TEXT_MODE','TITLE')
      call psetc('TEXT_QUALITY','HIGH')
      call pseti('TEXT_LINE_COUNT',size(headers))
      
      call preset('TEXT_REFERENCE_CHARACTER_HEIGHT')
      call psetc('TEXT_JUSTIFICATION','LEFT')
!      call psetc('TEXT_JUSTIFICATION','CENTRE')
      
      do j=1,size(headers)
         ch = adjustl(char(j + ichar('0')))
         call preset('TEXT_LINE_HEIGHT_RATIO_'//ch)
         call preset('TEXT_LINE_'//ch)
      enddo
      
     call psetr('TEXT_LINE_HEIGHT_RATIO_1',0.3_JPRB)
     call psetr('TEXT_LINE_HEIGHT_RATIO_2',0.3_JPRB)
     call psetr('TEXT_LINE_HEIGHT_RATIO_3',0.3_JPRB)

      do j=1,size(headers)
         ch = adjustl(char(j + ichar('0')))
         call psetc('TEXT_LINE_'//ch,trim(headers(j)))
      enddo

!==
      if (contour_shading .or. wind_arrows) then
        mlon = 360d0/grid_spacing
!        mlon = mlon + mod(mlon+1,2)
        mlat = mlon/2
        rstep = 180d0/mlat
        rlatstart = 90d0 - rstep * 0.5d0
        rlonstart = 0.

        print *,'grid_spacing, mlon, mlat=',grid_spacing, mlon, mlat
        print *,'rstep, rlonstart, rlatstart=',rstep, rlonstart, rlatstart

        call psetr('INPUT_FIELD_INITIAL_LONGITUDE',rlonstart)
        call psetr('INPUT_FIELD_INITIAL_LATITUDE',rlatstart)
        call psetr('INPUT_FIELD_LONGITUDE_STEP',rstep)
        call psetr('INPUT_FIELD_LATITUDE_STEP',-rstep)
        call psetc('INPUT_FIELD_PRIMARY_INDEX','LONGITUDE')
      endif

!==   Wind arrows

      if (wind_arrows) then
        print *,'Wind arrows ...'

        allocate(u(mlon,mlat))
        call map2grid(mdi, grid_spacing, .FALSE., &
                      u, mlon, mlat, &
                      lat, lon, value1, nobs, &
                      minvalue_u, maxvalue_u)
        print *,'minvalue_u, maxvalue_u=',minvalue_u, maxvalue_u
        call pset2r('INPUT_WIND_U_COMPONENT',u,mlon,mlat)

        allocate(v(mlon,mlat))
        call map2grid(mdi, grid_spacing, .FALSE., &
                      v, mlon, mlat, &
                      lat, lon, value2, nobs, &
                      minvalue_v, maxvalue_v)
        print *,'minvalue_v, maxvalue_v=',minvalue_v, maxvalue_v
        call pset2r('INPUT_WIND_V_COMPONENT',v,mlon,mlat)

        do j=1,nobs
           value1(j) = sqrt(value1(j) * value1(j) + value2(j) * value2(j))
        enddo
      endif

!==   Contour shading

      if (contour_shading) then
        print *,'Contour shading ...'

        allocate(t(mlon,mlat))

        call map2grid(mdi, grid_spacing, accumulate, &
                      t, mlon, mlat, &
                      lat, lon, value1, nobs, &
                      minvalue_t, maxvalue_t)

        print *,'minvalue_t, maxvalue_t=',minvalue_t, maxvalue_t

        call pset2r('INPUT_FIELD',t,mlon,mlat)

        call psetc('CONTOUR_SHADE','ON')
        call psetc('CONTOUR_SHADE_METHOD','AREA_FILL')
!        call psetc('CONTOUR_LEVEL_SELECTION_TYPE','INTERVAL')
        call psetc('CONTOUR_LEVEL_SELECTION_TYPE','COUNT')
!        call pseti('CONTOUR_LEVEL_COUNT',7)
        call psetr('CONTOUR_MAX_LEVEL',maxvalue_t)
        call psetr('CONTOUR_MIN_LEVEL',minvalue_t)
!        call psetr('CONTOUR_REFERENCE_LEVEL',(maxvalue_t + minvalue_t) * 0.5_JPRB)

        call psetr('INPUT_FIELD_SUPPRESS_BELOW',minvalue_t)
        call psetc('CONTOUR_HILO','OFF')
        call psetc('CONTOUR_LABEL','OFF')

        call psetc('LEGEND','ON')
        call psetc('LEGEND_ENTRY','ON')
        call psetr('LEGEND_ENTRY_MINIMUM_HEIGHT',0.2_JPRB)
        call psetc('LEGEND_BORDER','ON')
        call psetc('LEGEND_DISPLAY_TYPE','CONTINUOUS')
      endif

!==   Markers

      if (marker_plot) then
        call psetc('SYMBOL_POSITION_MODE','GEOGRAPHIC')
        call psetc('SYMBOL_TABLE_MODE','ON')
        if (nobs > 0) then
          call pset1r('SYMBOL_INPUT_X_POSITION',lon,nobs)
          call pset1r('SYMBOL_INPUT_Y_POSITION',lat,nobs)
          if (.not.filled) value1(:) = 0
          if (value_min > value_max) then ! automatique
            value_min = minval(value1(:))
            value_max = maxval(value1(:))
          endif
          if (has_scaling) then
            if (iscale == 1) then
              value_min = scale(1) * value_min + scale(2)
              value_max = scale(1) * value_max + scale(2)
              value1(:) = scale(1) * value1(:) + scale(2)
            else if (iscale == 2) then
              value_min = int(scale(1) * value_min) + scale(2)
              value_max = int(scale(1) * value_max) + scale(2)
              value1(:) = int(scale(1) * value1(:)) + scale(2)
            else if (iscale == 3) then
              value_min = mod(int(value_min), int(scale(1))) + scale(2)
              value_max = mod(int(value_max), int(scale(1))) + scale(2)
              value1(:) = mod(int(value1(:)), int(scale(1))) + scale(2)
            else if (iscale == 4) then
              value_min = IAND(int(value_min), int(scale(1))) + scale(2)
              value_max = IAND(int(value_max), int(scale(1))) + scale(2)
              value1(:) = IAND(int(value1(:)), int(scale(1))) + scale(2)
            endif
          endif
          where (value1(:) < value_min) value1(:) = value_min
          where (value1(:) > value_max) value1(:) = value_max
          if (has_legend) then
             delta=(value_max-value_min)/ncolor
             do j=1,ncolor
               smaxtab(j)=value_min + j*delta
               smintab(j)=value_min + (j-1)*delta
             enddo
             smaxtab(ncolor) = (1+eps)*value_max
             smintab(1) = (1-eps)*value_min
             if (abs(value_max) < maxint .and. &
                 abs(value_min) < maxint .and. &
                 value_max - value_min > ncolor) then
               do j=1,ncolor
                 smaxtab(j) = nint(smaxtab(j))
                 smintab(j) =  int(smintab(j))
               enddo
             endif
             do j=1,ncolor-1
               smintab(j+1) = smaxtab(j)
             enddo
             if (smintab(1) == smaxtab(ncolor)) then
               smintab(1) = smintab(1) - bigeps
               smaxtab(ncolor) = smaxtab(ncolor) + bigeps
              endif
          else
             smaxtab(:) = 1 + eps
             smintab(:) = 0
          endif
          
          if (LLdebug) then
             do j=1,ncolor
                write(0,*) 'Color#',j,' : '//scolor(j)//' , range=[',           &
                     &       smintab(j),',', smaxtab(j),'), marker#',smarker(j)
             enddo
          endif

          call pset1c('SYMBOL_COLOUR_TABLE',scolor,ncolor)
          call pset1r('SYMBOL_MIN_TABLE', smintab, ncolor)
          call pset1r('SYMBOL_MAX_TABLE', smaxtab, ncolor)
          call pset1r('SYMBOL_INPUT_NUMBER_LIST', value1, nobs)
          if (has_legend) then
            call psetc('LEGEND','ON')
            call psetc('LEGEND_ENTRY','ON')
            call psetc('LEGEND_TITLE','OFF')
            call psetc('LEGEND_SYMBOL_HEIGHT_MODE','AS_TEXT')
            call psetr('LEGEND_ENTRY_MINIMUM_HEIGHT',0.2_JPRB)
!            call psetc('LEGEND_BORDER','ON')
            call psetc('LEGEND_DISPLAY_TYPE','CONTINUOUS')
            call psetc('LEGEND_ENTRY_PLOT_DIRECTION','COLUMN')
            call pseti('LEGEND_COLUMN_COUNT',1)
#ifdef NEW_MAGICS
            call psetc('LEGEND_BOX_MODE', 'POSITIONAL')
            call psetr('LEGEND_BOX_X_POSITION', 26.75_JPRB)
            call psetr('LEGEND_BOX_Y_POSITION',  1.5_JPRB)
            call psetr('LEGEND_BOX_X_LENGTH',    3._JPRB)
            call psetr('LEGEND_BOX_Y_LENGTH',    12.0_JPRB)
#endif
          else
            call psetc('LEGEND','OFF')
          endif
        endif

        if (number_marker) then
           call psetr('SYMBOL_HEIGHT',0.1_JPRB * scale_symbol_ht * pixel_scaling)
           call psetc('SYMBOL_TYPE','NUMBER')
        else
           call psetr('SYMBOL_HEIGHT',0.07_JPRB * scale_symbol_ht * pixel_scaling)
           call psetc('SYMBOL_TYPE','MARKER')
           call pset1i('SYMBOL_MARKER_TABLE',smarker, ncolor)
        endif

        call pset1r('SYMBOL_HEIGHT_TABLE', sheight, ncolor)

      endif

!==   Actions

      call pcoast

      if (nobs > 0) then
        if (contour_shading) call pcont
        if (wind_arrows)     call pwind
        if (marker_plot)     call psymb
      endif

      call ptext

!==   New page
      call pnew('PAGE')

      call pclose

      if (allocated(lat)) deallocate(lat)
      if (allocated(lon)) deallocate(lon)
      if (allocated(value1)) deallocate(value1)
      if (allocated(value2)) deallocate(value2)

 9999 continue

      if (errflg == 0) then
         if (device == 'PNG') then
            if (gif_conv) then
               call system('convert myplot.1.png '//trim(label)//'.gif;'// &
                           'rm -f myplot.1.png')
               print *,'Plotfile "'//trim(label)//'.gif" written'
               if (show_plot) call system('xv '//trim(label)//'.gif &')
            else
               call system('mv myplot.1.png '//trim(label)//'.png')
               print *,'Plotfile "'//trim(label)//'.png" written'
               if (show_plot) call system('xv '//trim(label)//'.png &')
            endif
         else if (device == 'JPEG') then
            call system('mv myplot.1.jpg '//trim(label)//'.jpg')
            print *,'Plotfile "'//trim(label)//'.jpg" written'
            if (show_plot) call system('xv '//trim(label)//'.jpg &')
         else if (device == 'GIF') then
            call system('mv myplot.1.gif '//trim(label)//'.gif')
            print *,'Plotfile "'//trim(label)//'.gif" written'
            if (show_plot) call system('xv '//trim(label)//'.gif &')
         else if (device(1:2) == 'PS') then
            if (gif_conv) then
               call system('convert -rotate 90 '//trim(psfile)//' '//trim(label)//'.gif;'// &
                           'rm -f '//trim(psfile))
               print *,'Plotfile "'//trim(label)//'.gif" written'
               if (show_plot) call system('xv '//trim(label)//'.gif &')
            else
               call system('mv '//trim(psfile)//' '//trim(label)//'.ps')
               print *,'Plotfile "'//trim(label)//'.ps" written'
               if (show_plot) call system('gv '//trim(label)//'.ps &')
            endif
         endif
      endif

      IF (LHOOK) CALL DR_HOOK('PLOTOBS',1,ZHOOK_HANDLE)

      call exit(errflg)

      end program plotobs

!#ifdef RS6K
!@PROCESS NOEXTNAME
!#endif
      subroutine map2grid(mdi, grid_spacing, accumulate, &
                          t, mlon, mlat, &
                          lat, lon, value, nobs, &
                          minvalue, maxvalue)
      USE PARKIND1  ,ONLY : JPIM     ,JPRB
      USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
      implicit none
      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      INTEGER(KIND=JPIM), intent(in)  :: mlon, mlat, nobs
      logical, intent(in)  :: accumulate
      REAL(KIND=JPRB), intent(in)  :: mdi, grid_spacing, lat(nobs), lon(nobs), value(nobs)
      REAL(KIND=JPRB), intent(out) :: t(mlon, mlat), minvalue, maxvalue
      REAL(KIND=JPRB) zlat, zlon, platinc, ploninc
      INTEGER(KIND=JPIM) j, jx, jy, id
      INTEGER(KIND=JPIM) box_x(nobs), box_y(nobs), ncount(mlon, mlat)
      
      IF (LHOOK) CALL DR_HOOK('MAP2GRID',0,ZHOOK_HANDLE)
      platinc = grid_spacing
      ploninc = grid_spacing
      ncount(:,:) = 0
      do j=1,nobs
         zlat = lat(j)
         zlon = lon(j)
         if (zlon < 0) zlon = zlon + 360
         jx = max(1,min(mlat,int((90-zlat+platinc)/platinc)))
         jy = max(1,min(mlon,nint((zlon+ploninc)/ploninc)))
         box_x(j) = jx
         box_y(j) = jy
         ncount(jy,jx) = ncount(jy,jx) + 1
      enddo

      t(:,:) = 0
      do j=1,nobs
        jx = box_x(j)
        jy = box_y(j)
        t(jy,jx) = t(jy,jx) + value(j)
      enddo

      if (accumulate) then
         where (ncount == 0)
            t = mdi
         end where
      else
         where (ncount > 0)
            t = t/ncount
         elsewhere
            t = mdi
         endwhere
      endif

      minvalue = +huge(minvalue)
      maxvalue = -huge(maxvalue)
      do j=1,nobs
        jx = box_x(j)
        jy = box_y(j)
        minvalue = min(minvalue, t(jy,jx))
        maxvalue = max(maxvalue, t(jy,jx))
      enddo      

      IF (LHOOK) CALL DR_HOOK('MAP2GRID',1,ZHOOK_HANDLE)
      end subroutine map2grid


