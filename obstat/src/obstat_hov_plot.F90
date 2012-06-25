PROGRAM sat_hov_plot
!
! DESCRIPTION
! -----------
!  Produce HOV diagrams of statistics from obstat gridded statistics in GRIB2
!
! INTERFACE
! ---------
!  Standalone program using namelist
!
! EXTERNALS
! ---------
!  GRIB_API
!
! MODIFICATION
! ------------
!
! M. DAHOUI        ECMWF         200906          *Original based on satmon sat_hov_plot.F90*


  use grib_api
  use mod_obstat_plot
  use string_utility

  implicit none

! 1. Variables for grid specification
!-------------------------------------------------------------------------------
  integer, parameter  ::  maxfields=13    ,&! maximum number of fields to plot
                          maxsteps=3000   ,&! maximum number of time steps
                          maxflag=15      ,&! maximum number of flags
                          maxfov=1        ,&!
                          maxchan=400     ,&! maximum number of channels 
                          maxlev=20         ! maximum number of contour levels 

! 2. Namelist variables 
!-----------------------------------------------------------------------------------------
  integer        :: nfields               ,&! number of fields to plot
                    nflag                 ,&! number of flags to plot
                    nfile                 ,&! number of input files (max=2)
                    ncol                  ,&! number of input colours
                    nuser_items           ,&! number of user defined items
                    nuser_flags           ,&! number of user defined flags
                    isel_flag(maxflag)=0  ,&! list of flags to plot
                    nselect               ,&! number of channels/levels to treat
                    isel_chan(maxchan)=0  ,&! list of channels/levels to treat
                    isel_chan2(maxchan)=0 ,&! list of channels/levels to treat (used to comapre with other data set)
                    isel_fov(maxfov)=0    ,&! list of field of view/observation angles to plot 
                    date_start            ,&! first date to plot
                    date_end              ,&! last date to plot
                    nsat                  ,&! number of satellites involved
                    step                    ! time increment in hours

  character (len=240)::                    &
            cfieldname(maxfields)=" "     ,&! selected fields
            cfieldname_in(maxfields)=" "  ,&! selected fields / input
            cuser_items(maxfields)=" "    ,&! selected user defined items
            cuser_flags(maxflag)=" "        ! selected user defined flags

  character (len=50) :: cdummy, cdummy2=""  ! dummy string

  character (len=240):: &
                             mode         ,&! calling mode / data type
                             mode_title   ,&! calling mode / data type
                             file_gr(2)   ,&! GRIB input file
                             index_file     ! grib index file


  character (len=20)    :: ctem
  character (len=2)     :: clev  
  character (len=7)     :: ctop, cbot, chan_suffix
  character (len=19)    :: cstart, cend     ! start and end dates as string
  character (len=40)    :: csens(2), csat(2), cexpver(2), cstreams(2)
  character (len=40)    :: cselect, cstep   ! flag and step as string for titles building
  character (len=3)     :: cgroupstat       ! switch for statistics grouping (provided by the namelist)
  character (len=40), allocatable  :: cflag(:)

  logical, allocatable  :: mask(:,:,:,:,:)  ! data mask

  logical               :: lct
  logical               :: lplot_outl=.true.! if .T. plot outliers
  logical               :: lsubstract       ! =.t. if two data sets are to be compared
  logical               :: plot_title=.true.! switch off the plotting of titles
  logical               :: autoscale=.true. ! switch on/off the autoscaling
  logical               :: level_found
  logical           :: lplot_normalized=.true.

  logical ::&
    l_hov_lat=.false.      ! l_hov_lat=true to plot latitude-time hovmoeller plot 
                           ! of zonal means 
                           ! l_hov_lat=false to plot level-time hovmoeller plot 
                           ! of global means
  logical ::&              ! l_lev_lat=true to plot level-latitude
    l_lev_lat=.false.

  logical ::&              ! l_lev_time=true to plot channels against time
    l_lev_time=.false.  

  logical ::&              ! l_hov_lon=true to plot time-longitudes hov
    l_hov_lon=.false.

  logical :: lnorm=.false. ! normalised statistics (e.g for gpsro)

  integer :: k1,k2,k3
  real    :: ztime,ztprev,timsoft

! 3. Data variables
!-------------------------------------------------------------------------------
  integer ::                &
    satellite              ,&! satellite id
    sensor                 ,&! sensor id
    ind_chan(maxchan)      ,&! array positions of found channels
    ind_flag(maxflag)      ,&! array positions of found flags
    yy1,mm1,dd1,hh1        ,&! start date
    yy2,mm2,dd2,hh2        ,&! end date
    dtime,ndates

  integer :: nrvals                         ! nbr of vals in y-axis
  integer :: step_gr                        ! time step from the input grib
  integer :: nrlat, nrlon, nbrpts           ! nbr of lats, lons and grid points
  integer :: ilat, ilon, ilats              ! 
  integer :: ilat_north, ilat_south         ! data selection by latitude band
  integer :: ifile,igrib,it,iret,ivar
  integer :: iflag_gr, ichan_gr,ichan2_gr
  integer :: iphase, iphase_gr
  integer :: iscan,ifov
  integer :: idim1, idim2, idim3, idim4, idim5, idim6
  integer :: streams(2)
  integer :: ich,if,ictime, il1, il2
  integer :: iyymmddhh, itime, idate, itime_shift, date_ed
  integer :: time_min
  integer :: count_t(2)
  integer :: ichan,iflag,jf,jff,chan_index, level 
  integer :: narea, iarea
  integer :: nsats, isat
  integer :: nchannels, ichan1 
  integer :: orbitmode=0                    ! orbitmode is used to plot ascending/descending orbits 
                                            ! (if =0 the orbit mode is deactivated)
  integer :: idx_nbr, idx_bcor, idx_fgdep ,&! fields indexes
             idx_andep, idx_fgdep_bcor    ,&!
             idx_andep_bcor
  integer :: f, ii, ip, ig, i, j, idx       ! local variables for loops
  integer :: ncolours                       ! number of colours

  integer, allocatable :: times(:)        ,&!
       times_in(:,:),isats(:),fields_idx(:)

! variables used to read grib indexes
  integer :: iparams_size, iflags_size, iphases_size,&
             isurfaces_size, idates_size            ,&
             ilevels1_size,ilevels2_size
  integer :: grib_idx
  integer, allocatable :: idates(:), iparams(:)     ,&
             iphases(:), ilevels1(:),ilevels2(:)    ,&
             iflags(:), ifovs(:), isurfaces(:)
  


  real    :: zglat, zglon, zgrnorth, zgrsouth, zgrwest, zgreast  

  real    :: fovsize

  real    :: pres_t(maxchan), pres_b(maxchan)
  real    :: zmax, zmin
  real    :: zmean, pres_bb, pres_tt ,&
             dlat_h        !latitude resolution of hovmoeller file
  real    :: miss_val=9999.
  real    :: default=-2147483647.
  real, allocatable :: zarr(:,:), zarr2(:,:), znum(:,:)

  real, dimension(30)  :: levels     ! holds scales

  real, allocatable    :: zrms(:)    ! local variables used to compute stdv
  real, allocatable    ::       &
    array_temp(:,:,:,:,:)      ,&! temporary array for time sorting
    array_data(:,:,:,:,:,:,:)  ,&! statistics holder
    array2_data(:,:,:,:,:,:,:)   ! second statistics holder used in case of orbit statistics merging

  real, allocatable ::  &    
    array(:,:,:,:,:)   ,&    ! data holder array after re-computation of statistics 
    array2(:,:,:,:,:)        ! data holder array after re-computation of statistics
  real, allocatable :: ndata(:,:,:), ndata2(:,:,:) ! data counts
  real, allocatable ::  &    
    lat(:)      ,&! latitude values
    lon(:)      ,&! longitude values
    lat_plot(:) ,&! latitude values
    lon_plot(:) ,&! longitude values
    chan_plot(:),&! latitude values
    lev_plot(:)   ! levels/channels values used for l_lev_time and l_lev_lat

  real :: anwlon,aselon,anwlat, aselat ! requested HOV area
  real :: ZN1, Z11, Z12              ,&! temporary real values used for statistics re-computation
          ZN2, Z21, Z22                ! These variables are used to reduce the size of the code
  real :: ZN1_2=0.,Z11_2=0.,Z12_2=0. ,&! Similar to above but for the second data in case of orbit stats merging
          ZN2_2=0., Z21_2=0., Z22_2=0.


! Variables used for the scaling. Values are either provided via the namelist or computed dynamically
  real      :: &
    cmin=-99.,cint=-99.         ,&!
    cmax,                   &! used to auto-calculate cint  
    cint_1(maxchan)=-99.   ,&! contour interval (for field 1 = number)
    cint_2(maxchan)=-99.   ,&! contour interval (for field 2 = obs)
    cint_3(maxchan)=-99.   ,&! contour interval (for field 3 = fg dep)
    cint_4(maxchan)=-99.   ,&! contour interval (for field 4 = fg dep in %)
    cint_5(maxchan)=-99.   ,&! contour interval (for field 5 = an dep)
    cint_6(maxchan)=-99.   ,&! contour interval (for field 6 = an dep in %)
    cint_7(maxchan)=-99.   ,&! contour interval (for field 7 = bcor)
    cint_8(maxchan)=-99    ,&! contour interval (for field 8 = stdv of obs)
    cint_9(maxchan)=-99    ,&! contour interval (for field 9 = stdv of fg dep)
    cint_10(maxchan)=-99   ,&! contour interval (for field 10 = stdv of fg dep in %)
    cint_11(maxchan)=-99   ,&! contour interval (for field 11 = stdv of an dep)
    cint_12(maxchan)=-99   ,&! contour interval (for field 12 = stdv of an dep in %)
    cint_13(maxchan)=-99   ,&! contour interval (for field 13 = stdv of bcor)

    cmin_1(maxchan)=-99.   ,&! minimum value for field 1 (=-99. if +/- plot)
    cmin_2(maxchan)=-99.   ,&! minimum value for field 2 (=-99. if +/- plot)
    cmin_3(maxchan)=-99.   ,&! minimum value for field 3 (=-99. if +/- plot)
    cmin_4(maxchan)=-99.   ,&! minimum value for field 4 (=-99. if +/- plot)
    cmin_5(maxchan)=-99.   ,&! minimum value for field 5 (=-99. if +/- plot)
    cmin_6(maxchan)=-99.   ,&! minimum value for field 6 (=-99. if +/- plot)
    cmin_7(maxchan)=-99.   ,&! minimum value for field 7 (=-99. if +/- plot)
    cmin_8(maxchan)=-99    ,&! minimum value for field 8
    cmin_9(maxchan)=-99    ,&! minimum value for field 9
    cmin_10(maxchan)=-99   ,&! minimum value for field 10
    cmin_11(maxchan)=-99   ,&! minimum value for field 11
    cmin_12(maxchan)=-99   ,&! minimum value for field 12
    cmin_13(maxchan)=-99   ,&! minimum value for field 13
    
    fac(maxfields)=1.        ! scaling factor for plotting

! colours (max of 22)
  character (len=20)     ::               &
           colours1(22),colours(22),colours2(22)

  character (len=80)     :: cunit=" ",cunit_h=" "

! string variables used to build titles
  character(LEN=80), allocatable :: ctitle_area(:)
  character (len=100)  :: ctitle=" ",ctitle1=" ", ctitle2=" ", ctitle3=" ",&
                          ctitle4=" ",ctext=" ",ctext_h,ctext_fov=" ",cpres
  character (LEN=80):: ctitle_part1="", ctitle_part2="", ctitle_part3="", ctitle_part4="", ctitle_part5=""
  character (len=10)   :: cdate_start, cdate_end
  character (len=1)    :: clat_south, clat_north
  character (len=20)   :: cvar

  logical, allocatable :: ltimes(:,:)                ! found times mask
  logical              :: ldata(2)                   ! indicates the presence of selected data
  logical              :: llpress=.false.            ! used in case the vertical coordinate is pressure
  logical              :: lgridshading=.false.       ! used to activate/deactivate the grid shading of magics
  logical              :: l_bias                   ,&! indicates if the field is an average values
                          l_stdv(maxfields)=.false.,&! indicate if the field is a stdv
                          l_rms(maxfields)=.false.   ! indicate if the field is an RMS
  logical              :: lmerge_orbit=.false.       ! if .T. merge statistics from the presence parts of the orbit


  namelist /input/mode,file_gr,ctitle,nsat,cgroupstat
  namelist /selection/nselect,isel_chan,isel_chan2,nflag,isel_flag,nfields,cfieldname,&
           nuser_items,cuser_items,nuser_flags,cuser_flags,pres_t,pres_b,isel_fov,fovsize,orbitmode
  namelist /dates/date_start,date_end,step
  namelist /plot/l_hov_lat,l_lev_lat,l_hov_lon,l_lev_time,anwlon,aselon,anwlat,aselat,&
           cint_1,cint_2,cint_3,cint_4,cint_5,cint_6,cint_7,cint_8,cint_9,cint_10,cint_11,cint_12,cint_13, &
           cmin_1,cmin_2,cmin_3,cmin_4,cmin_5,cmin_6,cmin_7,cmin_8,cmin_9,cmin_10,cmin_11,cmin_12,cmin_13, &
           fac,cunit,ncol,colours,plot_title,lplot_outl,autoscale,lgridshading
  
! Default colours used if no user defined colours are provided
  data colours2 /"RGB(0.45,0.64,1.)","RGB(0.47,0.80,1.)","RGB(0.49,0.95,1.)",&
                 "RGB(0.51,1.,0.92)","RGB(0.53,1.,0.8)","RGB(0.55,1.,0.68)",&
                 "RGB(0.57,1.,0.58)","RGB(0.69,1.,0.59)","RGB(0.82,1.,0.61)",&
                 "RGB(0.93,1.,0.63)","RGB(  1.,0.97,0.65)","RGB(  1.,0.89,0.67)",&
                 "RGB(1.,0.82,0.57)","RGB(1.,0.75,0.47)","RGB(0.99,0.67,0.37)",&
                 "RGB(0.98,0.58,0.27)","RGB(0.98,0.47,0.17)","RGB(0.97,0.36,0.07)",&
                 "RGB(0.91,0.26,0.03)","RGB(0.81,0.19,0.03)","RGB(0.70,0.13,0.03)",&
                 "RGB(0.6,0.08,0.03)"/

!-------------------------------------------------------------------------------
! Begin program sat_hov_plot
!------------------------------- ------------------------------------------------
 PRINT*,'BEGIN of sat_hov_plot.f90'


!-------------------------------------------------------------------------------
! Section 1: Read namelist input parameters
!-------------------------------------------------------------------------------
  read(*,input,end=10)
10 continue

  read(*,selection,end=11)
11 continue

  read(*,dates,end=12)
12 continue

  read(*,plot,end=13)
13 continue

! Convert the mode to lowercase
  mode=strlowcase(mode)

  fac(maxfields)=1.        ! temporary

  isel_fov(1)=int(isel_fov(1))*fovsize    ! construct the selected FOV

  allocate(cflag(nflag))
  csens(:)=""
  csat(:)=""
  cexpver(:)=""
  cstreams(:)=""

! number of input files
  nfile=1
  lsubstract=.false.
  if (trim(file_gr(2)) /= 'none') then
    nfile=2
    lsubstract=.true.
  endif

! Ensure consistency of names
  do jf=1, nfields
    cfieldname_in(jf)=strlowcase(cfieldname(jf))
    if (cfieldname_in(jf) == 'fg_dep_stdv') cfieldname_in(jf)='fgdep_stdv'
    if (cfieldname_in(jf) == 'an_dep_stdv') cfieldname_in(jf)='andep_stdv'
    if (cfieldname_in(jf) == 'fg_dep_rms') cfieldname_in(jf)='fgdep_rms'
    if (cfieldname_in(jf) == 'an_dep_rms') cfieldname_in(jf)='andep_rms'
    if (cfieldname_in(jf) == 'fg_dep') cfieldname_in(jf)='fgdep'
    if (cfieldname_in(jf) == 'an_dep') cfieldname_in(jf)='andep'
    if (cfieldname_in(jf) == 'fg_dep_bcor') cfieldname_in(jf)='fgdep_bcor'
    if (cfieldname_in(jf) == 'an_dep_bcor') cfieldname_in(jf)='andep_bcor'
  enddo
  cfieldname=cfieldname_in
! Index and re-order requested fields
! for each stdv field, the bias field is mandatory
! the number field is mandatory
  allocate(fields_idx(nfields))
  idx_bcor=-1
  idx_fgdep=-1
  idx_andep=-1
  idx_fgdep_bcor=-1
  idx_andep_bcor=-1
  do jf=1, nfields
   if (index(cfieldname_in(jf),'stdv') .gt. 1) then
    cdummy=cfieldname_in(jf)(1:len(trim(cfieldname_in(jf)))-5)
    l_stdv(jf)=.true.
    l_bias=.false.
    do jff=1, nfields
     if (cfieldname_in(jff) == cdummy) then
       l_bias=.true.
       fields_idx(jf)=jff
     endif
    enddo
    if (.not.l_bias) then
      nfields=nfields+1
      cfieldname_in(nfields)=cdummy
      fields_idx(jf)=nfields
    endif
   elseif (index(cfieldname_in(jf),'rms') .gt. 1) then
    cdummy=cfieldname_in(jf)(1:len(trim(cfieldname_in(jf)))-4)
    l_rms(jf)=.true.
    l_bias=.false.
    do jff=1, nfields
      if (cfieldname_in(jff) == cdummy) then
        l_bias=.true.
        fields_idx(jf)=jff
      endif
    enddo
    if (.not.l_bias) then
      nfields=nfields+1
      cfieldname_in(nfields)=cdummy
      fields_idx(jf)=nfields
    endif
   endif
  enddo
  if (.not.any(cfieldname_in=='number')) then
    nfields=nfields+1
    cfieldname_in(nfields)='number'
  endif

  ! define fields indexes for standard diagnostics that need special treatment
  ! addition of any field needed but not defined
  do jf=1, nfields
    if (cfieldname_in(jf) == 'number' ) idx_nbr=jf
    if (cfieldname_in(jf) == 'bcor' ) idx_bcor=jf
    if (cfieldname_in(jf) == 'fgdep' ) idx_fgdep=jf
    if (cfieldname_in(jf) == 'andep' ) idx_andep=jf
    if (cfieldname_in(jf) == 'fgdep_bcor' ) idx_fgdep_bcor=jf
    if (cfieldname_in(jf) == 'andep_bcor' ) idx_andep_bcor=jf
  enddo
  if (idx_fgdep_bcor .ne. -1 .and. idx_fgdep == -1 ) then
     nfields=nfields+1
     cfieldname_in(nfields)='fgdep'
     idx_fgdep=nfields
  endif
  if (idx_andep_bcor .ne. -1 .and. idx_andep == -1 ) then
     nfields=nfields+1
     cfieldname_in(nfields)='andep'
     idx_andep=nfields
  endif
  if ((idx_fgdep_bcor .ne. -1 .or. idx_andep_bcor .ne. -1) .and. idx_bcor == -1 ) then
     nfields=nfields+1
     cfieldname_in(nfields)='bcor'
     idx_bcor=nfields
  endif

  ! dates
  yy1=date_start/1000000
  mm1=(date_start - yy1*1000000)/10000
  dd1=(date_start - yy1*1000000 - mm1*10000)/100
  hh1=date_start - yy1*1000000 - mm1*10000 - dd1*100
  yy2=date_end/1000000
  mm2=(date_end - yy2*1000000)/10000
  dd2=(date_end - yy2*1000000 - mm2*10000)/100
  hh2=date_end - yy2*1000000 - mm2*10000 - dd2*100
  call hourdiff(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dtime,iret)
  if (iret /= 0) then
     print *,'ERROR in HOURDIFF, date1/2 :',yy1,mm1,dd1,hh1,yy2,mm2,dd2,hh2
     call exit(1)
  endif
  ndates=dtime/step + 1
  print *,'Plot time series from/to ',date_start,' ',date_end, &
            ' with ',ndates,' time steps'

  if (mod(step,2)==0) then
    itime_shift=int(step/2.)
  else
    itime_shift=0
  endif

  if (.not.allocated(times)) allocate(times(ndates))
  do it=1, ndates
      call HOURINCR(yy1, mm1, dd1, hh1, (it-1)*step,&
      yy2, mm2, dd2, hh2, iret)
      times(it)=yy2*1000000+mm2*10000+dd2*100+hh2
  enddo

  if (.not.allocated(ltimes)) allocate(ltimes(nfile,ndates))
  ltimes(:,:)=.false.
  ldata(:)=.false.
  date_ed=0

!-------------------------------------------------------------------------------
! Section 2: Read the data from the grib files
!-------------------------------------------------------------------------------
  allocate(ctitle_area(1))
  allocate(times_in(nfile,ndates))
  allocate(isats(nsat))

! loop over input grib files
  do ig=1, nfile

    index_file=trim(file_gr(ig))//".idx"   ! construct idx file from input grib file

    call grib_index_read(grib_idx,index_file)

    ! Read dimensions and values of indexed grib variables
    ! if the variable has the dimension 1, it's not present in the index. In that case, set the size to 1

    ! dates
    call grib_index_get_size(grib_idx,'dataDate',idates_size,iret)
    if (iret == 0 ) allocate(idates(idates_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'dataDate',idates)
    if (iret /= 0 ) idates_size=1

    ! diagnostics
    call grib_index_get_size(grib_idx,'observationDiagnostic',iparams_size,iret)
    if (iret == 0 ) allocate(iparams(iparams_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'observationDiagnostic',iparams)
    if (iret /= 0 ) iparams_size=1

    ! data selection
    call grib_index_get_size(grib_idx,'dataSelection',iflags_size,iret)
    if (iret == 0 ) allocate(iflags(iflags_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'dataSelection',iflags)
    if (iret /= 0 ) iflags_size=1

    ! surfaces
    call grib_index_get_size(grib_idx,'mask',isurfaces_size,iret)
    if (iret == 0 ) allocate(isurfaces(isurfaces_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'mask',isurfaces)
    if (iret /= 0 ) isurfaces_size=1

    ! phases (Asce/Desce orbits & setting/rising occultations)
    ! if the phases are present and the "full orbit"/"all ocultations" are requested set lmerge_orbit to true
    call grib_index_get_size(grib_idx,'phase',iphases_size,iret)
    if (iret == 0 ) allocate(iphases(iphases_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'phase',iphases)
    if ( iphases_size /= 0 ) then
       if (iphases(1) /= 0 .and. orbitmode == 0 ) lmerge_orbit=.true.
    endif
    if (iret /= 0 ) iphases_size=1

    ! Levels/channels. Set llpress to true if the pressure is the vertical coordinate
    call grib_index_get_size(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1_size,iret)
    if (iret == 0 ) allocate(ilevels1(ilevels1_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1)
    if (iret /= 0 ) ilevels1_size=1

    ! in case of pressure as level coordinate, read the second coordinate
    call grib_index_get_size(grib_idx,'scaledValueOfSecondFixedSurface',ilevels2_size,iret)
    if (iret == 0 ) allocate(ilevels2(ilevels2_size))
    if (iret == 0 ) call grib_index_get(grib_idx,'scaledValueOfSecondFixedSurface',ilevels2)
    if ( ilevels2_size /= 0 .and. iret == 0 ) llpress=.true.
    if (iret /= 0 ) ilevels2_size=1

    ! Loop over indexes, select the requested onces and read the data
    count_t(ig)=1
    ictime=1
    lct=.false.
    isats(:)=-1
    nsats=1

    ! loop over levels (select the requested level/channel)
    loopdim1: do idim1=1, ilevels1_size
     if ( ilevels1_size .gt. 1 ) then
      if (llpress) then
       level_found=.false.
       loopil1:do il1=1, nselect 
         if (ilevels1(idim1)==pres_t(il1)) then
           call grib_index_select(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1(idim1))
           loopil2:do il2=1, ilevels2_size 
            if (ilevels2(il2)== pres_b(il1)) then
             call grib_index_select (grib_idx,'scaledValueOfSecondFixedSurface',ilevels2(il2))
             level_found=.true.
             exit loopil2
            endif
           enddo loopil2
           exit loopil1
         endif
       enddo loopil1
       if (.not.level_found) cycle loopdim1
      else
       if (ig == 1 .and. any(ilevels1(idim1)== isel_chan)) then
         call grib_index_select(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1(idim1))
       elseif (any(ilevels1(idim1)== isel_chan2)) then
         call grib_index_select(grib_idx,'scaledValueOfFirstFixedSurface',ilevels1(idim1))
       else
         cycle loopdim1
       endif
      endif
     endif
     ! Loop over surfaces and select the requested surface
     loopdim2: do idim2=1, isurfaces_size
      if ( isurfaces_size .gt. 1 ) then
       if (any(isurfaces==4)) then
         if ( isurfaces(idim2) == 4 ) then
           call grib_index_select(grib_idx,'mask',isurfaces(idim2))
         else
           cycle loopdim2
         endif
       else
         call grib_index_select(grib_idx,'mask',isurfaces(idim2))
       endif
      endif
      ! Loop over phases and select the requested one
      loopdim3: do idim3=1, iphases_size
       if ( iphases_size .gt. 1 ) then
        if (lmerge_orbit .or. orbitmode == 0 .or. iphases(idim3) == orbitmode) then
          call grib_index_select(grib_idx,'phase',iphases(idim3))
        else
          cycle loopdim3
        endif
       endif
       ! Loop over flags and selected the requested onces
       loopdim4: do idim4=1, iflags_size
       if ( iflags_size .gt. 1 ) then
        if (any(iflags(idim4)==isel_flag)) then
          call grib_index_select(grib_idx,'dataSelection',iflags(idim4))
        else
          cycle loopdim4
        endif
       endif
       ! Loop over diagnostics and retain the requested onces
       loopdim5: do idim5=1, iparams_size
         if ( iparams_size .gt. 1 ) then
           if ( (iparams(idim5)==2 .or. iparams(idim5)==3) .and. index(mode,'gpsro') .ge. 1 .and. lplot_normalized) then
            cycle loopdim5
           else
            call grib_index_select(grib_idx,'observationDiagnostic',iparams(idim5))
           endif
         endif
         ! loop over dates
         loopdim6: do idim6=1, idates_size
           if ( idates_size .gt. 1 ) then
             iyymmddhh=idates(idim6)*100
             if ( iyymmddhh .ge. date_start .and. iyymmddhh .le. date_end ) then
               call grib_index_select(grib_idx,'dataDate',idates(idim6))
             else
               cycle loopdim6
             endif
           endif

           ! loop over selected messages and read the data
           call grib_new_from_index(grib_idx,igrib, iret)

             loopidx: do while (iret /= GRIB_END_OF_INDEX)
          
              call grib_get(igrib,'dataTime',itime)
              call grib_get(igrib,'dataDate',idate)
              iyymmddhh=(idate*100)+itime/100

              yy2=iyymmddhh/1000000
              mm2=(iyymmddhh - yy2*1000000)/10000
              dd2=(iyymmddhh - yy2*1000000 - mm2*10000)/100
              hh2=iyymmddhh - yy2*1000000 - mm2*10000 - dd2*100
              call HOURINCR(yy2, mm2, dd2, hh2, itime_shift,&
              yy2, mm2, dd2, hh2, iret)
              iyymmddhh=yy2*1000000+mm2*10000+dd2*100+hh2


              ! get the index of the flag  (wihin isel_flags)
              call grib_get(igrib,'dataSelection',iflag_gr)
              do iflag=1, nflag
                if (iflag_gr == isel_flag(iflag)) if=iflag
              enddo
   
              if ( iyymmddhh .gt. date_end ) exit loopidx
              if ( iyymmddhh .ge. date_start .and. iyymmddhh .le. date_end .and. if .ne. 9999 ) then
              if ( count_t(ig) == 1 ) then
                times_in(ig,count_t(ig))=iyymmddhh
                count_t(ig)=count_t(ig)+1
              else
                lct=.false.
                looptime1: do i=1, count_t(ig)
                 if ( iyymmddhh == times_in(ig,i) ) then
                    ictime=i
                    lct=.true.
                    exit looptime1
                 endif
                enddo looptime1
                if (.not.lct) then
                  times_in(ig,count_t(ig))=iyymmddhh
                  ictime=count_t(ig)
                  count_t(ig)=count_t(ig)+1
               endif
              endif
              date_ed=max(date_ed,iyymmddhh)
  
              call hourdiff(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dtime,iret)
              looptime2: do it=1, ndates
               if ( it == (dtime/step +1) ) then
                  ltimes(ig,it)=.true.
                  ldata(ig)=.true.
                  exit looptime2
               endif
              enddo looptime2
   
              if (trim(csat(ig)) == '')  call grib_get_string(igrib,'platform',csat(ig))
              if (trim(csens(ig)) == '' .or. nsat .gt. 1)  then
               call grib_get_string(igrib,'instrument',csens(ig))
               call grib_get(igrib,'instrument',sensor)
               call grib_get(igrib,'platform',satellite)
               if (sensor == 2002) csens(ig)="SCAT"     ! temporary till the update of the grib def
               if (sensor == 2004) csens(ig)="ASCAT"    ! temporary till the update of the grib def
               if (sensor == 2281) csens(ig)=""         ! temporary till the update of the grib def
               if (sensor == 18) csens(ig)=""           ! temporary till the update of the grib def
               if (sensor == 40) csens(ig)="MWTS"       ! temporary till the update of the grib def
               if (sensor == 41) csens(ig)="MWHS"       ! temporary till the update of the grib def
               if (sensor == 30) csens(ig)="WINDSAT"    ! temporary till the update of the grib def
               if (trim(mode)== 'windspeed' .and. sensor == 2002 &
                .and. satellite .gt. 2) csens(ig)="VIS" ! temporary till the update of the grib def
               if (satellite == 520) csat(ig)="FY-3A"   ! temporary till the update of the grib def
               if (satellite == 514) csat(ig)="FY-2D"   ! temporary till the update of the grib def
               if (satellite == 515) csat(ig)="FY-2E"   ! temporary till the update of the grib def
               if (satellite == 722) csat(ig)="GRACE-A" ! temporary till the update of the grib def
               if (satellite == 283) csat(ig)="CORIOLIS"! temporary till the update of the grib def
               if (satellite == 786) csat(ig)="C-NOFS"! temporary till the update of the grib def
               if (satellite == 820) csat(ig)="SAC-C"! temporary till the update of the grib def
               if (satellite == 42) csat(ig)="TERRA-SAR-X"! temporary till the update of the grib def
               if (sensor == 103) csens(ig)=""    ! temporary till the update of the grib def
               if (sensor == satellite) csens(ig)=""
               isat=-1
               if ( nsats == 1) then
                 isats(nsats)=satellite
                 isat=nsats
                 nsats=nsats+1
               else
                 do ii=1, nsats-1
                   if (isats(ii)==satellite) isat=ii
                 enddo
              if (isat == -1) then
                   isats(nsats)=satellite
                   isat=nsats
                   nsats=nsats+1
                 endif
               endif 
               if (sensor == 16) MODE='iasi'
               if (sensor == 11) MODE='airs'
              endif
              if (trim(cexpver(ig)) == '') call grib_get_string(igrib,'experimentVersionNumber', cexpver(ig))

              call grib_get(igrib,'observationDiagnostic',ivar)
              call grib_get_string(igrib,'observationDiagnostic',cvar)

              call grib_get(igrib,'scaledValueOfFirstFixedSurface',ichan_gr)
              call grib_get(igrib,'scaledValueOfSecondFixedSurface',ichan2_gr)
              if (ilevels1_size == 1 .and. ichan2_gr /= -1) llpress=.true.

              call grib_get(igrib,'scanPosition',iscan)
              call grib_get(igrib,'phase',iphase_gr)

  
              cselect=""
              call grib_get_string(igrib,'dataSelection',cselect)

              if ( cstreams(ig) == '' ) then
               call grib_get_string(igrib,'dataStream',cstreams(ig))
               call grib_get(igrib,'dataStream',streams(ig))
               cstreams(ig)='('//trim(cstreams(ig))//')'
               if (streams(ig) == 0) cstreams(ig)=' (Global)'
               if (streams(ig) == 255) cstreams(ig)=''
               if (trim(mode) == 'windspeed' .and. streams(ig) == 1) cstreams(ig)=' (DB)'
              endif
  
               ! Read the meteadata for the first time step
              if (.not.allocated(array_data)) then
               call grib_get(igrib,'latitudeOfFirstGridPointInDegrees',zgrnorth)
               call grib_get(igrib,'longitudeOfFirstGridPointInDegrees',zgrwest)
               call grib_get(igrib,'latitudeOfLastGridPointInDegrees',zgrsouth)
               call grib_get(igrib,'longitudeOfLastGridPointInDegrees',zgreast)
               call grib_get(igrib,'iDirectionIncrementInDegrees',zglon)
               call grib_get(igrib,'jDirectionIncrementInDegrees',zglat)
               call grib_get(igrib,'numberOfPointsAlongAParallel',nrlon)
               call grib_get(igrib,'numberOfPointsAlongAMeridian',nrlat)
               call grib_get(igrib,'numberOfDataPoints',nbrpts)
               call grib_get(igrib,'timeIncrement',step_gr)
               call grib_get(igrib,'phase',iphase_gr)
        
               if (index(mode,'gpsro') .ge. 1) lmerge_orbit=.false.
               if (step_gr == 999)  ldata(ig)=.false.  ! in case the input is a dummy grib file

               allocate(array_data(nfile,nsat,nfields,nselect,nflag,nbrpts,ndates))
               if (lmerge_orbit) allocate(array2_data(nfile,nsat,nfields,nselect,nflag,nbrpts,ndates))
               array_data=miss_val
               if (lmerge_orbit) array2_data=miss_val
  
               call grib_get(igrib,'dataStream',streams(ig))

               if (step /= step_gr) write(*,*) "The requested time step is different than the GRIB time step!", step, step_gr

               ! extract unit if not provided
               if (trim(cunit) == '[ ]') then
                 call grib_get_string(igrib,'parameterUnits',cunit)
                 cunit='['//trim(cunit)//']'
                 if ( index(MODE,'gpsro') .ge. 1 ) cunit=""
                 if ( index(MODE,'speed') .ge. 1 ) cunit="[m/s]"
                 if ( index(MODE,'tb') .ge. 1 ) cunit="[k]"
                 if ( index(MODE,'o3') .ge. 1 ) cunit="[DU]"
               endif
              endif

              do ichan=1, nselect
                if (llpress) then
                  if ( (ichan_gr == pres_t(ichan)) .and. (ichan2_gr == pres_b(ichan)) ) ich=ichan
                else
                  if (ig == 1) then
                     if (ichan_gr == isel_chan(ichan)) ich=ichan
                  else
                     if (ichan_gr == isel_chan2(ichan)) ich=ichan
                  endif
                endif
              enddo

              ifov=9999
              if ( isel_fov(1) == 0) then
                ifov=1
              elseif ( iscan == isel_fov(1)) then
                ifov=iscan
              endif

              iphase=9999
              if (lmerge_orbit) then
                iphase=iphase_gr
              elseif (orbitmode == 0 ) then
                iphase=1
              elseif (iphase_gr == orbitmode ) then
                iphase=iphase_gr
              endif

              if ( ifov /= 9999 .and. iphase /= 9999 ) then
               cflag(if)=trim(cselect)
               if (iflag_gr .ge. 200) then
                cflag(if)=cuser_flags(if)
               endif
               do jf=1, nfields
                 cdummy='norm_'//cfieldname_in(jf)
                 if (trim(cvar) == trim(cdummy) .and. .not.lnorm) lnorm=.true.
                 if ( (cfieldname_in(jf) == 'number') .and. (ivar == 199 .or. ivar == 198) ) then
                  if (lmerge_orbit .and. iphase == 2) then
                    call grib_get(igrib,'values',array2_data(ig,isat,idx_nbr,ich,if,:,ictime))
                  else
                    call grib_get(igrib,'values',array_data(ig,isat,idx_nbr,ich,if,:,ictime))
                  endif
                elseif (trim(cvar) ==  cfieldname(jf) .or. trim(cvar) == trim(cdummy)) then
                  if (lmerge_orbit .and. iphase == 2) then
                   call grib_get(igrib,'values',array2_data(ig,isat,jf,ich,if,:,ictime))
                  else
                   call grib_get(igrib,'values',array_data(ig,isat,jf,ich,if,:,ictime))
                  endif
                  write(cdummy,'(I3)') ivar
                elseif ((l_stdv(jf) .or. l_rms(jf)) .and. mod(ivar,2) == 1 ) then
                  write(cdummy,'(I3)') ivar
                  write(cdummy2,'(I3)') ivar-1
                  cdummy2=trim(cdummy2)//"_stdv"
                  if (trim(ADJUSTL(cdummy)) == trim(cvar) .and. trim(ADJUSTL(cdummy2)) == cfieldname(jf)) then
                   if (lmerge_orbit .and. iphase == 2) then
                     call grib_get(igrib,'values',array2_data(ig,isat,jf,ich,if,:,ictime))
                   else
                     call grib_get(igrib,'values',array_data(ig,isat,jf,ich,if,:,ictime))
                   endif
                  endif
                endif
               enddo
              endif
            endif
            call grib_release(igrib)
            call grib_new_from_index(grib_idx,igrib, iret)

          end do loopidx
         enddo loopdim6
        enddo loopdim5
       enddo loopdim4
      enddo loopdim3
     enddo loopdim2
    enddo loopdim1




    call grib_index_release(grib_idx)

    count_t(ig)=count_t(ig)-1
    nsats=nsats-1

    if ( .not.ldata(1) ) then
      write (*,*)  "There are no data for the requested period"
      zgrnorth=88.75
      zgrsouth=-88.75
      zgrwest=60.00
      zgreast=300.00
      zglon=120.00
      zglat=2. 
      nrlon=3
      nrlat=72
      nbrpts=216
      cflag="No Data found"
    endif

    ! define latitudes
    allocate(lat(nrlat))
    lat(:)=0.
    do ilat=1,nrlat
      lat(ilat)=zgrnorth-(ilat-1.5)*(zglat)
    enddo
    ! define longitudes in case of l_hov_lon
    if (l_hov_lon) then
     allocate(lon(nrlon))
     lon(:)=0.
     do ilon=1,nrlon
       lon(ilon)=-180.+zgrwest+(ilon-1)*(zglon)
     enddo
    endif


    ! sort the data according to the time (normally the data are time sorted in the input grib files)
    if (ldata(1)) then
     allocate(array_temp(nsat,nfields,nselect,nflag,nbrpts))
     do it=1, count_t(ig)
      time_min=times_in(ig,it)
      do i=it+1, count_t(ig)
       if (times_in(ig,i) < time_min)  then
         time_min=times_in(ig,i)
         times_in(ig,i)=times_in(ig,it)
         times_in(ig,it)=time_min

         array_temp(:,:,:,:,:)=array_data(ig,:,:,:,:,:,it)
         array_data(ig,:,:,:,:,:,it)=array_data(ig,:,:,:,:,:,i)
         array_data(ig,:,:,:,:,:,i)=array_temp(:,:,:,:,:)

         if (lmerge_orbit) then
          array_temp(:,:,:,:,:)=array2_data(ig,:,:,:,:,:,it)
          array2_data(ig,:,:,:,:,:,it)=array2_data(ig,:,:,:,:,:,i)
          array2_data(ig,:,:,:,:,:,i)=array_temp(:,:,:,:,:)
         endif
        endif
       enddo
     enddo
    endif
  enddo

  if (l_lev_lat) date_end=date_ed


! allocate the working arrays
  if (l_hov_lon) then
    allocate(zarr(nrlon,2))
    allocate(zarr2(nrlon,2))
    allocate(znum(nrlon,2))
    allocate(ndata(nflag,ndates,nrlon))
    allocate(ndata2(nflag,ndates,nrlon))
    allocate(array(nselect,nflag,nfields,nrlon,ndates))
    allocate(array2(nselect,nflag,nfields,nrlon,ndates))
    nrvals=nrlon
    l_hov_lat=.false.
    l_lev_lat=.false.
    l_lev_time=.false.
  elseif (l_lev_lat) then
    allocate(zarr(nrlat,2))
    allocate(zarr2(nrlat,2))
    allocate(znum(nrlat,2))
    allocate(ndata(nflag,nselect,nrlat))
    allocate(ndata2(nflag,nselect,nrlat))
    allocate(array(nselect,nflag,nfields,nrlat, 1))
    allocate(array2(nselect,nflag,nfields,nrlat, 1))
    nrvals=nrlat
    l_hov_lon=.false.
    l_lev_time=.false.
    l_hov_lat=.false.
  elseif (l_hov_lat) then
    allocate(zarr(nrlat,2))
    allocate(zarr2(nrlat,2))
    allocate(znum(nrlat,2))
    allocate(ndata(nflag,nrlat,ndates))
    allocate(ndata2(nflag,nrlat,ndates))
    allocate(array(nselect,nflag,nfields,nrlat, ndates))
    allocate(array2(nselect,nflag,nfields,nrlat, ndates))
    nrvals=nrlat
    l_hov_lon=.false.
    l_lev_time=.false.
    l_lev_lat=.false.
  else
    allocate(zarr(nrlat,2))
    allocate(zarr2(nrlat,2))
    allocate(znum(nrlat,2))
    allocate(ndata(nflag,nselect,ndates))
    allocate(ndata2(nflag,nselect,ndates))
    allocate(array(nselect,nflag,nfields,nrlat, ndates))
    allocate(array2(nselect,nflag,nfields,nrlat, ndates))
    nrvals=nrlat
  endif
  ndata=0.
  ndata2=0.

! compute any derived fields (e.g bias corrected fields)
  array(:,:,:,:,:)=0.
  if (idx_fgdep_bcor .ne. -1 ) then
   array_data(:,:,idx_fgdep_bcor,:,:,:,:)=array_data(:,:,idx_fgdep,:,:,:,:)
   where (array_data(:,:,idx_fgdep,:,:,:,:) /= miss_val .and. &
    array_data(:,:,idx_bcor,:,:,:,:) /=miss_val) &
    array_data(:,:,idx_fgdep,:,:,:,:)=array_data(:,:,idx_fgdep,:,:,:,:)+array_data(:,:,idx_bcor,:,:,:,:)
   if (lmerge_orbit) then
    array2_data(:,:,idx_fgdep_bcor,:,:,:,:)=array2_data(:,:,idx_fgdep,:,:,:,:)
    where (array2_data(:,:,idx_fgdep,:,:,:,:) /= miss_val .and. &
      array2_data(:,:,idx_bcor,:,:,:,:) /=miss_val) &
      array2_data(:,:,idx_fgdep,:,:,:,:)=array2_data(:,:,idx_fgdep,:,:,:,:)+array2_data(:,:,idx_bcor,:,:,:,:)
   endif
  endif
  if (idx_andep_bcor .ne. -1 ) then
   array_data(:,:,idx_andep_bcor,:,:,:,:)=array_data(:,:,idx_andep,:,:,:,:)
   where (array_data(:,:,idx_andep,:,:,:,:) /= miss_val .and. &
    array_data(:,:,idx_bcor,:,:,:,:) /=miss_val) &
    array_data(:,:,idx_andep,:,:,:,:)=array_data(:,:,idx_andep,:,:,:,:)+array_data(:,:,idx_bcor,:,:,:,:)
   if (lmerge_orbit) then
    array2_data(:,:,idx_andep_bcor,:,:,:,:)=array2_data(:,:,idx_andep,:,:,:,:)
    where (array2_data(:,:,idx_andep,:,:,:,:) /= miss_val .and. &
     array2_data(:,:,idx_bcor,:,:,:,:) /=miss_val) &
     array2_data(:,:,idx_andep,:,:,:,:)=array2_data(:,:,idx_andep,:,:,:,:)+array2_data(:,:,idx_bcor,:,:,:,:)
   endif
  endif

! Setting to take into account the grouping of statistics (if requested)
  if (trim(cgroupstat) == 'yes' .and. nselect .gt. 1 .and. (l_hov_lat .or. l_hov_lon)) then
    nchannels=1
  else
    nchannels=nselect
  endif

  ! factoring
  do jf=1,nfields
   where ( array_data(:,:,jf,:,:,:,:) /= miss_val ) &
     array_data(:,:,jf,:,:,:,:)=array_data(:,:,jf,:,:,:,:)*fac(jf)
   if (lmerge_orbit) then
     where ( array2_data(:,:,jf,:,:,:,:) /= miss_val ) &
      array2_data(:,:,jf,:,:,:,:)=array2_data(:,:,jf,:,:,:,:)*fac(jf)
   endif
  enddo


  CALL POPEN

! Define the latitude band for the plotting
! for airs and iasi we produce by default 6 areas 
  narea=1
  IF (.not.l_hov_lat .and. (trim(MODE) == 'iasi' .OR. trim(MODE) == 'airs')) THEN
    narea=6
  ENDIF

  do iarea=1, narea    ! Loop over areas
   IF (l_lev_time .and. (trim(MODE) == 'iasi' .OR. trim(MODE) == 'airs')) THEN
     select case (iarea)
      case (1)
       anwlat=90.
       aselat=-90. 
      case (2)
       anwlat=90.
       aselat=70. 
      case (3)
       anwlat=70.
       aselat=20. 
      case (4)
       anwlat=20.
       aselat=-20. 
      case (5)
       anwlat=-20.
       aselat=-70. 
      case (6)
       anwlat=-70.
       aselat=-90. 
     end select
   ENDIF 

   ilat_north=floor((zgrnorth+(zglat/2)-anwlat)/zglat)+1
   ilat_south=floor((zgrnorth+(zglat/2)-aselat)/zglat)

   ! re-compute statistics according the plotting mode and data selection
   ! loop of fields
   do jf=1,nfields
    ! loop over channels
    do i=1,nchannels
     ! loop over flags
     do iflag=1,nflag
      ! Case of leveles against latitudes
      if (l_lev_lat) then
        do ilat=1, nrlat
          znum(:,:)=0.
          zarr(:,:)=0.
          zarr2(:,:)=0.
          ilats=ilat
          ictime=1
          do it=1, ndates
            lct=ltimes(1,it) 
            ! lsubstract requires the presence of data for each time step
            if (lsubstract) lct=(ltimes(1,it) .and. ltimes(2,it))
            if (lct) then
             do isat=1, nsat
              do ilon=1,  nrlon
                ip=(ilat-1)*nrlon+ilon
                ZN1=array_data(1,isat,idx_nbr,i,iflag,ip,ictime) ! ZN1 holds the data counts. 
                Z11=array_data(1,isat,jf,i,iflag,ip,ictime)      ! Z11 holds the statistics
                                                                 ! for rms or stdv of a field Z12 contains stats for the fields itself
                                                                 ! in case of lsubstrat ZN2 and Z21 are needed
                if (l_stdv(jf) .or. l_rms(jf)) Z12= array_data(1,isat,fields_idx(jf),i,iflag,ip,ictime)
                if (lsubstract) ZN2=array_data(2,isat,idx_nbr,i,iflag,ip,ictime)
                if (lsubstract) Z21= array_data(2,isat,jf,i,iflag,ip,ictime)
                if (lsubstract .and. (l_stdv(jf) .or. l_rms(jf))) &
                      Z22= array_data(2,isat,fields_idx(jf),i,iflag,ip,ictime)
                ! in case of lmerge_orbit, the same variables as above should be defined
                if (lmerge_orbit) then
                  ZN1_2=array2_data(1,isat,idx_nbr,i,iflag,ip,ictime)
                  Z11_2=array2_data(1,isat,jf,i,iflag,ip,ictime)
                  if (l_stdv(jf) .or. l_rms(jf)) Z12_2= array2_data(1,isat,fields_idx(jf),i,iflag,ip,ictime)
                  if (lsubstract) ZN2_2=array2_data(2,isat,idx_nbr,i,iflag,ip,ictime)
                  if (lsubstract) Z21_2= array2_data(2,isat,jf,i,iflag,ip,ictime)
                  if (lsubstract .and. (l_stdv(jf) .or. l_rms(jf))) &
                      Z22_2= array2_data(2,isat,fields_idx(jf),i,iflag,ip,ictime)
                endif
                ! for missing grid points set values to zero
                if (Z11 == miss_val) ZN1=0.
                if (Z11_2 == miss_val) ZN1_2=0.
                if (Z21 == miss_val) ZN2=0.
                if (Z21_2 == miss_val) ZN2_2=0.
                if (lsubstract) then
                 if ( ZN1/=0. .and. ZN1/=miss_val .and. ZN2/=0. .and. ZN2/=miss_val) then 
                  if ( jf == idx_nbr ) then
                    znum(ilats,1)=znum(ilats,1)+ZN1+ZN1_2
                    znum(ilats,2)=znum(ilats,2)+ZN2+ZN2_2
                    zarr(ilats,1)=zarr(ilats,1)+ZN1+ZN1_2
                    zarr(ilats,2)=zarr(ilats,2)+ZN2+ZN2_2
                  elseif (l_stdv(jf) .or. l_rms(jf)) then
                    if (Z11/=miss_val .and. Z12/=miss_val .and. Z21/=miss_val .and. Z22/=miss_val) then
                      znum(ilats,1)=znum(ilats,1)+ZN1+ZN1_2
                      znum(ilats,2)=znum(ilats,2)+ZN2+ZN2_2
                      zarr(ilats,1)=zarr(ilats,1)+ZN1*(Z11**2+Z12**2)+(ZN1_2*(Z11_2**2+Z12_2**2))
                      zarr(ilats,2)=zarr(ilats,2)+ZN2*(Z21**2+Z22**2)+(ZN2_2*(Z21_2**2+Z22_2**2))
                      zarr2(ilats,1)=zarr2(ilats,1)+Z12*ZN1+Z12_2*ZN1_2
                      zarr2(ilats,2)=zarr2(ilats,2)+Z22*ZN2+Z22_2*ZN2_2
                    endif
                  else
                    if ( Z11 /= miss_val .and. Z21 /= miss_val ) then
                      znum(ilats,1)=znum(ilats,1)+ZN1+ZN1_2
                      znum(ilats,2)=znum(ilats,2)+ZN2+ZN2_2
                      zarr(ilats,1)=zarr(ilats,1)+Z11*ZN1+Z11_2*ZN1_2
                      zarr(ilats,2)=zarr(ilats,2)+Z21*ZN2+Z21_2*ZN2_2
                    endif
                  endif
                 endif
                else
                 if (ZN1/=0. .and. ZN1/=miss_val ) then
                  if ( jf == idx_nbr ) then
                    znum(ilats,1)=znum(ilats,1)+ZN1+ZN1_2
                    zarr(ilats,1)=zarr(ilats,1)+ZN1+ZN1_2
                  elseif (l_stdv(jf) .or. l_rms(jf)) then
                    if ( Z11 /= miss_val .and. Z12 /= miss_val ) then
                      znum(ilats,1)=znum(ilats,1)+ZN1+ZN1_2
                      zarr(ilats,1)=zarr(ilats,1)+ZN1*(Z11**2+Z12**2)+(ZN1_2*(Z11_2**2+Z12_2**2))
                      zarr2(ilats,1)=zarr2(ilats,1)+Z12*ZN1+Z12_2*ZN1_2
                    endif
                  else
                    if ( Z11 /= miss_val ) then
                      znum(ilats,1)=znum(ilats,1)+ZN1+ZN1_2
                      zarr(ilats,1)=zarr(ilats,1)+Z11*ZN1+Z11_2*ZN1_2
                    endif
                  endif
                 endif
                endif
              enddo
             enddo
             ictime=ictime+1
            endif
           enddo
           ! Normalize statistics
           if (lsubstract) then
            if (znum(ilats,1) /= 0. .and. znum(ilats,2) /= 0.)  then
              ndata(iflag,i,ilats)=znum(ilats,1)-znum(ilats,2)
              if (jf == idx_nbr) array(i,iflag,jf,ilats,1)=znum(ilats,1)-znum(ilats,2)
              if (.not.l_stdv(jf) .and. .not.l_rms(jf)) then
                zarr(ilats,1)=zarr(ilats,1)/znum(ilats,1)
                zarr(ilats,2)=zarr(ilats,2)/znum(ilats,2)
                array(i,iflag,jf,ilats,1)=zarr(ilats,1)-zarr(ilats,2)
              elseif (l_stdv(jf)) then
                zarr2(ilats,1)=zarr2(ilats,1)/znum(ilats,1)
                zarr2(ilats,2)=zarr2(ilats,2)/znum(ilats,2)
                zarr(ilats,1)=(zarr(ilats,1)/znum(ilats,1)-zarr2(ilats,1)**2) 
                zarr(ilats,1)=sqrt(max(0.,zarr(ilats,1)))
                zarr(ilats,2)=(zarr(ilats,2)/znum(ilats,2)-zarr2(ilats,2)**2) 
                zarr(ilats,2)=sqrt(max(0.,zarr(ilats,2)))
                array(i,iflag,jf,ilats,1)=zarr(ilats,1)-zarr(ilats,2)
              elseif (l_rms(jf)) then
                zarr(ilats,1)=zarr(ilats,1)/znum(ilats,1)
                zarr(ilats,1)=sqrt(max(0.,zarr(ilats,1)))
                zarr(ilats,2)=zarr(ilats,2)/znum(ilats,2)
                zarr(ilats,2)=sqrt(max(0.,zarr(ilats,2)))
                array(i,iflag,jf,ilats,1)=zarr(ilats,1)-zarr(ilats,2) 
              endif
            else
              array(i,iflag,jf,ilats,1)=default
            endif
           else
            if (znum(ilats,1) /= 0)  then
              ndata(iflag,i,ilats)=znum(ilats,1)
              if (jf == idx_nbr) then
               array(i,iflag,jf,ilats,1)=znum(ilats,1)
              elseif (.not.l_stdv(jf) .and. .not.l_rms(jf)) then
               array(i,iflag,jf,ilats,1)=zarr(ilats,1)/znum(ilats,1)
              elseif (l_stdv(jf)) then
               zarr2(ilats,1)=zarr2(ilats,1)/znum(ilats,1)
               zarr(ilats,1)=(zarr(ilats,1)/znum(ilats,1)-zarr2(ilats,1)**2) 
               zarr(ilats,1)=sqrt(max(0.,zarr(ilats,1)))
               array(i,iflag,jf,ilats,1)=zarr(ilats,1)
              elseif (l_rms(jf)) then
               zarr(ilats,1)=zarr(ilats,1)/znum(ilats,1)
               zarr(ilats,1)=sqrt(max(0.,zarr(ilats,1)))
               array(i,iflag,jf,ilats,1)=zarr(ilats,1) 
              endif
            else
              array(i,iflag,jf,ilats,1)=default
            endif
           endif
          enddo
        ! now treat l_hov_lat, l_hov_lon and l_lev_time
      else
        ictime=1
        do it=1, ndates
         lct=ltimes(1,it) 
         ! lsubstract requires the presence of data for each time step
         if (lsubstract) lct=(ltimes(1,it) .and. ltimes(2,it))
         if (lct) then
          znum(:,:)=0.
          zarr(:,:)=0.
          zarr2(:,:)=0.
          do ilat=1, nrlat
           ilats=ilat                   ! for l_hov_lat gather stats per latitude bands
           if ( ilat .lt. ilat_north .or. ilat .gt. ilat_south) cycle
           if (l_lev_time) ilats=1      ! average over selected latitude bands 
           do ilon=1,  nrlon
             if (l_hov_lon) ilats=ilon  ! for l_hov_lon average stats for each longitude
             ip=(ilat-1)*nrlon+ilon
             ! loop over satellites
             do isat=1, nsat
                ! see above for statistics grouping
                do ich=1, nselect-nchannels+1
                  if ( nchannels == nselect ) then
                     ichan1=i
                  else
                     ichan1=ich
                  endif
                  ZN1=array_data(1,isat,idx_nbr,ichan1,iflag,ip,ictime)! ZN1 holds the data counts.
                  Z11=array_data(1,isat,jf,ichan1,iflag,ip,ictime)     ! Z11 holds data statistics
                                                                       ! for rms or stdv of a field Z12 contains 
                                                                       ! stats for the fields itself
                                                                       ! in case of lsubstrat ZN2 and Z21 are needed
                  ! in case of lmerge_orbit, the same variables as above should be defined
                  if (l_stdv(jf) .or. l_rms(jf)) Z12=array_data(1,isat,fields_idx(jf),ichan1,iflag,ip,ictime)
                  if (lsubstract) ZN2=array_data(2,isat,idx_nbr,ichan1,iflag,ip,ictime)
                  if (lsubstract) Z21=array_data(2,isat,jf,ichan1,iflag,ip,ictime)
                  if (lsubstract .and. (l_stdv(jf) .or. l_rms(jf))) &
                         &  Z22=array_data(2,isat,fields_idx(jf),ichan1,iflag,ip,ictime)
                  if (lmerge_orbit) then
                    ZN1_2=array2_data(1,isat,idx_nbr,ichan1,iflag,ip,ictime)
                    Z11_2=array2_data(1,isat,jf,ichan1,iflag,ip,ictime)
                    if (l_stdv(jf) .or. l_rms(jf)) Z12_2=array2_data(1,isat,fields_idx(jf),ichan1,iflag,ip,ictime)
                    if (lsubstract) ZN2_2=array2_data(2,isat,idx_nbr,ichan1,iflag,ip,ictime)
                    if (lsubstract) Z21_2=array2_data(2,isat,jf,ichan1,iflag,ip,ictime)
                    if (lsubstract .and. (l_stdv(jf) .or. l_rms(jf))) &
                         &  Z22_2=array2_data(2,isat,fields_idx(jf),ichan1,iflag,ip,ictime)
                  endif
                  ! for missing grid points set values to zero
                  if (Z11 == miss_val) ZN1=0.
                  if (Z11_2 == miss_val) ZN1_2=0.
                  if (Z21 == miss_val) ZN2=0.
                  if (Z21_2 == miss_val) ZN2_2=0.

                  if (lsubstract) then
                   if (ZN1/=0. .and. ZN1 /= miss_val .and. ZN2 /=0. .and. ZN2 /= miss_val ) then
                    if (jf == idx_nbr) then
                      znum(ilats,1)=znum(ilats,1)+ZN1+ZN1_2
                      znum(ilats,2)=znum(ilats,2)+ZN2+ZN2_2
                      zarr(ilats,1)=zarr(ilats,1)+ZN1+ZN1_2
                      zarr(ilats,2)=zarr(ilats,2)+ZN2+ZN2_2
                    elseif (l_stdv(jf) .or. l_rms(jf)) then
                      if (Z11/=miss_val .and. Z12/=miss_val .and. Z21/=miss_val .and. Z22/=miss_val) then
                        znum(ilats,1)=znum(ilats,1)+ZN1+ZN1_2
                        znum(ilats,2)=znum(ilats,2)+ZN2+ZN2_2
                        zarr(ilats,1)=zarr(ilats,1)+ZN1*(Z11**2+Z12**2)+(ZN1_2*(Z11_2**2+Z12_2**2))
                        zarr(ilats,2)=zarr(ilats,2)+ZN2*(Z21**2+Z22**2)+(ZN2_2*(Z21_2**2+Z22_2**2))
                        zarr2(ilats,1)=zarr2(ilats,1)+Z12*ZN1+Z12_2*ZN1_2
                        zarr2(ilats,2)=zarr2(ilats,2)+Z22*ZN2+Z22_2*ZN2_2
                      endif
                    else
                      if (Z11/=miss_val .and. Z21/=miss_val) then
                        znum(ilats,1)=znum(ilats,1)+ZN1+ZN1_2
                        znum(ilats,2)=znum(ilats,2)+ZN2+ZN2_2
                        zarr(ilats,1)=zarr(ilats,1)+Z11*ZN1+Z11_2*ZN1_2
                        zarr(ilats,2)=zarr(ilats,2)+Z21*ZN2+Z21_2*ZN2_2
                      endif
                    endif
                   endif
                  else
                   if ( ZN1 /= 0 .and. ZN1 /= miss_val ) then
                     if (jf == idx_nbr) then
                       znum(ilats,1)=znum(ilats,1)+ZN1+ZN1_2
                       zarr(ilats,1)=zarr(ilats,1)+ZN1+ZN1_2
                     elseif (l_stdv(jf) .or. l_rms(jf)) then
                       if (Z11/=miss_val .and. Z12/=miss_val) then
                        znum(ilats,1)=znum(ilats,1)+ZN1+ZN1_2
                        zarr(ilats,1)=zarr(ilats,1)+ZN1*(Z11**2+Z12**2)+(ZN1_2*(Z11_2**2+Z12_2**2))
                        zarr2(ilats,1)=zarr2(ilats,1)+Z12*ZN1+Z12_2*ZN1_2
                       endif
                     else
                       if (Z11/=miss_val) then
                         znum(ilats,1)=znum(ilats,1)+ZN1+ZN1_2
                         zarr(ilats,1)=zarr(ilats,1)+ZN1*Z11+ZN1_2*Z11_2
                       endif
                     endif
                   endif
                  endif
                enddo
             enddo
           enddo
          enddo
          ! normalise statistics
          do ilats=1, nrvals
           if (l_hov_lat .or. l_hov_lon .or. (.not.l_hov_lat .and. .not.l_hov_lon .and. ilats == 1)) then
            if (lsubstract) then
              if (znum(ilats,1) /= 0. .and. znum(ilats,2) /= 0.)  then
                if (l_hov_lat) then
                  ndata(iflag,ilats,it)=znum(ilats,1)-znum(ilats,2)
                elseif (l_hov_lon) then
                  ndata(iflag,it,ilats)=znum(ilats,1)-znum(ilats,2)
                elseif (l_lev_lat) then
                  ndata(iflag,i,ilats)=znum(ilats,1)-znum(ilats,2)
                else
                  ndata(iflag,i,it)=znum(ilats,1)-znum(ilats,2)
                endif
                if ( jf == idx_nbr) then
                   array(i,iflag,jf,ilats,it)=znum(ilats,1)-znum(ilats,2)
                elseif (.not.l_stdv(jf) .and. .not.l_rms(jf)) then
                   zarr(ilats,1)=zarr(ilats,1)/znum(ilats,1)
                   zarr(ilats,2)=zarr(ilats,2)/znum(ilats,2)
                   array(i,iflag,jf,ilats,it)=zarr(ilats,1)-zarr(ilats,2)
                elseif (l_stdv(jf)) then
                   zarr2(ilats,1)=zarr2(ilats,1)/znum(ilats,1)
                   zarr2(ilats,2)=zarr2(ilats,2)/znum(ilats,2)
                   zarr(ilats,1)=(zarr(ilats,1)/znum(ilats,1)-zarr2(ilats,1)**2) 
                   zarr(ilats,1)=sqrt(max(0.,zarr(ilats,1)))
                   zarr(ilats,2)=(zarr(ilats,2)/znum(ilats,2)-zarr2(ilats,2)**2) 
                   zarr(ilats,2)=sqrt(max(0.,zarr(ilats,2)))
                   array(i,iflag,jf,ilats,it)=zarr(ilats,1)-zarr(ilats,2)
                elseif (l_rms(jf)) then
                   zarr(ilats,1)=zarr(ilats,1)/znum(ilats,1)
                   zarr(ilats,1)=sqrt(max(0.,zarr(ilats,1)))
                   zarr(ilats,2)=zarr(ilats,2)/znum(ilats,2)
                   zarr(ilats,2)=sqrt(max(0.,zarr(ilats,2)))
                   array(i,iflag,jf,ilats,it)=zarr(ilats,1)-zarr(ilats,2) 
                endif
               else
                array(i,iflag,jf,ilats,it)=default
              endif
            else
              if (znum(ilats,1) /= 0)  then
                if (l_hov_lat) then
                  ndata(iflag,ilats,it)=znum(ilats,1)
                elseif (l_hov_lon) then
                  ndata(iflag,it,ilats)=znum(ilats,1)
                elseif (l_lev_lat) then
                  ndata(iflag,i,ilats)=znum(ilats,1)
                else
                  ndata(iflag,i,it)=znum(ilats,1)
                endif
                if (jf == idx_nbr) then
                  array(i,iflag,jf,ilats,it)=znum(ilats,1)
                elseif (.not.l_stdv(jf) .and. .not.l_rms(jf)) then
                  array(i,iflag,jf,ilats,it)=zarr(ilats,1)/znum(ilats,1)
                elseif (l_stdv(jf)) then
                  zarr2(ilats,1)=zarr2(ilats,1)/znum(ilats,1)
                  zarr(ilats,1)=(zarr(ilats,1)/znum(ilats,1)-zarr2(ilats,1)**2) 
                  zarr(ilats,1)=sqrt(max(0.,zarr(ilats,1)))
                  array(i,iflag,jf,ilats,it)=zarr(ilats,1)
                elseif (l_rms(jf)) then
                  zarr(ilats,1)=zarr(ilats,1)/znum(ilats,1)
                  zarr(ilats,1)=sqrt(max(0.,zarr(ilats,1)))
                  array(i,iflag,jf,ilats,it)=zarr(ilats,1) 
                endif
              else
                array(i,iflag,jf,ilats,it)=default
              endif
            endif
           endif
          enddo
          ictime=ictime+1
         endif
        enddo
      endif
     enddo
    enddo
  enddo
!-------------------------------------------------------------------------------
! Section 3: Plot the fields
!-------------------------------------------------------------------------------

! Title definition
  write (ctem,'(i10)') date_start
  cstart=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  write (ctem,'(i10)') date_end
  cend  =ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'

  write(cdate_end,'(i10)') date_end
  write(cdate_start,'(i10)') date_start
  if (nfile == 1) then
    ctext='EXP = '//trim(cexpver(1))
  else
    ctext='EXP = '//trim(cexpver(1))//'-'//trim(cexpver(2))
    if (trim(cexpver(1)) == trim(cexpver(2))) ctext='EXP = '//trim(cexpver(1)) 
  endif
  if (.not. l_hov_lat .and. .not. l_lev_lat) then
    if (anwlat == 90. .and. aselat == -90.) then
       ctitle_area(1)="GLOBAL"
    else
       clat_south='S'
       clat_north='N'
       if (aselat .gt. 0.) clat_south='N'
       if (aselat .eq. 0.) clat_south=''
       if (anwlat .lt. 0.) clat_north='S'
       if (anwlat .eq. 0.) clat_north=''
       write(ctitle_area(1),'(I2.2,2A,I2.2,A)') int(abs(aselat)),clat_south, ' - ', int(abs(anwlat)),clat_north
    endif
    ctext=trim(ctext)//', AREA = '//TRIM(ctitle_area(1))
  else
     ctext=trim(ctext)//', Data Period = '//cdate_start//' - '//cdate_end
  endif

  if (trim(ctitle) == " " ) then
    MODE_TITLE=MODE
    if ( trim(MODE) == 'tb' ) MODE_TITLE="RADIANCES"
    if ( trim(MODE) == 'iasi' ) MODE_TITLE="RADIANCES"
    if ( trim(MODE) == 'airs' ) MODE_TITLE="RADIANCES"
    if ( trim(MODE) == 'o3' ) MODE_TITLE="OZONE"
    if ( trim(MODE) == 'co' ) MODE_TITLE="CO"
    if ( trim(MODE) == 'Aerosol' ) MODE_TITLE="AEROSOL"
    if ( trim(MODE) == 'go3' ) MODE_TITLE="GEMS ozone"
    if ( trim(MODE) == 'no2' ) MODE_TITLE="Nitrogen dioxide"
    if ( trim(MODE) == 'co2' ) MODE_TITLE="Carbone dioxide"
    if ( trim(MODE) == 'gpsros' ) MODE_TITLE="Setting RO"
    if ( trim(MODE) == 'gpsror' ) MODE_TITLE="Rising RO"
    if ( trim(MODE) == 'pwc' )   MODE_TITLE='Total Column Water Vapor'
    if ( trim(MODE) == 'Slm' )   MODE_TITLE='Soil moisture'

    ctitle_part1=''
    ctitle_part2=''
    ctitle_part3=''

    ctitle_part1="Statistics for "//' '// trim(mode_title)//'  from '
    ctitle_part2=trim(csat(1))//'/'//trim(csens(1))//''//trim(cstreams(1))
    if (nsat .gt. 1) ctitle_part2=trim(csens(1))//''//trim(cstreams(1))
    if (nfile .gt. 1) then
      ctitle_part3=' vs '//trim(csat(2))//'/'//trim(csens(2))//''//trim(cstreams(2))
      if (nsat .gt. 1) ctitle_part3=' vs '//trim(csens(2))//''//trim(cstreams(2))
    endif
    ctitle1=trim(ctitle_part1)//' '//trim(ctitle_part2)//' '//trim(ctitle_part3)
  else
    ctitle1=trim(ctitle)
  endif

  if (orbitmode == 1) ctitle1=trim(ctitle1)//" (Ascending node)"
  if (orbitmode == 2) ctitle1=trim(ctitle1)//" (Descending node)"
!-------------------------------------------------------------------------------
! Section 3.1: Plot a latitude-time hovmoeller diagram for each selected channel
!-------------------------------------------------------------------------------
  if (ncol==0) then
    colours1=colours2
    ncolours=22
  else
    ncolours=ncol
    colours1=colours
  endif

  IF (l_lev_lat) THEN

!set lat values for y-axis
!-------------------------
    dlat_h=zglat
    allocate(lat_plot(nrlat+1))
    lat_plot(:)=0.

    do i=1,nrlat
      lat_plot(i)=lat(i)
    enddo
    lat_plot(nrlat+1)=lat(nrlat)-dlat_h

    if (.not.allocated(chan_plot)) ALLOCATE(chan_plot(nselect+1))
    if (.not.allocated(lev_plot)) ALLOCATE(lev_plot(nselect+1))
    if (trim(mode) == 'windspeed') then
      chan_plot(:)=0.
      DO i=1,nselect
         chan_plot(i)=pres_t(i)/100.
      ENDDO
      chan_plot(nselect+1)=pres_b(nselect)/100.
    elseif ( TRIM(MODE) == 'iasi' .OR. TRIM(MODE) == 'airs' ) THEN
      DO i=1,nselect
         chan_plot(i)=isel_chan(i)
      ENDDO
      chan_plot(nselect+1)=isel_chan(nselect)+1
    else
      chan_plot(:)=0.
      DO i=1,nselect
         chan_plot(i)=isel_chan(i)
      ENDDO
      chan_plot(nselect+1)=isel_chan(nselect)+1
    endif

     DO f=1,nflag
       iflag=isel_flag(f)
       DO jf=1,nfields
         if (.not.any(cfieldname_in(jf)==cfieldname)) cycle
!set min values and intervals
!-------------------------------
         IF (cfieldname_in(jf) == 'number') THEN
           cmin = cmin_1(1)
           cint = cint_1(1)
           cmin = -99
           cint = -99
           ctitle3="NUMBER OF OBSERVATIONS"
         ELSEIF (cfieldname_in(jf) == 'obs') THEN
           cmin = cmin_2(1)
           cint = cint_2(1)
           ctitle3="MEAN OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'fso') THEN
           cmin = -1.
           cint = 0.1
           ctitle3="FORECAST SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'anso') THEN
           cmin = -1.
           cint = 0.1
           ctitle3="ANALYSE SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'fgdep') THEN
           cmin = cmin_3(1)
           cint = cint_3(1)
           ctitle3="MEAN FIRST GUESS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'fgdep_bcor') THEN
           cmin = cmin_4(1)
           cint = cint_4(1)
           ctitle3="MEAN BCORR FIRST GUESS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'andep') THEN
           cmin = cmin_5(1)
           cint = cint_5(1)
           ctitle3="MEAN ANALYSIS DEPARTURE (OBS-AN)"
         ELSEIF (cfieldname_in(jf) == 'andep_bcor') THEN
           cmin = cmin_6(1)
           cint = cint_6(1)
           ctitle3="MEAN BCORR ANALYSIS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'bcor') THEN
           cmin = cmin_7(1)
           cint = cint_7(1)
           ctitle3="MEAN BIAS CORRECTION"
         ELSEIF (cfieldname_in(jf) == 'obs_stdv') THEN
           cmin = cmin_8(1)
           cint = cint_8(1)
           ctitle3="STDV OF OBSERVATIONS"
         ELSEIF (cfieldname_in(jf) == 'fso_stdv') THEN
           cmin = 0.
           cint = 0.5
           ctitle3="STDV OF FORECAST SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'anso_stdv') THEN
           cmin = 0.
           cint = 0.5
           ctitle3="STDV OF ANALSYE SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'fgdep_stdv') THEN
           cmin = cmin_9(1)
           cint = cint_9(1)
           ctitle3="STDV OF FIRST GUESS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'andep_stdv')  THEN
           cmin = cmin_11(1)
           cint = cint_11(1)
           ctitle3="STDV OF ANALYSIS DEPARTURE (OBS-AN)"
         ELSEIF (cfieldname_in(jf) == 'bcor_stdv') THEN
           cmin = cmin_13(1)
           cint = cint_13(1)
           ctitle3="STDV OF BIAS CORRECTION"
         ELSE
           cmin = -99.
           cint = 1.
           autoscale=.true.
           ctitle3=cuser_items(jf)
         ENDIF
         if (cfieldname_in(jf) == 'number') THEN
            ctitle3=trim(ctitle3)//', '//trim(cflag(f))
         elseif (cfieldname_in(jf) == 'fso' .or. cfieldname_in(jf) == 'fso_stdv') THEN
            ctitle3=trim(ctitle3)//' [j/kg], '//trim(cflag(f))
         else
            ctitle3=trim(ctitle3)//' '//trim(cunit)//', '//trim(cflag(f))
         endif

         if ( llpress ) then
           ctitle_part2='Level = '
           if (nselect .gt. 1) ctitle_part2='Levels = '
           pres_tt=pres_t(1)/100.
           pres_bb=pres_b(nselect)/100.
           WRITE(ctop,'(F7.2)') pres_tt
           WRITE(cbot,'(F7.2)') pres_bb
           ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'
         elseif (index(mode,'gpsro') .ge. 1) then
           ctitle_part2='Impact height = '
           if (nselect .gt. 1) ctitle_part2='Impact heights = '
           write(ctop,'(I4)') isel_chan(1)
           ctitle_part3=TRIM(ADJUSTL(ctop))
           if (nselect .gt. 1) write(cbot,'(I4)') isel_chan(nselect)
           if (nselect .gt. 1) ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' Km'
         elseif (index(mode,'10mwindspeed') .ge. 1) then
           ctitle_part2='Best ambiguous wind'
           ctitle_part3=''
         else
           ctitle_part2='Channel = '
           if (nselect .gt. 1) ctitle_part2='Channels = '
           write(ctop,'(I4)') isel_chan(1)
           ctitle_part3=TRIM(ADJUSTL(ctop))
           if (nselect .gt. 1) write(cbot,'(I4)') isel_chan(nselect)
           if (nselect .gt. 1) ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))
         endif
         if (isel_fov(1) /= 0) write(ctitle_part4,'(A,I2.2,A,I2.2,A)') '(FOVS: ',int(isel_fov(1)-fovsize),'-',isel_fov(1),')'
         ctext_h=trim(ctitle_part2)//' '//trim(ctitle_part3)//' '//trim(ctitle_part4)
         write(cstep,'(A,I4,A)') "[ time step =",step," hours ]"
!call plotting prog
!-------------------
        ctitle2=trim(ctext_h)//" "//trim(cstep)
        ctitle4=ctext

        if (cfieldname_in(jf) /= 'number') then
         do i=1, nselect
          where (array(i,f,jf,:,:)==0.) array(i,f,jf,:,:)=default
         enddo
        endif

! When levels are in Km (instead of hPa) we need to swap the y values
!--------------------------------------------------------------------
        array2=array

        lev_plot=chan_plot
        CALL mag_hov(mode,array2(:,f,jf,:,1),ndata,times,lev_plot,lat_plot,l_hov_lat,l_hov_lon,l_lev_lat,l_lev_time,&
                     lsubstract, cmin,cint,default,ndates,nselect,nrlat,zgrsouth,zgrnorth,&
                     cstart,cend,ctitle1,ctitle2,ctitle3,ctitle4,cfieldname_in(jf),plot_title,autoscale,lplot_outl,&
                     isel_flag(f))
     enddo
    enddo

    if (allocated(chan_plot)) DEALLOCATE(chan_plot)
    if (allocated(lev_plot)) DEALLOCATE(lev_plot)

  ELSEIF (l_hov_lat) THEN

!set lat values for y-axis and time for x-axis   
!---------------------------------------------
    dlat_h=zglat
    allocate(lat_plot(nrlat+1))
    lat_plot(:)=0.

    do i=1,nrlat
      lat_plot(i)=lat(i)
    enddo
    lat_plot(nrlat+1)=lat(nrlat)-dlat_h

    DO i=1,nchannels

     ichan=isel_chan(i)
     write (chan_suffix,'(I4)') ichan
     if ( trim(MODE) == 'tb' ) then
      if (satellite == 54) then ! MET-7
        if ( ichan == 1 ) WRITE(chan_suffix,'(a)') 'WV'
        if ( ichan == 2 ) WRITE(chan_suffix,'(a)') 'IR'
      elseif (satellite >= 55 .and. satellite < 59) then  ! MET-8 and MET-9
        if ( ichan == 1) write(chan_suffix,'(a)') 'IR3.9'
        if ( ichan == 2) write(chan_suffix,'(a)') 'WV6.2'
        if ( ichan == 3) write(chan_suffix,'(a)') 'WV7.3'
        if ( ichan == 4) write(chan_suffix,'(a)') 'IR8.7'
        if ( ichan == 5) write(chan_suffix,'(a)') 'IR9.7'
        if ( ichan == 6) write(chan_suffix,'(a)') 'IR10.8'
        if ( ichan == 7) write(chan_suffix,'(a)') 'IR12.1'
        if ( ichan == 8) write(chan_suffix,'(a)') 'IR13.4'
      elseif ( satellite ==171 .or. satellite ==172) then ! MTSAT 1 and 2
        if ( ichan == 1) write(chan_suffix,'(a)') 'IR10.8'
        if ( ichan == 2) write(chan_suffix,'(a)') 'IR12.0'
        if ( ichan == 3) write(chan_suffix,'(a)') 'WV6.8'
        if ( ichan == 4) write(chan_suffix,'(a)') 'IR3.8'
      elseif ( satellite >=250 .and. satellite <= 255) then  ! GOES-11
        if ( ichan == 1) write(chan_suffix,'(a)') 'IR3.9'
        if ( ichan == 2) write(chan_suffix,'(a)') 'WV6.7'
        if ( ichan == 3) write(chan_suffix,'(a)') 'IR10.7'
        if ( ichan == 4) write(chan_suffix,'(a)') 'IR12.0'
      elseif ( satellite >=256 .and. satellite < 260 ) then ! GOES-12 and GOES-13
        if ( ichan == 1) write(chan_suffix,'(a)') 'IR3.9'
        if ( ichan == 2) write(chan_suffix,'(a)') 'WV6.7'
        if ( ichan == 3) write(chan_suffix,'(a)') 'IR10.7'
        if ( ichan == 4) write(chan_suffix,'(a)') 'IR13.3'
      endif
     endif
 
     DO f=1,nflag
       iflag=isel_flag(f)
       DO jf=1,nfields
         if (.not.any(cfieldname_in(jf)==cfieldname)) cycle
         chan_index = ichan 
         write(clev,'(I2.2)') chan_index

!set min values and intervals
!-------------------------------
         IF (cfieldname_in(jf) == 'number') THEN
           cmin = cmin_1(i)
           cint = cint_1(i)
           cmin = -99
           cint = -99
           ctitle3="NUMBER OF OBSERVATIONS"
         ELSEIF (cfieldname_in(jf) == 'obs') THEN
           cmin = cmin_2(i)
           cint = cint_2(i)
           ctitle3="MEAN OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'fso') THEN
           cmin = -99
           cint = 0.1
           ctitle3="FORECAST SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'anso') THEN
           cmin = -99
           cint = 0.1
           ctitle3="ANALYSE SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'fgdep') THEN
           cmin = cmin_3(i)
           cint = cint_3(i)
           ctitle3="MEAN FIRST GUESS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'fgdep_bcor') THEN
           cmin = cmin_4(i)
           cint = cint_4(i)
           ctitle3="MEAN BCORR FIRST GUESS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'andep') THEN
           cmin = cmin_5(i)
           cint = cint_5(i)
           ctitle3="MEAN ANALYSIS DEPARTURE (OBS-AN)"
         ELSEIF (cfieldname_in(jf) == 'andep_bcor') THEN
           cmin = cmin_6(i)
           cint = cint_6(i)
           ctitle3="MEAN BCORR ANALYSIS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'bcor') THEN
           cmin = cmin_7(i)
           cint = cint_7(i)
           ctitle3="MEAN BIAS CORRECTION"
         ELSEIF (cfieldname_in(jf) == 'obs_stdv') THEN
           cmin = cmin_8(i)
           cint = cint_8(i)
           ctitle3="STDV OF OBSERVATIONS"
         ELSEIF (cfieldname_in(jf) == 'fgdep_stdv') THEN
           cmin = cmin_9(i)
           cint = cint_9(i)
           ctitle3="STDV OF FIRST GUESS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'fso_stdv') THEN
           cmin = 0.
           cint = 0.5
           ctitle3="STDV OF FORECAST SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'anso_stdv') THEN
           cmin = 0.
           cint = 0.5
           ctitle3="STDV OF ANALYSE SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'andep_stdv')  THEN
           cmin = cmin_11(i)
           cint = cint_11(i)
           ctitle3="STDV OF ANALYSIS DEPARTURE (OBS-AN)"
         ELSEIF (cfieldname_in(jf) == 'bcor_stdv') THEN
           cmin = cmin_13(i)
           cint = cint_13(i)
           ctitle3="STDV OF BIAS CORRECTION"
         ELSE
           cmin = -99.
           cint = 1.
           autoscale=.true.
           ctitle3=cuser_items(jf)
         ENDIF
         if (lnorm .and. cfieldname_in(jf) /= 'number') then
            ctitle3=trim(ctitle3)//' (normalised)'
         endif
         if (cfieldname_in(jf) == 'number') THEN
            ctitle3=trim(ctitle3)//', '//trim(cflag(f))
         elseif (cfieldname_in(jf) == 'fso' .or. cfieldname_in(jf) == 'fso_stdv' ) then
            ctitle3=trim(ctitle3)//' [j/kg], '//trim(cflag(f))
         else
            ctitle3=trim(ctitle3)//' '//trim(cunit)//', '//trim(cflag(f))
         endif

         if ( llpress ) then
           ctitle_part2='Level = '
           if (nselect .gt. 1) ctitle_part2='Levels = '
           pres_tt=pres_t(i)/100.
           pres_bb=pres_b(i)/100.
           WRITE(ctop,'(F7.2)') pres_tt
           WRITE(cbot,'(F7.2)') pres_bb
           ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'
         elseif (index(mode,'gpsro') .ge. 1) then
           ctitle_part2='Impact height = '
           if (nselect .gt. 1) ctitle_part2='Impact heights = '
           write(ctop,'(I4)') isel_chan(1)
           ctitle_part3=TRIM(ADJUSTL(ctop))
           if (nselect .gt. 1) write(cbot,'(I4)') isel_chan(nselect)
           if (nselect .gt. 1) ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' Km'
         elseif (index(mode,'10mwindspeed') .ge. 1) then
           ctitle_part2='Best ambiguous wind'
           ctitle_part3=''
         else
           ctitle_part2='Channel = '
           if (nselect .gt. 1) ctitle_part2='Channels = '
!           write(ctop,'(I4)') isel_chan(1)
           write(ctop,'(a)') chan_suffix
           ctitle_part3=TRIM(ADJUSTL(ctop))
           if (nselect .gt. 1) write(cbot,'(I4)') isel_chan(nselect)
           if (nselect .gt. 1) ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))
         endif
         if (isel_fov(1) /= 0) write(ctitle_part4,'(A,I2.2,A,I2.2,A)') '(FOVS: ',int(isel_fov(1)-fovsize),'-',isel_fov(1),')'
         ctext_h=trim(ctitle_part2)//' '//trim(ctitle_part3)//' '//trim(ctitle_part4)
         write(cstep,'(A,I4,A)') "[ time step =",step," hours ]"

!call plotting prog 
!-------------------
        ctitle2=trim(ctext_h)//" "//trim(cstep)
        ctitle4=ctext

        if (.not. allocated(chan_plot)) allocate(chan_plot(1))
        chan_plot(:)=1.


       if (cfieldname_in(jf) /= 'number') then
         where (array(i,f,jf,:,:)==0.) array(i,f,jf,:,:)=default
       endif

       call mag_hov(mode,array(i,f,jf,:,:),ndata(f,:,:),times,lat_plot,chan_plot,l_hov_lat,l_hov_lon,l_lev_lat,l_lev_time,&
                lsubstract,cmin,cint,default,ndates,nrlat,ndates,zgrsouth,zgrnorth,&
                cstart,cend,ctitle1,ctitle2,ctitle3,ctitle4,cfieldname_in(jf),plot_title,autoscale,lplot_outl,&
                isel_flag(f))
       if (allocated(chan_plot)) deallocate(chan_plot)

     enddo
    enddo
    enddo

    if (allocated(lat_plot)) deallocate(lat_plot)

  ELSEIF (l_hov_lon) THEN

!set time values for y-axis and lon values for x-axis
!------------------------------------------------------
    dlat_h=zglon
    allocate(lon_plot(nrlon+1))
    lon_plot(:)=0.

    do i=1,nrlon
      lon_plot(i)=lon(i)
    enddo
    lon_plot(nrlon+1)=lon(nrlon)+dlat_h*0.5
    do i=1,int(nrlon/2)
      array2(:,:,:,i,:)=array(:,:,:,int(nrlon/2)+i,:)
      ndata2(:,:,i)=ndata(:,:,int(nrlon/2)+i)
    enddo
    do i=int(nrlon/2)+1, nrlon
      array2(:,:,:,i,:)=array(:,:,:,i-int(nrlon/2),:)
      ndata2(:,:,i)=ndata(:,:,i-int(nrlon/2))
    enddo
    array=array2
    ndata=ndata2

    DO i=1,nchannels

     ichan=isel_chan(i)
     DO f=1,nflag
      iflag=isel_flag(f)
      DO jf=1,nfields
        if (.not.any(cfieldname_in(jf)==cfieldname)) cycle

        chan_index = ichan 
        write(clev,'(I2.2)') chan_index

!set min values and intervals
!-------------------------------
        IF (cfieldname_in(jf) == 'number') THEN
           cmin = cmin_1(i)
           cint = cint_1(i)
           cmin = -99
           cint = -99
           ctitle3="NUMBER OF OBSERVATIONS"
         ELSEIF (cfieldname_in(jf) == 'obs') THEN
           cmin = cmin_2(i)
           cint = cint_2(i)
           ctitle3="MEAN OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'fso') THEN
           cmin = -99
           cint = 0.1
           ctitle3="FORECAST SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'anso') THEN
           cmin = -99
           cint = 0.1
           ctitle3="ANALYSE SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'fgdep') THEN
           cmin = cmin_3(i)
           cint = cint_3(i)
           ctitle3="MEAN FIRST GUESS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'fgdep_bcor') THEN
           cmin = cmin_4(i)
           cint = cint_4(i)
           ctitle3="MEAN BCORR FIRST GUESS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'andep') THEN
           cmin = cmin_5(i)
           cint = cint_5(i)
           ctitle3="MEAN ANALYSIS DEPARTURE (OBS-AN)"
         ELSEIF (cfieldname_in(jf) == 'andep_bcor') THEN
           cmin = cmin_6(i)
           cint = cint_6(i)
           ctitle3="MEAN BCORR ANALYSIS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'bcor') THEN
           cmin = cmin_7(i)
           cint = cint_7(i)
           ctitle3="MEAN BIAS CORRECTION"
         ELSEIF (cfieldname_in(jf) == 'obs_stdv') THEN
           cmin = cmin_8(i)
           cint = cint_8(i)
           ctitle3="STDV OF OBSERVATIONS"
         ELSEIF (cfieldname_in(jf) == 'fgdep_stdv') THEN
           cmin = cmin_9(i)
           cint = cint_9(i)
           ctitle3="STDV OF FIRST GUESS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'fso_stdv') THEN
           cmin = 0.
           cint = 0.5
           ctitle3="STDV OF FORECAST SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'anso_stdv') THEN
           cmin = 0.
           cint = 0.5
           ctitle3="STDV OF ANALYSE SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'andep_stdv')  THEN
           cmin = cmin_11(i)
           cint = cint_11(i)
           ctitle3="STDV OF ANALYSIS DEPARTURE (OBS-AN)"
         ELSEIF (cfieldname_in(jf) == 'bcor_stdv') THEN
           cmin = cmin_13(i)
           cint = cint_13(i)
           ctitle3="STDV OF BIAS CORRECTION"
         ELSE
           cmin = -99.
           cint = 1.
           autoscale=.true.
           ctitle3=cuser_items(jf)
         ENDIF
         if (lnorm .and. cfieldname_in(jf) /= 'number') then
            ctitle3=trim(ctitle3)//' (normalised)'
         endif
         if (cfieldname_in(jf) == 'number') THEN
            ctitle3=trim(ctitle3)//', '//trim(cflag(f))
         elseif (cfieldname_in(jf) == 'fso' .or. cfieldname_in(jf) == 'fso_stdv'  ) then
            ctitle3=trim(ctitle3)//' [j/kg], '//trim(cflag(f))
         else
            ctitle3=trim(ctitle3)//' '//trim(cunit)//', '//trim(cflag(f))
         endif

         if ( llpress ) then
           ctitle_part2='Level = '
           if (nselect .gt. 1) ctitle_part2='Levels = '
           pres_tt=pres_t(i)/100.
           pres_bb=pres_b(i)/100.
           WRITE(ctop,'(F7.2)') pres_tt
           WRITE(cbot,'(F7.2)') pres_bb
           ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'
         elseif (index(mode,'gpsro') .ge. 1) then
           ctitle_part2='Impact height = '
           if (nselect .gt. 1) ctitle_part2='Impact heights = '
           write(ctop,'(I4)') isel_chan(1)
           ctitle_part3=TRIM(ADJUSTL(ctop))
           if (nselect .gt. 1) write(cbot,'(I4)') isel_chan(nselect)
           if (nselect .gt. 1) ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' Km'
         elseif (index(mode,'10mwindspeed') .ge. 1) then
           ctitle_part2='Best ambiguous wind'
           ctitle_part3=''
         else
           ctitle_part2='Channel = '
           if (nselect .gt. 1) ctitle_part2='Channels = '
           write(ctop,'(I4)') isel_chan(1)
           ctitle_part3=TRIM(ADJUSTL(ctop))
           if (nselect .gt. 1) write(cbot,'(I4)') isel_chan(nselect)
           if (nselect .gt. 1) ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))
         endif
         if (isel_fov(1) /= 0) write(ctitle_part4,'(A,I2.2,A,I2.2,A)') '(FOVS: ',int(isel_fov(1)-fovsize),'-',isel_fov(1),')'
         ctext_h=trim(ctitle_part2)//' '//trim(ctitle_part3)//' '//trim(ctitle_part4)
         write(cstep,'(A,I4,A)') "[ time step =",step," hours ]"

!call plotting prog 
!-------------------
        ctitle2=trim(ctext_h)//" "//trim(cstep)
        ctitle4=ctext

        if (.not. allocated(chan_plot)) allocate(chan_plot(1))
        chan_plot(:)=1.

        if (cfieldname_in(jf) /= 'number') then
          where (array(i,f,jf,:,:)==0.) array(i,f,jf,:,:)=default
        endif

        call mag_hov(mode,array(i,f,jf,:,:),ndata(f,:,:),times,lon_plot,chan_plot,l_hov_lat,l_hov_lon,l_lev_lat,l_lev_time,&
                     lsubstract,cmin,cint,default,ndates,nrlon,ndates,zgrsouth,zgrnorth,&
                     cstart,cend,ctitle1,ctitle2,ctitle3,ctitle4,cfieldname_in(jf),plot_title,autoscale,lplot_outl,&
                     isel_flag(f))
        if (allocated(chan_plot)) deallocate(chan_plot)

     enddo
    enddo
    enddo


    if (allocated(lat_plot)) deallocate(lat_plot)
  else    
!set lev values for y-axis and time for x-axis
!---------------------------------------------
    dlat_h=zglat
    allocate(lat_plot(nrlat+1))
    lat_plot(:)=0.

    do i=1,nrlat
      lat_plot(i)=lat(i)
    enddo


    if (.not.allocated(chan_plot)) ALLOCATE(chan_plot(nselect+1))
    if (.not.allocated(lev_plot)) ALLOCATE(lev_plot(nselect+1))
    if (trim(mode) == 'windspeed') then
      chan_plot(:)=0.
      DO i=1,nselect
         chan_plot(i)=pres_t(i)/100.
      ENDDO
      chan_plot(nselect+1)=pres_b(nselect)/100.
    elseif ( TRIM(MODE) == 'iasi' .OR. TRIM(MODE) == 'airs' ) THEN
      DO i=1,nselect
         chan_plot(i)=isel_chan(i)
      ENDDO
      chan_plot(nselect+1)=isel_chan(nselect)+1
    else
      chan_plot(:)=0.
      DO i=1,nselect
         chan_plot(i)=isel_chan(i)
      ENDDO
      chan_plot(nselect+1)=isel_chan(nselect)+1
    endif

     DO f=1,nflag
       iflag=isel_flag(f)
       DO jf=1,nfields
         if (.not.any(cfieldname_in(jf)==cfieldname)) cycle
!set min values and intervals
!-------------------------------
         IF (cfieldname_in(jf) == 'number') THEN
           cmin = cmin_1(1)
           cint = cint_1(1)
           cmin = -99
           cint = -99
           ctitle3="NUMBER OF OBSERVATIONS"
         ELSEIF (cfieldname_in(jf) == 'obs') THEN
           cmin = cmin_2(1)
           cint = cint_2(1)
           ctitle3="MEAN OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'fso') THEN
           cmin = -99
           cint = 0.1
           ctitle3="FORECAST SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'anso') THEN
           cmin = -99
           cint = 0.1
           ctitle3="ANALYSE SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'fgdep') THEN
           cmin = cmin_3(1)
           cint = cint_3(1)
           ctitle3="MEAN FIRST GUESS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'fgdep_bcor') THEN
           cmin = cmin_4(1)
           cint = cint_4(1)
           ctitle3="MEAN BCORR FIRST GUESS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'andep') THEN
           cmin = cmin_5(1)
           cint = cint_5(1)
           ctitle3="MEAN ANALYSIS DEPARTURE (OBS-AN)"
         ELSEIF (cfieldname_in(jf) == 'andep_bcor') THEN
           cmin = cmin_6(1)
           cint = cint_6(1)
           ctitle3="MEAN BCORR ANALYSIS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'bcor') THEN
           cmin = cmin_7(1)
           cint = cint_7(1)
           ctitle3="MEAN BIAS CORRECTION"
         ELSEIF (cfieldname_in(jf) == 'obs_stdv') THEN
           cmin = cmin_8(1)
           cint = cint_8(1)
           ctitle3="STDV OF OBSERVATIONS"
         ELSEIF (cfieldname_in(jf) == 'fgdep_stdv') THEN
           cmin = cmin_9(1)
           cint = cint_9(1)
           ctitle3="STDV OF FIRST GUESS DEPARTURE (OBS-FG)"
         ELSEIF (cfieldname_in(jf) == 'andep_stdv')  THEN
           cmin = cmin_11(1)
           cint = cint_11(1)
           ctitle3="STDV OF ANALYSIS DEPARTURE (OBS-AN)"
         ELSEIF (cfieldname_in(jf) == 'fso_stdv') THEN
           cmin = 0.
           cint = 0.5
           ctitle3="STDV OF FORECAST SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'anso_stdv') THEN
           cmin = 0.
           cint = 0.5
           ctitle3="STDV OF ANALYSE SENSITIVITY TO OBSERVATION"
         ELSEIF (cfieldname_in(jf) == 'bcor_stdv') THEN
           cmin = cmin_13(1)
           cint = cint_13(1)
           ctitle3="STDV OF BIAS CORRECTION"
         ELSE
           cmin = -99.
           cint = 1.
           autoscale=.true.
           ctitle3=cuser_items(jf)
         ENDIF
         if (lnorm .and. cfieldname_in(jf) /= 'number') then
            ctitle3=trim(ctitle3)//' (normalised)'
         endif
         if (cfieldname_in(jf) == 'number') THEN
            ctitle3=trim(ctitle3)//', '//trim(cflag(f))
         elseif (cfieldname_in(jf) == 'fso' .or. cfieldname_in(jf) == 'fso_stdv' ) then
            ctitle3=trim(ctitle3)//' [j/kg], '//trim(cflag(f))
         else
            ctitle3=trim(ctitle3)//' '//trim(cunit)//', '//trim(cflag(f))
         endif
         if ( llpress ) then
           ctitle_part2='Level = '
           if (nselect .gt. 1) ctitle_part2='Levels = '
           pres_tt=pres_t(1)/100.
           pres_bb=pres_b(1)/100.
           WRITE(ctop,'(F7.2)') pres_tt
           WRITE(cbot,'(F7.2)') pres_bb
           if (nselect .gt. 1) then
             pres_bb=pres_b(nselect)/100.
             WRITE(cbot,'(F7.2)') pres_bb
           endif
           ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'
         elseif (index(mode,'gpsro') .ge. 1) then
           ctitle_part2='Impact height = '
           if (nselect .gt. 1) ctitle_part2='Impact heights = '
           write(ctop,'(I4)') isel_chan(1)
           ctitle_part3=TRIM(ADJUSTL(ctop))
           if (nselect .gt. 1) write(cbot,'(I4)') isel_chan(nselect)
           if (nselect .gt. 1) ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' Km'
         elseif (index(mode,'10mwindspeed') .ge. 1) then
           ctitle_part2='Best ambiguous wind'
           ctitle_part3=''
         else
           ctitle_part2='Channel = '
           if (nselect .gt. 1) ctitle_part2='Channels = '
           write(ctop,'(I4)') isel_chan(1)
           ctitle_part3=TRIM(ADJUSTL(ctop))
           if (nselect .gt. 1) write(cbot,'(I4)') isel_chan(nselect)
           if (nselect .gt. 1) ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))
         endif
         if (isel_fov(1) /= 0) write(ctitle_part4,'(A,I2.2,A,I2.2,A)') '(FOVS: ',int(isel_fov(1)-fovsize),'-',isel_fov(1),')'
         ctext_h=trim(ctitle_part2)//' '//trim(ctitle_part3)//' '//trim(ctitle_part4)
         write(cstep,'(A,I4,A)') "[ time step =",step," hours ]"
!call plotting prog
!-------------------
        ctitle2=trim(ctext_h)//" "//trim(cstep)
        ctitle4=ctext

        if (cfieldname_in(jf) /= 'number') then
         do i=1, nselect
          where (array(i,f,jf,:,:)==0.) array(i,f,jf,:,:)=default
         enddo
        endif
       

! When levels are in Km (instead of hPa) we need to swap the y values
!--------------------------------------------------------------------
         DO i=1, nselect
          IF (index(mode,'windspeed') .ge. 1)  THEN
            array2(i,:,:,1,:)=array(nselect+1-i,:,:,1,:)
          ELSE
            array2=array
          ENDIF
         ENDDO

         lev_plot=chan_plot
         CALL mag_hov(mode,array2(:,f,jf,1,:),ndata(f,:,:),times,lev_plot,lat_plot,l_hov_lat,l_hov_lon,l_lev_lat,l_lev_time,&
                     lsubstract,cmin,cint,default,ndates,nselect,ndates,zgrsouth,zgrnorth,&
                     cstart,cend,ctitle1,ctitle2,ctitle3,ctitle4,cfieldname_in(jf),plot_title,autoscale,lplot_outl,&
                     isel_flag(f))

     enddo
    enddo

    if (allocated(chan_plot)) DEALLOCATE(chan_plot)
    if (allocated(lat_plot)) DEALLOCATE(lat_plot)
    if (allocated(lev_plot)) DEALLOCATE(lev_plot)
  endif

  enddo ! loop over areas

  CALL PCLOSE
  if (allocated(lon)) deallocate(lon)
  if (allocated(lat)) deallocate(lat)
  if (allocated(array_data)) deallocate (array_data)

CONTAINS

SUBROUTINE mag_hov(mode,array,ndata,times,yval_plot,xval_plot,l_hov_lat,l_hov_lon,l_lev_lat,l_lev_time,lsubstract,&
                   cmin,cint,miss_val,ndates,nyvals,nxvals,zgrsouth,zgrnorth,&
                   cstart,cend,ctitle,ctitle2,ctitle3,ctitle4, cfield_name,lplot_title,autoscale,lplot_outl,flag_in)
!-------------------------------------------------------------------------------
!
! Description:
! plots a hovmoeller plot
!
!  Namelist parameters used:
!
! Method:
!
! Author : Mohamed DAHOUI based on an initial version from Antje Dethof
!
! History:
! Version    cdate       Name
! ---------- ---------- ----
! Initial    20001222   Antje Dethof
!===============================================================================
!
! Declarations:
!-------------------------------------------------------------------------------
! Modules used:
!-------------------------------------------------------------------------------
!===============================================================================

  implicit none

  integer, intent(in) ::  &
    ndates               ,&!
    nyvals               ,&! number of values in y-axis
    nxvals               ,&! number of values in x-axis
    times(ndates)          ! list of times
  integer, intent(in) :: flag_in

  real, intent(inout) ::  &   
    array(nyvals,nxvals) ,&! stats to plot
    ndata(nyvals, nxvals),&! data counts
    yval_plot(nyvals+1)  ,&! list of y-values
    xval_plot(nxvals+1)  ,&! list of x-values
    miss_val             ,&! missing data
    cmin,cint

  real, intent(in) :: zgrsouth, zgrnorth


  logical, intent(in) :: l_hov_lat, l_hov_lon, l_lev_lat,l_lev_time
  logical, intent(in) :: lsubstract,lplot_title,lplot_outl,autoscale 

  character (len=240), intent(in) :: cfield_name   ! name of the field to plot
  character(len=*),intent(in)     :: mode,ctitle,ctitle2,ctitle3,ctitle4

  integer              :: ngrid, jj
  integer              :: i,j,k,nlev1,num_valid, ij,ik
  integer              :: jplot, nb_plots, nval, il
  integer              :: hsris_chan_num
  integer              :: nyval_hsris(4), nyval_hsris_off(4), chan_offset 
  integer, parameter   :: nplotx = 1        ! Number of plots in the x direction
  integer, parameter   :: nploty = 1        ! Number of plots in the y direction
  integer, save        :: nplot=0
  integer, allocatable :: hsris_channels(:) ! channel numbers for advanced sounders
  integer              :: pos1(2),pos2(2)

  real                 :: nsec
  real                 :: array_h(nxvals,nyvals),data(nyvals,nxvals)
  real                 :: psubx, psuby, xpos, ypos
  real                 :: wave_sel             ! chosen wavelength (microns)
  real                 :: zmin1,zmax1,zmin2, zmax2, zcint,zp
  real                 :: zpres
  real, allocatable    :: hsris_wavelengths(:) ! wavelengths (microns) for advanced sounders
! page size and offset
  real, parameter :: px = 29.7
  real, parameter :: py = 21.0
  real, parameter :: pxlev = 21.0
  real, parameter :: pylev = 29.7
  real, parameter :: xoffy = 3.5          ! Offset of each plot
  real, parameter :: yoffx = 0.0


  character(len=12)   :: ctitle2_hsris_set(4)
  character(len=80)   :: ctitle2_hsris
  character(len=19)   :: cstart, cend       
  character(len=2)    :: clev

  character (len=20)  :: colours(ncolours)

  character(len=80)   :: cyaxis=" "
  character*4, allocatable :: yval_plot_chan(:), yval_plot_chan_Idx(:)

  logical :: mask_h(nyvals,nxvals)
  logical :: lpdf, lautoscale  



!-------------------------------------------------------------------------------
! Begin Subroutine mag_hov  
!-------------------------------------------------------------------------------
  Lautoscale=autoscale
! Enable Autoscaling for "All" data (except for gpsro as GRAS contains few but very noisy obs)
! if ( flag_in == 2 .and. index(mode,'gpsro') .lt. 1  ) lautoscale=.true.

  colours(:)=colours1(:)
  IF (.not.l_hov_lat .and. .not.l_hov_lon .and. (trim(MODE) == 'iasi' .OR. trim(MODE) == 'airs')) THEN
! get AIRS and IASI channel characteristics
    if (TRIM(mode) == 'airs') then
      hsris_chan_num=airs_chan_num
      allocate(hsris_wavelengths(hsris_chan_num))
      allocate(hsris_channels(hsris_chan_num))
      allocate (yval_plot_chan(nyvals+1))
      allocate (yval_plot_chan_Idx(nyvals+1))
      call set_hsris_channels( airs_ch, hsris_channels, hsris_wavelengths, hsris_chan_num, 122 )
      do j=1, nyvals
       do i=1, hsris_chan_num
         if (hsris_channels(i) == yval_plot(j)) then
            write(yval_plot_chan_Idx(j),'(I4)') hsris_channels(i)
            write(yval_plot_chan(j),'(I4)') i
          endif 
       enddo
       yval_plot(j)=j
      enddo
      yval_plot(nyvals+1)=nyvals+1
      yval_plot_chan(nyvals+1)=yval_plot_chan(nyvals)
      yval_plot_chan_Idx(nyvals+1)=yval_plot_chan_Idx(nyvals)
    elseif (TRIM(mode) == 'iasi') then
      hsris_chan_num=iasi_chan_num
      allocate(hsris_wavelengths(hsris_chan_num))
      allocate(hsris_channels(hsris_chan_num))
      allocate (yval_plot_chan(nyvals+1))
      allocate (yval_plot_chan_Idx(nyvals+1))
      call set_hsris_channels( iasi_ch, hsris_channels, hsris_wavelengths, hsris_chan_num, 122 )
      do j=1, nyvals
       do i=1, hsris_chan_num
         if (hsris_channels(i) == yval_plot(j)) then
           write(yval_plot_chan_Idx(j),'(I4)') hsris_channels(i)
           write(yval_plot_chan(j),'(I4)') i
         endif 
       enddo
       yval_plot(j)=j
      enddo
      yval_plot(nyvals+1)=nyvals+1
      yval_plot_chan(nyvals+1)=yval_plot_chan(nyvals)
      yval_plot_chan_Idx(nyvals+1)=yval_plot_chan_Idx(nyvals)
    endif
    nb_plots=1
  ELSEIF (.not.l_hov_lat .and. .not.l_hov_lon  .and.  trim(MODE) == 'windspeed') then
    allocate (yval_plot_chan(nyvals))
    do j=1, nyvals+1
      write(yval_plot_chan(j),'(I4)') int(yval_plot(j))
      yval_plot(j)=j
    enddo
    nb_plots=1
  ELSE
     nb_plots=1
  ENDIF
  nplot=nplot+1

  DO jplot=1, nb_plots
    cyaxis='Level'
    IF(l_hov_lat) cyaxis='Latitude'
    DO i=1,nxvals
       DO j=1,nyvals
        array_h(i,j)=array(j,i)
       ENDDO
     ENDDO
     nval=nyvals

!    PRINT *,'mag_hov field to plot   : ',trim(ctitle)
!    PRINT *,'mag_hov field to plot   : ',trim(ctitle2)
!    PRINT *,'mag_hov field to plot   : ',trim(ctitle3)
!    PRINT *,'mag_hov field to plot   : ',trim(ctitle4)
!    PRINT *,'mag_hov contour int/min : ',cint, cmin

! get minmax of field
    mask_h(:,:)=.false.
    mask_h(1:nval,:)=.true.
    WHERE (array == miss_val) mask_h=.false.
    data=1.
    zmin=MINVAL(array,MASK=mask_h)
    zmax=MAXVAL(array,MASK=mask_h)
    if (lsubstract) then
      zmean=SUM(array,MASK=mask_h)
      num_valid=SUM(data,MASK=mask_h)
    else
      zmean=SUM(array*ndata,MASK=mask_h)
      num_valid=SUM(ndata,MASK=mask_h)
    endif
    if ( num_valid == 1 ) num_valid=0
    if ( num_valid .ge. 1 )  then
      zmean=zmean/num_valid
      ZMAX2=ZMAX
      ZMIN2=ZMIN
    else
      zmean=0
      ZMAX2=1.
      ZMIN2=-1
      zmax1=1.
      zmin1=-1.
    endif
    ! if autoscale, use a pdf based scaling. 99% of data will be used to build the scale
    if (lautoscale .and. num_valid /= 0 ) then
       lpdf=.false.
       cmin=-99.
       cint=-99.
       num_valid=SUM(ndata,MASK=mask_h)
       do while (.not.lpdf)
         pos1=minloc(array,MASK=mask_h)
         pos2=maxloc(array,MASK=mask_h)
         if (any(pos1==0) .or. any(pos2==0)) then
           lpdf=.true.
           zmax1=1.
           zmin1=-1.
         else
           mask_h(pos1(1),pos1(2))=.false.
           mask_h(pos2(1),pos2(2))=.false.
           if (num_valid .ne. 0.) then
             zp=SUM(ndata,MASK=mask_h)*100/num_valid
             if (zp .lt. 99.) then
               lpdf=.true.
               zmin1=minval(array,MASK=mask_h)
               zmax1=maxval(array,MASK=mask_h)
               if (zmin1 .lt. 0. .and. zmax1 .gt. 0 ) then
                if (abs(zmax1) .lt. abs(zmin1)) then
                  zmax1=abs(zmin1)
                else
                  zmin1=-1.*zmax1
                endif
               endif
             endif
           else
             lpdf=.true.
             ZMAX1=1.
             ZMIN1=-1
           endif
         endif
       enddo
    elseif (num_valid /= 0) then
       zmin1=zmin2
       zmax1=zmax2
       if (zmin1 .lt. 0. .and. zmax1 .gt. 0 ) then
        if (abs(zmax1) .lt. abs(zmin1)) then
          zmax1=abs(zmin1)
        else
          zmin1=-1.*zmax1
        endif
       endif
    else
       zmin1=zmin2
       zmax1=zmax2
       if (zmin1 .lt. 0. .and. zmax1 .gt. 0 ) then
        if (abs(zmax1) .lt. abs(zmin1)) then
          zmax1=abs(zmin1)
        else
          zmin1=-1.*zmax1
        endif
       endif
    endif

!Initialise the MAGICS plot package
!-----------------------------------
      CALL PSETR ('text_font_size',0.6)
      CALL PSETC ('TEXT_FONT',       'ARIAL')
      CALL PSETC ('TEXT_FONT_STYLE', 'BOLD')
      CALL PSETC ('TEXT_COLOUR',     'BLACK')
      call psetc('text_mode','POSITIONAL')
      CALL PSETC ('TEXT_JUSTIFICATION', 'CENTRE')

      CALL PSETC('LEGEND','ON')
      call psetc('LEGEND_BOX_MODE','POSITIONAL')
      CALL PSETC('LEGEND_DISPLAY_TYPE','CONTINOUS')
      CALL PSETR('LEGEND_TEXT_HEIGHT',0.4)

      IF (l_hov_lon .or. (l_lev_time .and. (trim(MODE) == 'iasi' .or. trim(MODE) == 'airs')) ) THEN
        CALL PSETR('SUPER_PAGE_X_LENGTH',pxlev)
        CALL PSETR('SUPER_PAGE_Y_LENGTH',pylev)
        CALL PSETR('PAGE_X_LENGTH',pxlev/nplotx)
        CALL PSETR('PAGE_Y_LENGTH',pylev/nploty)
        CALL PSETR('SUBPAGE_X_POSITION',2.5)
        CALL PSETR('SUBPAGE_Y_POSITION',2.5)
        CALL PSETR('SUBPAGE_Y_LENGTH',22.5)   
        CALL PSETR('SUBPAGE_X_LENGTH',14.)  
        ctitle2_hsris=(trim(ctitle2))
        CALL PSETC('LAYOUT','AUTOMATIC')
        CALL PSETC('SUBPAGE_MAP_PROJECTION','NONE')

        call psetr('LEGEND_BOX_X_POSITION',17.5)
        call psetr('LEGEND_BOX_Y_POSITION',1.75)
        call psetr('LEGEND_BOX_X_LENGTH',3.5)
        call psetr('LEGEND_BOX_Y_LENGTH',15.)
        CALL PSETC('legend_entry_plot_direction','column')

        CALL PSETR ('TEXT_BOX_X_POSITION',4.)
        CALL PSETR ('TEXT_BOX_Y_POSITION',25.)
        CALL PSETR ('TEXT_BOX_X_LENGTH',13.0)
        CALL PSETR ('TEXT_BOX_Y_LENGTH',4.5)
      ELSE
        CALL PSETR('SUPER_PAGE_X_LENGTH',px)
        CALL PSETR('SUPER_PAGE_Y_LENGTH',py)
        CALL PSETC('PAGE_FRAME_COLOUR','BLACK')
        CALL PSETR('PAGE_X_LENGTH',px-xoffy)
        CALL PSETR('PAGE_Y_LENGTH',py-yoffx)
        CALL PSETR('SUBPAGE_Y_LENGTH',13.5 )

        call psetr('LEGEND_BOX_X_POSITION',24.85)
        call psetr('LEGEND_BOX_Y_POSITION',1.75)
        call psetr('LEGEND_BOX_X_LENGTH',5.5)
        call psetr('LEGEND_BOX_Y_LENGTH',14.)
        CALL PSETC('legend_entry_plot_direction','column')

        CALL PSETR ('TEXT_BOX_X_POSITION',8.5)
        CALL PSETR ('TEXT_BOX_Y_POSITION',16.5)
        CALL PSETR ('TEXT_BOX_X_LENGTH',13.0)
        CALL PSETR ('TEXT_BOX_Y_LENGTH',4.5)
      ENDIF

      CALL PSETC('SUBPAGE_MAP_PROJECTION','CARTESIAN')

      CALL PSETC('PAGE_ID_LINE','OFF')
      CALL PSETC('PAGE_FRAME','OFF')
      CALL PSETC('PAGE_FRAME_COLOUR','BLACK')
      CALL PSETR('PAGE_X_POSITION',0.0)


      CALL PSETC('SUBPAGE_FRAME','ON')
      CALL PSETR('SUBPAGE_Y_POSITION',2.0)
      CALL PSETR('SUBPAGE_X_POSITION',2.5)

      CALL PSETC('SUBPAGE_FRAME_COLOUR','BLACK')


! Create the title text lines
!-----------------------------

      CALL PSETR('TEXT_REAL_1',zmin)
      CALL PSETR('TEXT_REAL_2',zmax)
      CALL PSETR('TEXT_REAL_3',zmean)
      CALL PSETC('TEXT_CHARACTER_1',trim(ctitle))
      IF ( .not.l_hov_lat .and. .not.l_hov_lon   .and. (trim(MODE) == 'iasi' .or. trim(MODE) == 'airs') ) THEN
        CALL PSETC('TEXT_CHARACTER_2',trim(ctitle2_hsris))
      ELSE
        CALL PSETC('TEXT_CHARACTER_2',trim(ctitle2))
      ENDIF
      CALL PSETC('TEXT_CHARACTER_3',trim(ctitle3))
      CALL PSETC('TEXT_CHARACTER_4',trim(ctitle4))
 
      CALL PSETI('TEXT_LINE_COUNT',5)
      CALL PSETC('TEXT_LINE_1','@TEXT_CHARACTER_1@')
      CALL PSETC('TEXT_LINE_2','@TEXT_CHARACTER_2@')
      CALL PSETC('TEXT_LINE_3','@TEXT_CHARACTER_3@')
      CALL PSETC('TEXT_LINE_4','@TEXT_CHARACTER_4@')
      CALL PSETC('TEXT_LINE_5', 'Min:   @TEXT_REAL_1@ '//&
                                '         '              //&
                                'Max:   @TEXT_REAL_2@ '//&
                                '         '              //&
                                'Mean:   @TEXT_REAL_3@')

      if (lplot_title) CALL PTEXT

! setting and plotting of X axis
!-------------------------------

  CALL PSETC('AXIS_TYPE','REGULAR')
  CALL PSETC('axis_tick_label_position','inter_tick')
  CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.40)
  if (l_lev_lat) then
    CALL PSETC('PAGE_ID_LINE','OFF')
    CALL PSETC('AXIS_GRID','ON')
    CALL PSETC('AXIS_POSITION','BOTTOM')
    CALL PSETR('AXIS_MIN_VALUE',real(xval_plot(nxvals+1)))
    CALL PSETR('AXIS_MAX_VALUE',real(xval_plot(1)))
    CALL PSETC('AXIS_ORIENTATION','HORIZONTAL')
    CALL PSETC('AXIS_TITLE_TEXT','Latitudes')
    CALL PSETR('AXIS_TICK_INTERVAL',dlat_h)
    CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',4)
    CALL PSETC('AXIS_TITLE','ON')

    CALL PSETC('AXIS_GRID','ON')
    CALL PSETC('AXIS_GRID_COLOUR','BLACK')
    CALL PSETI('AXIS_GRID_THICKNESS',1)
    CALL PSETC('AXIS_GRID_LINE_STYLE','SOLID')
  elseif (l_hov_lon) then
    CALL PSETC('PAGE_ID_LINE','OFF')
    CALL PSETC('AXIS_GRID','ON')
    CALL PSETC('AXIS_ORIENTATION','HORIZONTAL')
    CALL PSETC('AXIS_POSITION','BOTTOM')
    CALL PSETR('AXIS_MIN_VALUE',real(yval_plot(1)))
    CALL PSETR('AXIS_MAX_VALUE',real(yval_plot(nyvals+1)))
    CALL PSETC('AXIS_TITLE_TEXT','Longitudes')
    CALL PSETR('AXIS_TICK_INTERVAL',dlat_h)
    CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',4)
    CALL PSETC('AXIS_TITLE','ON')

    CALL PSETC('AXIS_GRID','ON')
    CALL PSETC('AXIS_GRID_COLOUR','BLACK')
    CALL PSETI('AXIS_GRID_THICKNESS',1)
    CALL PSETC('AXIS_GRID_LINE_STYLE','SOLID')

    CALL PSETR('AXIS_TICK_INTERVAL',4*dlat_h)
    CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',4)
  else
    CALL PSETC('AXIS_TYPE','DATE')
    CALL PSETC('axis_tick_label_position','on_tick')
    CALL PSETC('AXIS_ORIENTATION','HORIZONTAL')
    CALL PSETC('AXIS_DATE_TYPE','DAYS')
    if (ndates/(24/step) .gt. 5000 ) then
      call psetc('axis_date_type','years')
      call psetc('axis_hours_label','off')
      call psetc('axis_days_label','off')
      call psetc('axis_months_label','off')
      call psetc('axis_years_label','on')
      call psetr('axis_tick_interval',1.)
      call pseti('axis_tick_label_frequency',3)
    elseif (ndates/(24/step) .gt. 1000 ) then
      call psetc('axis_date_type','months')
      call psetc('axis_hours_label','off')
      call psetc('axis_days_label','off')
      call psetc('axis_months_label','on')
      call psetc('axis_years_label','on')
      call psetr('axis_tick_interval',1.)
      call pseti('axis_tick_label_frequency',2)
    elseif (ndates/(24/step) .gt. 720 ) then
      call psetc('axis_date_type','months')
      call psetc('axis_hours_label','off')
      call psetc('axis_days_label','off')
      call psetc('axis_months_label','on')
      call psetc('axis_years_label','on')
      call psetc('axis_years_label','on')
      call psetr('axis_tick_interval',2.)
      call pseti('axis_tick_label_frequency',4)
    elseif (ndates/(24/step) .gt. 45) then
      call psetc('axis_date_type','days')
      call psetc('axis_hours_label','off')
      call psetc('axis_days_label','number')
      call psetc('axis_months_label','on')
      call psetc('axis_years_label','on')
      call psetr('axis_tick_interval',real(ceiling(ndates/(45.*24/step))))
      call pseti('axis_tick_label_frequency',2)
    else
      call psetc('axis_date_type','days')
      call psetc('axis_hours_label','off')
      call psetc('axis_days_label','number')
      call psetc('axis_months_label','on')
      call psetc('axis_years_label','on')
      call psetr('axis_tick_interval',1.)
      call pseti('axis_tick_label_frequency',2)
    endif
    CALL PSETR('axis_days_label_height',0.4)
    CALL PSETR('axis_months_label_height',0.4)
    CALL PSETR('axis_years_label_height',0.4)
    CALL PSETC('AXIS_ORIENTATION','HORIZONTAL')
    CALL PSETC('AXIS_POSITION','BOTTOM')
    CALL PSETC('AXIS_DATE_MIN_VALUE',cstart)
    CALL PSETC('AXIS_DATE_MAX_VALUE',cend)
    CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',1)

    CALL PSETC('AXIS_TICK','ON')
    CALL PSETC('AXIS_TICK_LABEL_FIRST','ON')
    CALL PSETC('AXIS_TITLE','ON')
    CALL PSETC('AXIS_TITLE_TEXT','Time')
    CALL PSETI ('AXIS_LINE_THICKNESS',1)

    CALL PSETC('AXIS_LINE','ON')
    CALL PSETI('AXIS_LINE_THICKNESS',4)
    CALL PSETI('AXIS_TICK_THICKNESS',4)
    CALL PSETC('AXIS_TITLE','OFF')
    CALL PSETC('AXIS_GRID','ON')
  endif
  CALL PSETC('AXIS_TICK_LABEL','ON')
  CALL PSETC ('AXIS_TICK_LABEL_TYPE','NUMBER')
  CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.40)
  CALL PAXIS

! setting and plotting of y left axis
! (right axis is plotted after field because of griding lines
!-------------------------------------------------------------

  CALL PSETC('PAGE_ID_LINE','OFF')
  CALL PSETC('AXIS_ORIENTATION','VERTICAL')
  CALL PSETC('AXIS_POSITION','LEFT')

! Levels are in Km (not hPa)
!-------------------------------------------------------
   CALL PSETR('AXIS_TITLE_HEIGHT',0.5)
   CALL PSETC('axis_tick_label_position','inter_tick')
   IF ( .not.l_hov_lat .and. .not.l_hov_lon  .and. (trim(mode) == 'iasi' .OR. trim(mode) == 'airs') ) THEN
     CALL PSETC('AXIS_TYPE','REGULAR')
     CALL PSETR('AXIS_MAX_VALUE',yval_plot(nyvals+1))
     CALL PSETR('AXIS_MIN_VALUE',yval_plot(1))
     CALL PSETC('AXIS_TITLE_TEXT','Channels')
     call psetc('AXIS_TICK_LABEL_FORMAT','(I4)')
   ELSEIF (.not.l_hov_lat .and. .not.l_hov_lon  .and. index(mode,'gpsro') .ge. 1) THEN
     CALL PSETC('AXIS_TYPE','REGULAR')
     CALL PSETR('AXIS_MAX_VALUE',yval_plot(nyvals+1))
     CALL PSETR('AXIS_MIN_VALUE',yval_plot(1))
     CALL PSETC('AXIS_TITLE_TEXT','Impact height (Km)')
   ELSEIF (.not.l_hov_lat .and. .not.l_hov_lon  .and. trim(mode) == 'windspeed') THEN
     CALL PSETC('AXIS_TYPE','REGULAR')
     CALL PSETR('AXIS_MIN_VALUE',yval_plot(nyvals+1))
     CALL PSETR('AXIS_MAX_VALUE',yval_plot(1))
     CALL PSETC('AXIS_TITLE_TEXT','Pressure (hPa)')
     CALL PSETC('axis_tick_label_position','inter_tick')
   ELSEIF (.not.l_hov_lat .and. .not.l_hov_lon ) then
     CALL PSETC('AXIS_TYPE','REGULAR')
     CALL PSETR('AXIS_MAX_VALUE',yval_plot(nyvals+1))
     CALL PSETR('AXIS_MIN_VALUE',yval_plot(1))
     CALL PSETC('AXIS_TITLE_TEXT','Channels index')
   ELSEIF (l_hov_lon ) then
     CALL PSETC('axis_tick_label_position','on_tick')
     CALL PSETC('AXIS_DATE_TYPE','DAYS')
     CALL PSETC('AXIS_TYPE','DATE')
     if ( nxvals .gt. 600 ) then
       CALL PSETR('AXIS_TICK_INTERVAL',10.0)
     elseif ( nxvals .gt. 300 ) then
       CALL PSETR('AXIS_TICK_INTERVAL',3.0)
     else
       CALL PSETR('AXIS_TICK_INTERVAL',2.0)
     endif
     CALL PSETC('AXIS_HOURS_LABEL','OFF')
     CALL PSETC('AXIS_YEARS_LABEL','OFF')
     CALL PSETC('AXIS_DAYS_LABEL','ON')
     CALL PSETC('AXIS_DAYS_LABEL','NUMBER')
     CALL PSETC('axis_months_label','ON')
     CALL PSETR('axis_days_label_height',0.4)
     CALL PSETR('axis_months_label_height',0.4)
     CALL PSETC('AXIS_GRID','ON')
     CALL PSETC('AXIS_DATE_MIN_VALUE',cstart)
     CALL PSETC('AXIS_DATE_MAX_VALUE',cend)
     CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',1)

     CALL PSETC('AXIS_TICK','ON')
     CALL PSETC('AXIS_TICK_LABEL_FIRST','ON')
     CALL PSETC('AXIS_TITLE','ON')
     CALL PSETI ('AXIS_LINE_THICKNESS',1)

     CALL PSETC('AXIS_LINE','ON')
     CALL PSETI('AXIS_LINE_THICKNESS',4)
     CALL PSETI('AXIS_TICK_THICKNESS',4)
     CALL PSETC('AXIS_TITLE','OFF')
     CALL PSETR('AXIS_DAYS_LABEL_HEIGHT',0.30)
     CALL PSETC('AXIS_GRID','ON')
     CALL PSETC('AXIS_TITLE_TEXT','Time')
   ELSE
     CALL PSETC('AXIS_TYPE','REGULAR')
     CALL PSETR('AXIS_MIN_VALUE',real(yval_plot(nyvals+1)))
     CALL PSETR('AXIS_MAX_VALUE',real(yval_plot(1)))
     CALL PSETC('AXIS_TITLE_TEXT',trim(cyaxis))
   ENDIF

   IF (.not.l_hov_lat .and. .not.l_hov_lon .and. (trim(mode) == 'iasi' .OR. &
               &  trim(mode) == 'airs' .OR. trim(mode) == 'windspeed') ) THEN
        CALL PSETC ('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
        CALL PSET1C('AXIS_TICK_LABEL_LIST',yval_plot_chan, nyvals+1)
        call psetc('AXIS_TICK_LABEL_FORMAT','(I4)')
        CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.40)
        CALL PSETC('AXIS_TICK_LABEL_FIRST','OFF')
   ELSEIF (.not. l_hov_lon) then
        CALL PSETC('AXIS_TICK_LABEL_FIRST','ON')
        CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.40)
        CALL PSETC('AXIS_TICK_LABEL_FIRST','OFF')
   ENDIF
  
   IF(l_hov_lat) THEN
        CALL PSETR('AXIS_TICK_INTERVAL',dlat_h)
        CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',4)
   ENDIF

   IF(.not.l_hov_lat .and. .not.l_hov_lon .and. trim(mode) == 'windspeed') THEN
        zpres=abs(yval_plot(nyvals)-yval_plot(1))/20.
        CALL PSETR('AXIS_TICK_INTERVAL',zpres)
        CALL PSETR('AXIS_TICK_INTERVAL',1.)
        CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',1)
   elseif (.not.l_hov_lat .and. .not.l_hov_lon) then
        CALL PSETR('AXIS_TICK_INTERVAL',1.)
        CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',2)
   ENDIF

   CALL PSETC('AXIS_TITLE','ON')

   CALL PSETC('AXIS_GRID','ON')
   CALL PSETC('AXIS_GRID_COLOUR','BLACK')
   CALL PSETI('AXIS_GRID_THICKNESS',1)
   CALL PSETC('AXIS_GRID_LINE_STYLE','SOLID')

   CALL PAXIS

! plot field
!-----------
      CALL PSETC('INPUT_FIELD_ORGANIZATION','REGULAR')
      if (l_hov_lon) then
        call pset2r('INPUT_FIELD',array,nyvals,nxvals)
      else
        call pset2r('INPUT_FIELD',array_h,nxvals,nyvals)
      endif

      if (l_lev_lat) then
        nsec=nxvals
        call psetr('input_field_initial_x', xval_plot(1))
        call psetr('input_field_final_x', xval_plot(nxvals))
        call psetr('input_field_x_step', dlat_h)
      elseif (l_hov_lon) then
        call psetr('input_field_initial_x', yval_plot(1))
        call psetr('input_field_final_x', yval_plot(nyvals))
        call psetr('input_field_x_step', dlat_h)
      else
        nsec=nxvals*step*3600
        call psetr('input_field_initial_x', 0.)
        call psetr('input_field_final_x', nsec)
        call psetr('input_field_x_step', 1.)
      endif

      if (l_lev_lat) then
        call psetr('input_field_initial_y', yval_plot(1))
        call psetr('input_field_final_y', yval_plot(nyvals))
      elseif (l_hov_lon) then
        nsec=nxvals*step*3600
        call psetr('input_field_initial_y', 0.)
        call psetr('input_field_final_y', nsec)
        call psetr('input_field_y_step', 1.)
      elseif (.not.l_hov_lat) then
        call psetr('input_field_initial_y', yval_plot(1))
        call psetr('input_field_final_y', yval_plot(nyvals))
      else 
        call psetr('input_field_initial_y',zgrnorth)
        call psetr('input_field_final_y',zgrsouth)
      endif

      CALL PSETC('CONTOUR_SHADE','ON')           
      CALL PSETC('CONTOUR','OFF')           
      CALL PSETC('CONTOUR_HILO','OFF')           
      CALL PSETC('CONTOUR_SHADE_TECHNIQUE','CELL_SHADING')
      if (lgridshading) CALL PSETC('CONTOUR_SHADE_TECHNIQUE','GRID_SHADING')
      CALL PSETC('CONTOUR_METHOD','LINEAR')
      CALL PSETC('contour_grid_shading_position','bottom_left')
      CALL PSETC('CONTOUR_SHADE_METHOD','AREA_FILL')
      CALL PSETC('CONTOUR_LEVEL_SELECTION_TYPE','LEVEL_LIST')          

      if ( zmax2 == miss_val .and. zmin2 == miss_val) then
         zmax2= 5.
         zmin2=-5.
      endif
      IF ((cmin == -99. .and. cint == -99.)) THEN
         if ( zmax1 .gt. 0. .and. zmin1 .lt. 0.) then
            cint=-1*zmin1/(floor(ncolours/2.)+1.)
            DO level=floor(ncolours/2.)-1,1,-1
              levels(level)=-cint*(floor(ncolours/2.)-level)
            ENDDO
            DO level=2+floor(ncolours/2.),ncolours
              levels(level)=cint*(level-1-floor(ncolours/2.))
            ENDDO
            levels(1)=min(zmin2,levels(1))
            levels(ncolours)=max(zmax2,levels(ncolours))
            levels(floor(ncolours/2.))=-0.0001
            levels(floor(ncolours/2.)+1)=0.0001
            colours(floor(ncolours/2.))='white'
            CALL PSET1R('CONTOUR_LEVEL_LIST', levels, ncolours)
            CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
            CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',colours,ncolours)
            CALL PSETC('LEGEND_TEXT_FORMAT','(f7.2)')
            if (cint .lt. 0.01) CALL PSETC('LEGEND_TEXT_FORMAT','(f9.4)')
            if (cint .gt. 1000) CALL PSETC('LEGEND_TEXT_FORMAT','(I6)')
            CALL PSETR('contour_reference_level',0.05)
         else
           cint=(zmax1-zmin1)/real(ncolours)
           DO level=1,ncolours
              levels(level)=zmin1+cint*(level-1)
           ENDDO
           levels(ncolours)=max(zmax2,levels(ncolours))
           levels(1)=min(zmin2,levels(1))
           CALL PSET1R('CONTOUR_LEVEL_LIST', levels, ncolours)
           CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
           CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',colours,ncolours)
           CALL PSETC('LEGEND_TEXT_FORMAT','(f7.2)')
           if (cint .lt. 0.01) CALL PSETC('LEGEND_TEXT_FORMAT','(f9.4)')
           if (cint .gt. 1000) CALL PSETC('LEGEND_TEXT_FORMAT','(I6)')
         endif
         CALL PCONT
      ELSEIF (cmin == -99.) THEN
         DO level=1,ncolours
             levels(level)=(-cint*10.0)+((level-1)*cint)
         ENDDO
         if (lplot_outl) then
          levels(1)=min(zmin2,levels(1))
          levels(ncolours)=max(zmax2,levels(ncolours))
         endif
         CALL PSET1R('CONTOUR_LEVEL_LIST', levels, ncolours)
         CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',colours,ncolours)
         CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
         CALL PSETC ('LEGEND_DISPLAY_TYPE','CONTINUOUS')
         CALL PSETC('LEGEND_TEXT_FORMAT','(f7.2)')
         if (cint .lt. 0.01) CALL PSETC('LEGEND_TEXT_FORMAT','(f9.4)')
         if (cint .gt. 1000) CALL PSETC('LEGEND_TEXT_FORMAT','(I6)')
         CALL PCONT
      ELSE
         DO level=1,ncolours
            levels(level)=cmin+cint*(level-1)
         ENDDO
         levels(1)=min(zmin2,levels(1))
         levels(ncolours)=max(zmax2,levels(ncolours))
         CALL PSET1R('CONTOUR_LEVEL_LIST', levels, ncolours)
         CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST', colours, ncolours)    
         CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD', 'LIST')
         CALL PSETC ('LEGEND_DISPLAY_TYPE','CONTINUOUS')
         CALL PSETC('LEGEND_TEXT_FORMAT','(f6.2)')
         CALL PSETC('LEGEND_TEXT_FORMAT','(f7.2)')
         if (cint .lt. 0.01) CALL PSETC('LEGEND_TEXT_FORMAT','(f9.4)')
         if (cint .gt. 1000) CALL PSETC('LEGEND_TEXT_FORMAT','(I6)')
         CALL PCONT
      ENDIF

! setting and plotting of right y-axis
!-------------------------------------

      if (.not.l_hov_lon) then
        CALL PSETC('PAGE_ID_LINE','OFF')
        CALL PSETC('AXIS_ORIENTATION','VERTICAL')
        CALL PSETC('AXIS_TYPE','REGULAR')
        call psetc('AXIS_POSITION','RIGHT')
!-------------------------------------------------------      

        IF (.not.l_hov_lat .and. (trim(MODE) == 'iasi' .OR. trim(MODE) == 'airs') ) THEN
          CALL PSETR('AXIS_MAX_VALUE',yval_plot(nyvals+1))
          CALL PSETR('AXIS_MIN_VALUE',yval_plot(1))
          CALL PSETC ('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
          CALL PSET1C('AXIS_TICK_LABEL_LIST',yval_plot_chan_Idx, nyvals+1)
          call psetc('AXIS_TICK_LABEL_FORMAT','(I4)')
          CALL PSETC('AXIS_TITLE_TEXT','Channels Number                                                                      .')
        ELSEIF (.not.l_hov_lat)  THEN
          CALL PSETR('AXIS_MAX_VALUE',yval_plot(nyvals+1))
          CALL PSETR('AXIS_MIN_VALUE',yval_plot(1))
        ELSE
          CALL PSETR('AXIS_MIN_VALUE',yval_plot(nyvals+1))
          CALL PSETR('AXIS_MAX_VALUE',yval_plot(1))
        ENDIF

        IF (.not.l_hov_lat .and. (trim(MODE) == 'iasi' .OR. trim(MODE) == 'airs') ) THEN
          CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.40)
          CALL PSETC('AXIS_TICK_LABEL_FIRST','ON')
          CALL PSETR('AXIS_TICK_INTERVAL',1.)
          CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',2)
          CALL PSETC('AXIS_TITLE','ON')
        ELSEIF(l_hov_lat) THEN
          CALL PSETR('AXIS_TICK_INTERVAL',dlat_h)
          CALL PSETI('AXIS_TICK_LABEL_FREQUENCY',4)
        ELSE
          CALL PSETR('AXIS_TICK_LABEL_HEIGHT',0.40)
          CALL PSETC('AXIS_TICK_LABEL_FIRST','OFF')
          CALL PSETC('AXIS_TITLE','OFF')
          CALL PSETC('AXIS_TICK_LABEL','OFF')
        ENDIF
        CALL PAXIS
      endif

! set new page
      CALL PNEW('PAGE')

 ENDDO


      RETURN
      END SUBROUTINE mag_hov

END PROGRAM sat_hov_plot
