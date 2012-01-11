PROGRAM obstat_geo_plot
!
! DESCRIPTION
! -----------
!  Produce geographical maps of statistics from obstat gridded statistics in GRIB2
!
! INTERFACE
! ---------
!  Satndalone program using namelist
!
! EXTERNALS
! ---------
!  GRIB_API
!
! MODIFICATION
! ------------
!
! M. DAHOUI        ECMWF         200906          *Original based on satmon sat_geo_plot.F90*

  use grib_api
  use mod_obstat_plot
  use string_utility

  implicit none

  integer, parameter  :: &
    maxfields=15        ,&! maximum number of fileds to plot
    maxflag=15          ,&! maximum number of flags to plot
    maxfov=1            ,&! maximum number of FOVs to plot
    maxchan=366           ! maximum channels to plot

  integer             :: &
    nfields             ,&! number of fields to plot
    nflag               ,&! number of flags to plot
    nfile               ,&! number of input files (max=2)
    nsat                ,&! number of satellites to merge
    ncol                ,&! number of input colours
    nuser_items         ,&! number of user defined items
    nuser_flags         ,&! number of user defined flags
    isel_flag(maxflag)=0,&! list of flags to plot
    nselect             ,&! number of channels/levels to treat
    date_start          ,&! first date to plot
    date_end            ,&! last date to plot
    date_ed             ,&! last date to plot
    delt                ,&! time step to consider
    nhours=0            ,&! number of hours to be considered
    hours(24)           ,&! list of hours to be considered
    isel_chan(maxchan)=0,&! list of channels/levels to treat
    isel_fov(maxfov)=-1   ! list of FOVs to treat

  integer :: orbitmode=0  ! descending/Ascending (setting/rising RO) plotting

  real    :: fovsize      ! size of the viewing angle intervals

  integer             :: &
    satellite           ,&! satellite to treat
    chan_index          ,&! index of array position ('airs') or ichan (the rest)
    stream              ,&! data stream
    sensor                ! instrument to treat

  integer             ::  &
    yy,mm,dd,hh          ,&! start date
    yy1,mm1,dd1,hh1      ,&! start date
    yy2,mm2,dd2,hh2      ,&! end date
    dtime,ndates,delt_gr ,&
    iyymmddhh,iyymmddhh_s,&
    iyymmddhh_e

! local variables
  integer             :: nrlat, nrlon, nbrpts, ilat, ilon
  integer             :: ilat1, ilat2, ilon1, ilon2
  integer             :: i,ii,jj,flag,ich,ifov,ip
  integer             :: ifile,igrib,it,ict,ig,iret,ivar
  integer             :: iflag_gr, ichan_gr, ichan2_gr,ichan
  integer             :: iphase_gr, iphase, iscan
  integer             :: iflag,jf,f,jff,level
  integer             :: itime, ihour, idate, count_t(2)
  integer             :: nsats, isat, ichan1
  integer             :: nchannels, ncolours
  integer             :: idx_nbr, idx_bcor, idx_fgdep, idx_andep ,&! fields indexes
                         idx_fg, idx_an, idx_obs,idx_fgdep_bcor  ,&!
                         idx_andep_bcor
  integer,allocatable :: fields_idx(:)
  integer, allocatable:: times_in(:,:), isats(:)

  real                :: pres_t(maxchan), pres_b(maxchan)          ! top and bottom pressure (from the namelist)
  real                :: pres_bb, pres_tt                          ! top and bottom pressure
  real                :: dotsize=1.
  real                :: &                                         ! area limits
    zglat, zglon        ,&
    zgrnorth,zgrsouth   ,&
    zgrwest, zgreast    ,& 
    zzz
  real                :: &                           ! values max, min and mean
    zmin,zmax,zmean     ,&                           ! used for the plotting 
    zmin2,zmax2,zmean2      
  real                :: miss_val=9999.              ! grib missing value
  real, allocatable   :: array_data(:,:,:,:,:,:,:)   ! Array holding the statistics      
  real, allocatable   :: array2_data(:,:,:,:,:,:,:)  ! Additional array holding the statistics (used to merge stats)     
  real, allocatable   :: landsea_mask(:)             ! Land sea mask
  real, allocatable   ::      &    
    ndata(:,:)               ,&! number of data per grid box (needed for calculating means)
    array(:,:)               ,&! all data fields as (lat,lon)
    array2(:,:)              ,&! second data holder as (lat,lon), used in case of orbit merging
    ndata_plot(:,:)          ,&! all data fields as (lat,lon)
    array_plot(:,:)          ,&! all data fields as (lat,lon)
    array_plot_s(:,:)          ! all data fields
  real, allocatable   :: zrms(:)

  real                ::      &
    cint_1(maxchan)=-99.     ,&! contour interval (for field 1)
    cint_2(maxchan)=-99.     ,&! contour interval (for field 2)
    cint_3(maxchan)=-99.     ,&! contour interval (for field 3)
    cint_4(maxchan)=-99.     ,&! contour interval (for field 4)
    cint_5(maxchan)=-99.     ,&! contour interval (for field 5)
    cint_6(maxchan)=-99.     ,&! contour interval (for field 6)
    cint_7(maxchan)=-99.     ,&! contour interval (for field 7)
    cint_8(maxchan)=-99.     ,&! contour interval (for field 8)
    cint_9(maxchan)=-99.     ,&! contour interval (for field 9)
    cint_10(maxchan)=-99.    ,&! contour interval (for field 10)
    cmin_1(maxchan)=-99.     ,&! minimum value for field 1 (=-99. if +/- plot)
    cmin_2(maxchan)=-99.     ,&! minimum value for field 2 (=-99. if +/- plot)
    cmin_3(maxchan)=-99.     ,&! minimum value for field 3 (=-99. if +/- plot)
    cmin_4(maxchan)=-99.     ,&! minimum value for field 4 (=-99. if +/- plot)
    cmin_5(maxchan)=-99.     ,&! minimum value for field 5 (=-99. if +/- plot)
    cmin_6(maxchan)=-99.     ,&! minimum value for field 6 (=-99. if +/- plot)
    cmin_7(maxchan)=-99.     ,&! minimum value for field 7 (=-99. if +/- plot)
    cmin_8(maxchan)=-99.     ,&! minimum value for field 8 (=-99. if +/- plot)
    cmin_9(maxchan)=-99.     ,&! minimum value for field 9 (=-99. if +/- plot)
    cmin_10(maxchan)=-99.    ,&! minimum value for field 10 (=-99. if +/- plot)
    cint=0.5                 ,&! contour interval
    cmin=-99.                ,&! minimal value  (=-99. if +/- plot)
    cmax                     ,&! maximum value used to auto-calculate cint 
    offset(maxfields)=0.     ,&! offset for each field
    fac(maxfields)=1.        ,&        ! scaling factor for plotting
    anwlon,aselon,anwlat     ,&! selected geo area
    aselat                     ! selected geo area
  real, dimension(30) :: levels

  character (LEN=240):: &
    mode         ,&! data type mode
    mode_title   ,&! data type mode
    file_gr(2)=""   ,&! input GRIB file 
    cfieldname(maxfields)=" "  ,&! selected fields
    cuser_items(maxfields)=" " ,&! selected user defined items
    cuser_flags(maxflag)=" "   ,&! selected user defined flags
    projection , &
    hemisphere

! string variables used to build titles
  character (LEN=80) :: ctitle="",ctitle1="", ctitle2="",&!
                        ctitle3="",ctitle4="",ctext=" " ,&!
                        ctext_h=" ",ctext_fov=" ",cpres=""
  character (LEN=13) :: cdate_start=" ", cdate_end=" "
  character (LEN=7)  :: ctop=" ",cbot=" ", chan_suffix
  character (LEN=10) :: ctem
  character (LEN=3)  :: cgroupstat
  character (LEN=240):: chour="HOUR= ALL"
  character (LEN=4)  :: clev=" "
  character (LEN=40) :: cflag(maxflag)=" "
  character (LEN=50) :: cdummy=" ", cdummy2=" ", cvar
  character (LEN=80) :: ctitle_part1="", ctitle_part2="", ctitle_part3="", ctitle_part4="", ctitle_part5=""
  character (len=40) :: csens(2)="", csat(2)="", cexpver(2)="", cstreams(2)=""
  character (len=40) :: cselect
  character (LEN=80) :: y_tit=" "
  character (LEN=80) :: unit=" "
  character(LEN=20)  :: colours1(22),colours2(22),colours(22)

  logical            :: lonegrib=.false.      ! swich to indicate if only one grib is to be handled
  logical            :: lct, ltstart, ltend   ! useful for parsing grib dates
  logical            :: plot_land=.true.      ! plot/hide land statistics
  logical            :: plot_only_land        ! plot/hide land statistics
  logical            :: plot_only_sea         ! plot/hide sea statistics
  logical            :: llpress=.false.       ! vertical coordinate as pressure
  logical            :: lsubstract=.false.    ! comparison of two datasets
  logical            :: autoscale=.false.     ! enable/disable autoscaling
  logical            :: plot_geo_sum=.false.  ! .T. plot not normalized values
  logical            :: lplot_outl=.true.     ! .T. show in the scale the real minimum and maximum
  logical            :: plot_title=.true.     ! .T. plot titles
  logical            :: ldata(2), lhour
  logical            :: lmerge_orbit=.false.  ! .T. merge statistics to produce global statistics 
  logical,allocatable:: mask_lonlat(:,:)
  logical            :: lplot_fields(maxfields) ! internal switch to plot only what was requested through the namelist
  logical            :: l_smooth=.true.         ! Smoothing of statistics
  logical            :: lgridshading=.false.    ! Magics++ grid shading
  logical            :: lnorm=.false. ! normalised statistics
  logical            :: lplot_normalized=.true.

  logical            :: l_bias, l_stdv(maxfields)=.false., l_rms(maxfields)=.false.


! NAMELIST
  namelist /input/mode,sensor,file_gr,ctitle1,ctitle2,ctitle3,ctitle4,nsat,cgroupstat
  namelist /selection/nselect,isel_chan,nflag,isel_flag,nfields,cfieldname,nuser_items,cuser_items,&
            nuser_flags,cuser_flags,pres_t,pres_b,isel_fov,fovsize,orbitmode,plot_geo_sum
  namelist /dates/date_start,date_end,delt,nhours,hours
  namelist /plot/anwlon,aselon,anwlat,aselat,cint_1,cmin_1,&
            cint_2, cmin_2,cint_3,cmin_3,cint_4,cmin_4,cint_5,cmin_5,cint_6,cmin_6,&
            cint_7,cmin_7,cint_8,cmin_8,cint_9,cmin_9,ncol,colours,fac,offset,dotsize,&
            projection,hemisphere,y_tit,l_smooth,autoscale,plot_title,lgridshading,lplot_outl,&
            plot_only_land,plot_only_sea
  
! Default colours
  data colours2 /"RGB(0.45,0.64,1.)","RGB(0.47,0.80,1.)","RGB(0.49,0.95,1.)",&
                 "RGB(0.51,1.,0.92)","RGB(0.53,1.,0.8)","RGB(0.55,1.,0.68)",&
                 "RGB(0.57,1.,0.58)","RGB(0.69,1.,0.59)","RGB(0.82,1.,0.61)",&
                 "RGB(0.93,1.,0.63)","RGB(  1.,0.97,0.65)","RGB(  1.,0.89,0.67)",&
                 "RGB(1.,0.82,0.57)","RGB(1.,0.75,0.47)","RGB(0.99,0.67,0.37)",&
                 "RGB(0.98,0.58,0.27)","RGB(0.98,0.47,0.17)","RGB(0.97,0.36,0.07)",&
                 "RGB(0.91,0.26,0.03)","RGB(0.81,0.19,0.03)","RGB(0.70,0.13,0.03)",&
                 "RGB(0.6,0.08,0.03)"/
 
!-------------------------------------------------------------------------------
! Begin program sat_geo_plot
!-------------------------------------------------------------------------------
 PRINT*,'BEGIN of sat_geo_plot.f90'

!-------------------------------------------------------------------------------
! Section 1: Read namelist input parameters
!-------------------------------------------------------------------------------
  read(*,input,end=10)
10 continue

  read(*,selection,end=13)
13 continue

  read(*,dates,end=12)
12 continue

  read(*,plot,end=14)
14 continue

  fac(maxfields)=1.  ! temporary

  mode=strlowcase(mode)
  if (sensor == 999 .or. index(mode,'gpsro') .ge. 1)  lgridshading=.true.  ! Apply gridshading for gpsro as data are sparse

  isel_fov(1)=int(isel_fov(1)*fovsize)

! renaming of field names
  do jf=1, nfields
   if (cfieldname(jf) == 'fg_dep') cfieldname(jf)='fgdep'
   if (cfieldname(jf) == 'an_dep') cfieldname(jf)='andep'
   if (cfieldname(jf) == 'fg_dep_stdv') cfieldname(jf)='fgdep_stdv'
   if (cfieldname(jf) == 'fg_dep_rms') cfieldname(jf)='fgdep_rms'
   if (cfieldname(jf) == 'an_dep_stdv') cfieldname(jf)='andep_stdv'
   if (cfieldname(jf) == 'an_dep_rms') cfieldname(jf)='andep_rms'
   if (cfieldname(jf) == 'fg_dep_bcor') cfieldname(jf)='fgdep_bcor'
   if (cfieldname(jf) == 'an_dep_bcor') cfieldname(jf)='andep_bcor'
  enddo
! Index and re-order requested fields
! for each stdv field, the bias field is mandatory
! the number field is mandatory
  allocate(fields_idx(nfields))
  idx_bcor=-1
  idx_fgdep=-1
  idx_andep=-1
  idx_fgdep_bcor=-1
  idx_andep_bcor=-1
  idx_fg=-1
  idx_an=-1
  idx_obs=-1
  lplot_fields(:)=.false.  
  do jf=1, nfields
   lplot_fields(jf)=.true.
   if (index(cfieldname(jf),'stdv') .gt. 1) then
     cdummy=cfieldname(jf)(1:len(trim(cfieldname(jf)))-5)
     l_stdv(jf)=.true.
     l_bias=.false.
     do jff=1, nfields
        if (cfieldname(jff) == cdummy) then
          l_bias=.true.
          fields_idx(jf)=jff
        endif
     enddo
     if (.not.l_bias) then
        nfields=nfields+1
        cfieldname(nfields)=cdummy
        fields_idx(jf)=nfields
     endif
   elseif (index(cfieldname(jf),'rms') .gt. 1) then
     cdummy=cfieldname(jf)(1:len(trim(cfieldname(jf)))-4)
     l_rms(jf)=.true.
     l_bias=.false.
     do jff=1, nfields
        if (cfieldname(jff) == cdummy) then
          l_bias=.true.
          fields_idx(jf)=jff
        endif
     enddo
     if (.not.l_bias) then
        nfields=nfields+1
        cfieldname(nfields)=cdummy
        fields_idx(jf)=nfields
     endif
   endif
  enddo
  if (.not.any(cfieldname=='number')) then
    nfields=nfields+1
    cfieldname(nfields)='number'
    if (nfields .gt. 2) lplot_fields(nfields)=.true.
  endif
  do jf=1, nfields
    if (cfieldname(jf) == 'number' ) idx_nbr=jf
    if (cfieldname(jf) == 'bcor' ) idx_bcor=jf
    if (cfieldname(jf) == 'fgdep' ) idx_fgdep=jf
    if (cfieldname(jf) == 'andep' ) idx_andep=jf
    if (cfieldname(jf) == 'fgdep_bcor' ) idx_fgdep_bcor=jf
    if (cfieldname(jf) == 'andep_bcor' ) idx_andep_bcor=jf
    if (cfieldname(jf) == 'fg' ) idx_fg=jf
    if (cfieldname(jf) == 'an' ) idx_an=jf
    if (cfieldname(jf) == 'obs' ) idx_obs=jf
  enddo
  if (idx_fgdep_bcor .ne. -1 .and. idx_fgdep == -1 ) then
     nfields=nfields+1
     cfieldname(nfields)='fgdep'
     idx_fgdep=nfields
  endif
  if (idx_andep_bcor .ne. -1 .and. idx_andep == -1 ) then
     nfields=nfields+1
     cfieldname(nfields)='andep'
     idx_andep=nfields
  endif
  if ((idx_fgdep_bcor .ne. -1 .or. idx_andep_bcor .ne. -1) .and. idx_bcor == -1 ) then
     nfields=nfields+1
     cfieldname(nfields)='bcor'
     idx_bcor=nfields
  endif
  if ((idx_fg .ne. -1 .or. idx_an .ne. -1) .and. idx_obs == -1 ) then
     nfields=nfields+1
     cfieldname(nfields)='obs'
     idx_obs=nfields
  endif
  if ((idx_fg .ne. -1) .and. idx_fgdep == -1 ) then
     nfields=nfields+1
     cfieldname(nfields)='fgdep'
     idx_fgdep=nfields
  endif
  if ((idx_an .ne. -1) .and. idx_andep == -1 ) then
     nfields=nfields+1
     cfieldname(nfields)='andep'
     idx_andep=nfields
  endif

  nfile=1
  lsubstract=.false.
  if (trim(file_gr(2)) /= 'none' .and. trim(file_gr(2)) /= '') then
    nfile=2
    lsubstract=.true.
  endif

! Section 2: Read the data
!-------------------------------------------------------------------------------
!-------------------------------------------------------------------------------
! Section 2a: Check if a composed field is requested and retain position
!             for fields in data array
!-------------------------------------------------------------------------------

!-------------------------------------------------------------------------------
! Section 1b: Set times
!-------------------------------------------------------------------------------
  yy1=date_start/1000000
  mm1=(date_start - yy1*1000000)/10000
  dd1=(date_start - yy1*1000000 - mm1*10000)/100
  hh1=date_start - yy1*1000000 - mm1*10000 - dd1*100
  yy2=date_end/1000000
  mm2=(date_end - yy2*1000000)/10000
  dd2=(date_end - yy2*1000000 - mm2*10000)/100
  hh2=date_end - yy2*1000000 - mm2*10000 - dd2*100
  CALL HOURDIFF(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dtime,iret)
  IF (iret /= 0) THEN
     PRINT *,'SAT_GEO_PLOT: ERROR in HOURDIFF, date1/2 :',yy1,mm1,dd1,hh1,yy2,mm2,dd2,hh2
     CALL EXIT(1)
  ENDIF
  ndates=dtime/delt + 1 
  write(*,*) 'Plot geo from/to ',date_start,' ',date_end, &
          ' with ',ndates,' time steps'

!-------------------------------------------------------------------------------
! Section 2b: Read the data
!-------------------------------------------------------------------------------

  allocate(times_in(nfile,ndates))
  allocate(isats(nsat))
  ldata(:)=.false.


  loopfile:do ig=1, nfile   ! loop through input grib files

!   First check if data are normalized or not
    call grib_open_file(ifile,file_gr(ig),'r')
    call grib_new_from_file(ifile,igrib, iret)
    LOOP1: DO WHILE (iret /= GRIB_END_OF_FILE)
     call grib_get(igrib,'observationDiagnostic',ivar)
     if ( ivar == 199 .or. ivar == 198 .or. ivar == 197 ) then
       if (ivar == 197) ndates=24/delt
       if (ivar == 197) lonegrib=.true.
       exit LOOP1
     endif
     call grib_release(igrib)
     call grib_new_from_file(ifile,igrib, iret)
    end do LOOP1
    call grib_close_file(ifile)
    ndates=ndates+1

!   Open the grib file for data reading
    call grib_open_file(ifile,file_gr(ig),'r')
    call grib_new_from_file(ifile,igrib, iret)

    count_t(ig)=1
    ict=1
    lct=.false.
    isats(:)=-1
    nsats=1
    loopidx: DO WHILE (iret /= GRIB_END_OF_FILE)
      lhour=.false.
      call grib_get(igrib,'dataDate',idate)
      call grib_get(igrib,'dataTime',itime)

      call grib_get(igrib,'yearOfEndOfOverallTimeInterval',yy)
      call grib_get(igrib,'monthOfEndOfOverallTimeInterval',mm)
      call grib_get(igrib,'dayOfEndOfOverallTimeInterval',dd)
      call grib_get(igrib,'hourOfEndOfOverallTimeInterval',hh)

      iyymmddhh=(idate*100)+itime/100
      iyymmddhh_s=iyymmddhh
      iyymmddhh_e=(yy*1000000)+(mm*10000)+(dd*100)+hh
      if (nhours == 0 ) lhour=.true.
      if (nhours .gt. 0 .and. any(hours == itime/100)) lhour=.true. 

      if ( (iyymmddhh_s .ge. date_start .and. iyymmddhh .le. date_end .and. lhour) .or. (lonegrib .and. lhour) ) then
        call grib_get(igrib,'yearOfEndOfOverallTimeInterval',yy)
        call grib_get(igrib,'monthOfEndOfOverallTimeInterval',mm)
        call grib_get(igrib,'dayOfEndOfOverallTimeInterval',dd)
        call grib_get(igrib,'hourOfEndOfOverallTimeInterval',hh)
        iyymmddhh_e=max(iyymmddhh_e,yy*1000000+mm*10000+dd*100+hh)

        if ( count_t(ig) == 1 ) then
          times_in(ig,count_t(ig))=iyymmddhh
          count_t(ig)=count_t(ig)+1
          date_start=iyymmddhh
        else
          lct=.false.
          looptime1: do it=1, count_t(ig)
            if ( iyymmddhh == times_in(ig,it) ) then
               ict=it
               lct=.true.
               exit looptime1
            endif
          enddo looptime1
          if (.not.lct) then
             times_in(ig,count_t(ig))=iyymmddhh
             ict=count_t(ig)
             count_t(ig)=count_t(ig)+1
          endif
        endif
        date_ed=iyymmddhh_e

        call grib_get(igrib,'observationDiagnostic',ivar)
        call grib_get_string(igrib,'observationDiagnostic',cvar)
        call grib_get(igrib,'dataSelection',iflag_gr)
        call grib_get(igrib,'scaledValueOfFirstFixedSurface',ichan_gr)
        call grib_get(igrib,'scaledValueOfSecondFixedSurface',ichan2_gr)
        call grib_get(igrib,'scanPosition',iscan)
        call grib_get(igrib,'phase',iphase_gr)

        if (lplot_normalized .and. index(MODE,'gpsro') .ge. 1 .and.  (ivar == 2 .or. ivar == 3)) then
          call grib_release(igrib)
          call grib_new_from_file(ifile,igrib, iret)
          cycle loopidx 
        endif

        if ( ichan2_gr /= -1) llpress=.true.   !The vertical coordinate is a pressure

        cselect=""
        call grib_get_string(igrib,'dataSelection',cselect)

        if ( cstreams(ig) == '' ) then
          call grib_get_string(igrib,'dataStream',cstreams(ig))
          call grib_get(igrib,'dataStream',stream)
          cstreams(ig)='('//trim(cstreams(ig))//')'
          if (stream == 0) cstreams(ig)='(GLOBAL)'
          if ( trim(mode)== 'windspeed' .and. stream == 1) cstreams(ig)='(DB)'
          if (stream == 255) cstreams(ig)=''
        endif

        if (trim(csat(ig)) == '')  call grib_get_string(igrib,'platform',csat(ig))
        if (trim(csens(ig)) == '' .or. nsat .gt. 1)  then
          call grib_get_string(igrib,'instrument',csens(ig))
          call grib_get(igrib,'instrument',sensor)
          call grib_get(igrib,'platform',satellite)
          if (sensor == 2002) csens(ig)="SCAT"        !temporary solution till the update of obstat GRIB definitions
          if (sensor == 2004) csens(ig)="ASCAT"       !temporary solution till the update of obstat GRIB definitions
          if (sensor == 2281) csens(ig)=""            !temporary solution till the update of obstat GRIB definitions
          if (sensor == 18) csens(ig)=""              !temporary solution till the update of obstat GRIB definitions
          if (sensor == 40) csens(ig)="MWTS"          !temporary solution till the update of obstat GRIB definitions
          if (sensor == 41) csens(ig)="MWHS"          !temporary solution till the update of obstat GRIB definitions
          if (sensor == 30) csens(ig)="WINDSAT"       !temporary solution till the update of obstat GRIB definitions
          if (satellite == 520) csat(ig)="FY-3A"      !temporary solution till the update of obstat GRIB definitions
          if (satellite == 514) csat(ig)="FY-2D"      !temporary solution till the update of obstat GRIB definitions
          if (satellite == 515) csat(ig)="FY-2E"      !temporary solution till the update of obstat GRIB definitions
          if (satellite == 722) csat(ig)="GRACE-A"    !temporary solution till the update of obstat GRIB definitions
          if (satellite == 786) csat(ig)="C-NOFS"    !temporary solution till the update of obstat GRIB definitions
          if (satellite == 820) csat(ig)="SAC-C"    !temporary solution till the update of obstat GRIB definitions
          if (satellite == 283) csat(ig)="CORIOLIS"   !temporary solution till the update of obstat GRIB definitions
          if (satellite == 42) csat(ig)="TERRA-SAR-X"   !temporary solution till the update of obstat GRIB definitions
          if (sensor == 103) csens(ig)=""       !temporary solution till the update of obstat GRIB definitions
          if (satellite == sensor) csens(ig)=""
          if ( trim(mode)== 'windspeed' .and. sensor == 2002 .and. satellite .gt. 2 ) csens(ig)="VIS"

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
        endif


        if (trim(cexpver(ig)) == '') call grib_get_string(igrib,'experimentVersionNumber', cexpver(ig))

        ! Allocate arrays holding data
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
          call grib_get(igrib,'timeIncrement',delt_gr)
          call grib_get(igrib,'phase',iphase_gr)

          if (orbitmode == 0 .and. iphase_gr /= 0 ) lmerge_orbit=.true.
          if (index(MODE,'gpsro') .ge. 1) lmerge_orbit=.false.

          allocate(array_data(nfile,nsat,nfields,nselect,nflag,nbrpts,ndates))
          if (lmerge_orbit) allocate(array2_data(nfile,nsat,nfields,nselect,nflag,nbrpts,ndates))
          allocate(landsea_mask(nbrpts))
          landsea_mask=-1.

          array_data=0.
          if (lmerge_orbit) array2_data=0.

          ! Set the data unit if not specified by the user
          if (trim(y_tit) == '[ ]') then
            call grib_get_string(igrib,'parameterUnits',y_tit)
            y_tit='['//trim(y_tit)//']'
            if ( index(MODE,'gpsro') .ge. 1 ) y_tit=''
            if ( index(MODE,'speed') .ge. 1 ) y_tit='[m/s]'
          endif
        endif
  
        flag=9999
        do iflag=1, nflag
          if (iflag_gr == isel_flag(iflag)) flag=iflag
        enddo
        ich=9999
        do ichan=1, nselect
          if (llpress) then
             if ( (ichan_gr == pres_t(ichan)) .and. (ichan2_gr == pres_b(ichan)) ) ich=ichan
          elseif ( sensor == 11 .or. sensor == 16 ) then 
             if (ichan_gr == isel_chan(ichan)) ich=ichan
          else
             if (ichan_gr == isel_chan(ichan)) ich=ichan
          endif
        enddo

        ifov=9999
        if (isel_fov(1) == 0 ) then
          ifov=1
        elseif (iscan == isel_fov(1)) then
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

        if ( flag /= 9999 .and. ich /= 9999 .and. ifov /= 9999 .and. iphase /= 9999 ) then
         if (iflag_gr .ge. 200) then
           cflag(flag)=cuser_flags(flag)
         else
           cflag(flag)=trim(cselect)
         endif
         ldata(ig)=.true.
         if (delt_gr == 999) ldata(ig)=.false.    ! in case the input is a dummy grib file


!        read land sea mask if available (the grib code of land sea mask is 84)
         if (trim(cvar) == "84" .and. landsea_mask(1) == -1) then
              call grib_get(igrib,'values',landsea_mask(:))
              if (minval(landsea_mask)==miss_val) landsea_mask=-1
         endif


         do jf=1, nfields
           cdummy='norm_'//cfieldname(jf)      ! To check if statistics are normalised e.g. for GPSRO
           if (trim(cvar) == trim(cdummy) .and. .not.lnorm) lnorm=.true.
           if ( (cfieldname(jf) == 'number') .and. (ivar == 199 .or. ivar == 198 .or. ivar == 197)) then
             if (ivar == 197) lonegrib=.true.
             if (ivar == 198) then
              PRINT*, 'The grib files are not normalized. The program will abort'
              STOP
             endif
             if (lmerge_orbit .and. iphase == 2) then
               call grib_get(igrib,'values',array2_data(ig,isat,idx_nbr,ich,flag,:,ict))
             else
               call grib_get(igrib,'values',array_data(ig,isat,idx_nbr,ich,flag,:,ict))
             endif
           elseif (trim(cvar) ==  cfieldname(jf) .or. trim(cvar) == trim(cdummy)) then
             if (lmerge_orbit .and. iphase == 2) then
               call grib_get(igrib,'values',array2_data(ig,isat,jf,ich,flag,:,ict))
             else
               call grib_get(igrib,'values',array_data(ig,isat,jf,ich,flag,:,ict))
             endif
             write(cdummy,'(I3)') ivar
!          treat the case of user defined diagnostics. The field name is simply the user assigned code
           elseif ((l_stdv(jf) .or. l_rms(jf)) .and. mod(ivar,2) == 1 ) then
             write(cdummy,'(I3)') ivar
             write(cdummy2,'(I3)') ivar-1
             cdummy2=trim(cdummy2)//"_stdv"
             if (trim(ADJUSTL(cdummy)) == trim(cvar) .and. trim(ADJUSTL(cdummy2)) == cfieldname(jf)) then
              if (lmerge_orbit .and. iphase == 2) then
                call grib_get(igrib,'values',array2_data(ig,isat,jf,ich,flag,:,ict))
              else
                call grib_get(igrib,'values',array_data(ig,isat,jf,ich,flag,:,ict))
              endif
             endif
           endif
         enddo
        endif
       endif

       call grib_release(igrib)
       call grib_new_from_file(ifile,igrib, iret)
    end do loopidx

    call grib_close_file(ifile)
    count_t(ig)=count_t(ig)-1
    nsats=nsats-1
  enddo loopfile

  if (.not.ldata(1)) then
    write (*,*)  "There is no data for the requested period in file ", ig
    write (*,*)  "Blank plot is being generated"
    zgrnorth=90.0
    zgrsouth=-90.0
    zgrwest=-180.
    zgreast=180.
    anwlon=-180.
    aselon=180.
    anwlat=90.
    aselat=-90.
    zglon=15.0
    zglat=15.0
    nrlon=24
    nrlat=12
    nbrpts=288
    array_data=miss_val
    cflag="No Data"
    autoscale=.false.
  else
    date_end=date_ed
  endif

  allocate (array(nfile,nbrpts) )
  allocate (array_plot(nrlon,nrlat) )
  if (l_smooth) allocate(array_plot_s(nrlon,nrlat) )
  allocate (ndata_plot(nrlon,nrlat) )
  allocate (array2(nfile,nbrpts) )
  allocate (ndata(nfile,nbrpts) )

  ! set local variables associated with the selected geographical area
  ilat1=CEILING((zgrnorth-anwlat)/zglat)
  ilat2=CEILING((zgrnorth-aselat)/zglat)
  zzz=anwlon
  if ( zzz .lt. 0. ) zzz=360+zzz
  ilon1=CEILING((zzz-zgrwest)/zglon)
  zzz=aselon
  if ( zzz .lt. 0. ) zzz=360+zzz
  ilon2=CEILING((zzz-zgrwest)/zglon)

!-------------------------------------------------------------------------------
! Section 1a: Define mask which Hemisphere to handel
!-------------------------------------------------------------------------------
  allocate(mask_lonlat(nrlon,nrlat))
  IF(projection=='POLAR_STEREOGRAPHIC')THEN
   mask_lonlat=.false.
   IF(hemisphere.eq.'NORTH')THEN
     mask_lonlat(1:nrlon,1:nrlat/2)=.true.
   ELSEIF(hemisphere.eq.'SOUTH')THEN
     mask_lonlat(1:nrlon,nrlat/2+1:nrlat)=.true.
   ELSE
     STOP 'Error sat_geo_plot: no Hemisphere defined for polar-stereographic plot '
   ENDIF
  ELSE
   mask_lonlat=.true.
  ENDIF

!-------------------------------------------------------------------------------
! Time range
!-------------------------------------------------------------------------------
  write (ctem,'(i10)') date_start
  cdate_start=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  write (ctem,'(i10)') date_end
  cdate_end  =ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'

! Define bias corrected fields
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
     array_data(:,:,idx_bcor,:,:,:,:) /= miss_val) &
     array_data(:,:,idx_andep,:,:,:,:)=array_data(:,:,idx_andep,:,:,:,:)+array_data(:,:,idx_bcor,:,:,:,:)
   if (lmerge_orbit) then
     array2_data(:,:,idx_andep_bcor,:,:,:,:)=array2_data(:,:,idx_andep,:,:,:,:)
     where (array2_data(:,:,idx_andep,:,:,:,:) /= miss_val .and. &
       array2_data(:,:,idx_bcor,:,:,:,:) /=miss_val) &
       array2_data(:,:,idx_andep,:,:,:,:)=array2_data(:,:,idx_andep,:,:,:,:)+array2_data(:,:,idx_bcor,:,:,:,:)
   endif
  endif

! define FG and AN fields from OBS and FG/AN departures
  if (idx_fg .ne. -1 ) then
    where ( array_data(:,:,idx_obs,:,:,:,:) /= miss_val .and. &
      array_data(:,:,idx_fgdep,:,:,:,:) /= miss_val ) &
    array_data(:,:,idx_fg,:,:,:,:)=array_data(:,:,idx_obs,:,:,:,:)-array_data(:,:,idx_fgdep,:,:,:,:)
  endif
  if (idx_an .ne. -1 ) then
    where ( array_data(:,:,idx_obs,:,:,:,:) /= miss_val .and. &
      array_data(:,:,idx_andep,:,:,:,:) /= miss_val ) &
    array_data(:,:,idx_an,:,:,:,:)=array_data(:,:,idx_obs,:,:,:,:)-array_data(:,:,idx_andep,:,:,:,:)
  endif


  ! for statistics grouping
  if (trim(cgroupstat) == 'yes' .and. nselect .gt. 1) then
    nchannels=1
  else
    nchannels=nselect
  endif

  call popen

  if (plot_only_sea .and. plot_land) plot_land=.false.

  ! factoring
  do jf=1,nfields
   where ( array_data(:,:,jf,:,:,:,:) /= miss_val ) &
     array_data(:,:,jf,:,:,:,:)=array_data(:,:,jf,:,:,:,:)*fac(jf)
   if (lmerge_orbit) then
     where ( array2_data(:,:,jf,:,:,:,:) /= miss_val ) &
      array2_data(:,:,jf,:,:,:,:)=array2_data(:,:,jf,:,:,:,:)*fac(jf)
   endif
  enddo

  loopplotfields: do jf=1,nfields
    if (.not.lplot_fields(jf)) cycle loopplotfields
    cfieldname(jf)=strlowcase(cfieldname(jf))
    do i=1,nchannels
      do iflag=1,nflag
       array=0
       array2=0
       ndata=0
       do ig=1, nfile
        looppoints: do ip=1, nbrpts
         if (landsea_mask(ip) /= -1 .and. plot_only_land .and. landsea_mask(ip) == miss_val) then
            array(ig,ip)=miss_val
            ndata(ig,ip)=0.
            cycle looppoints 
         endif
         if (landsea_mask(ip) /= -1 .and. plot_only_sea .and. landsea_mask(ip) /= miss_val) then
            array(ig,ip)=miss_val
            ndata(ig,ip)=0.
            cycle looppoints 
         endif
         do isat=1, nsat
          do it=1, ndates
           do ichan=1, nselect-nchannels+1
             if ( nchannels == nselect ) then
               ichan1=i
             else
               ichan1=ichan
             endif
             if (array_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)/=miss_val) then
               ! re-calculate the data count for the selcted data
               if (jf == idx_nbr) then
                 ndata(ig,ip)=ndata(ig,ip)+array_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)
                 ! Case of orbits merging
                 if (lmerge_orbit .and. array2_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)/=miss_val) &
                    ndata(ig,ip)=ndata(ig,ip)+array2_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)
                 array(ig,ip)=ndata(ig,ip)
               ! re-calculate stdv/rms fileds for the selected area
               elseif (l_stdv(jf) .or. l_rms(jf)) then
                 if ( abs(array_data(ig,isat,jf,ichan1,iflag,ip,it)) /= miss_val .and. &
                       abs(array_data(ig,isat,fields_idx(jf),ichan1,iflag,ip,it)) /= miss_val ) then
                   ndata(ig,ip)=ndata(ig,ip)+array_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)
                   array(ig,ip)=array(ig,ip)+array_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)*&
                    (array_data(ig,isat,jf,ichan1,iflag,ip,it)**2+&
                    array_data(ig,isat,fields_idx(jf),ichan1,iflag,ip,it)**2)  
                   array2(ig,ip)=array2(ig,ip)+array_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)&
                    *array_data(ig,isat,fields_idx(jf),ichan1,iflag,ip,it)
                 endif
                 ! Case of orbits merging
                 if (lmerge_orbit .and. abs(array2_data(ig,isat,jf,ichan1,iflag,ip,it)) /= miss_val .and. &
                     abs(array2_data(ig,isat,fields_idx(jf),ichan1,iflag,ip,it)) /= miss_val ) then
                   ndata(ig,ip)=ndata(ig,ip)+array2_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)
                   array(ig,ip)=array(ig,ip)+array2_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)*&
                    (array2_data(ig,isat,jf,ichan1,iflag,ip,it)**2+&
                     array2_data(ig,isat,fields_idx(jf),ichan1,iflag,ip,it)**2)  
                    array2(ig,ip)=array2(ig,ip)+array2_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)&
                     *array2_data(ig,isat,fields_idx(jf),ichan1,iflag,ip,it)
                 endif
               ! re-calculate the average fields for the selected data
               else
                 if ( abs(array_data(ig,isat,jf,ichan1,iflag,ip,it)) /= miss_val) then
                   if (array_data(ig,isat,idx_nbr,ichan1,iflag,ip,it) /= 0.) then
                     ndata(ig,ip)=ndata(ig,ip)+array_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)
                     array(ig,ip)=array(ig,ip)+array_data(ig,isat,jf,ichan1,iflag,ip,it)&
                       *array_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)   
                   endif
                 endif
                 ! Case of orbits merging
                 if ( lmerge_orbit .and. abs(array2_data(ig,isat,jf,ichan1,iflag,ip,it)) /= miss_val) then
                   if (array2_data(ig,isat,idx_nbr,ichan1,iflag,ip,it) /= 0.) then
                     ndata(ig,ip)=ndata(ig,ip)+array2_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)
                     array(ig,ip)=array(ig,ip)+array2_data(ig,isat,jf,ichan1,iflag,ip,it)&
                       *array2_data(ig,isat,idx_nbr,ichan1,iflag,ip,it)   
                   endif
                 endif
               endif            
             endif
           enddo
          enddo
         enddo
         ! normalise statistics for the selected data
         if (jf == idx_nbr) then
           array(ig,ip)=ndata(ig,ip)
         elseif (l_stdv(jf)) then
           if (ndata(ig,ip) /= 0 ) then
             array2(ig,ip)=array2(ig,ip)/real(ndata(ig,ip))
             array(ig,ip)=array(ig,ip)/real(ndata(ig,ip))
             array(ig,ip)=sqrt(max(0.,array(ig,ip)-array2(ig,ip)**2))
           else
             array(ig,ip)=miss_val
             array2(ig,ip)=miss_val
           endif
         elseif (l_rms(jf)) then
           if (ndata(ig,ip) /= 0 ) then
              array(ig,ip)=array(ig,ip)/real(ndata(ig,ilon))
              array(ig,ip)=sqrt(max(0.,array(ig,ip)))
           else
              array(ig,ip)=miss_val
              array2(ig,ip)=miss_val
           endif
         else
           if (ndata(ig,ip) /= 0 ) then
             if (.not. plot_geo_sum) array(ig,ip)=array(ig,ip)/real(ndata(ig,ip))
           elseif ( array(ig,ip) /= 0. ) then
              array(ig,ip)=array(ig,ip)
           else
              array(ig,ip)=miss_val
           endif
         endif
        enddo looppoints
       enddo

!       Substract fields
        if (lsubstract) then
         array_plot=miss_val
         do ilat=1, nrlat
          do ilon=1, nrlon 
           ip=(ilat-1)*nrlon+ilon
           if (array(1,ip) /= miss_val .and. array(2,ip) /= miss_val) then 
             array_plot(ilon,ilat)=array(1,ip)-array(2,ip)
             ndata_plot(ilon,ilat)=ndata(1,ip)-ndata(2,ip)
           endif
          enddo
         enddo
        else
         do ilat=1, nrlat
          do ilon=1, nrlon 
            ip=(ilat-1)*nrlon+ilon
            array_plot(ilon,ilat)=array(1,ip)
            ndata_plot(ilon,ilat)=ndata(1,ip)
          enddo
         enddo
        endif

!       smoothing of statistics
!       the smooting factor is 0.8. The users will have the possibility to change this value
        if (l_smooth .and. jf /= idx_nbr) then
         array_plot_s=array_plot
         do ilat=2,nrlat-1
          do ilon=2, nrlon-1
           if (array_plot(ilon,ilat) == 0. .or. array_plot(ilon,ilat) == miss_val .or. &
            array_plot(ilon-1,ilat) == 0. .or. array_plot(ilon-1,ilat) == miss_val .or. &
            array_plot(ilon+1,ilat) == 0. .or. array_plot(ilon+1,ilat) == miss_val .or. &
            array_plot(ilon,ilat-1) == 0. .or. array_plot(ilon,ilat-1) == miss_val .or. &
            array_plot(ilon,ilat+1) == 0. .or. array_plot(ilon,ilat+1) == miss_val) then
            array_plot_s(ilon,ilat)=array_plot(ilon,ilat)
           else
            array_plot_s(ilon,ilat)=(1-0.8)*array_plot(ilon,ilat)+ &
              0.8*(array_plot(ilon-1,ilat)+array_plot(ilon+1,ilat)+&
            array_plot(ilon,ilat-1)+array_plot(ilon,ilat+1))/4.
           endif
          enddo
         enddo
         array_plot=array_plot_s
        endif

        if (projection .ne. 'POLAR_STEREOGRAPHIC')THEN
          if (ilon2 .lt. ilon1) then
            mask_lonlat(ilon2+1:ilon1-1,:)=.false.
            mask_lonlat(:,1:ilat1-1)=.false.
            mask_lonlat(:,ilat2+1:nrlat)=.false.
          elseif (ilon2 .gt. ilon1) then
            mask_lonlat(1:ilon1-1,:)=.false.
            mask_lonlat(ilon2+1:nrlon,:)=.false.
            mask_lonlat(:,1:ilat1-1)=.false.
            mask_lonlat(:,ilat2+1:nrlat)=.false.
          endif
        endif

        ichan=isel_chan(i)

        if (sensor == 16 .or. sensor == 11) then  !for AIRS/IASI use array index to get scaling (set out of 324, no t 2377)
          chan_index = i
        else
          chan_index = ichan
        endif

       PRINT *,'Plot : Channel/Layer, field :',i,TRIM(cfieldname(jf))
       f=isel_flag(iflag)

       IF (cfieldname(jf) == 'number') THEN
         cmin = cmin_1(i)
         cint = cint_1(i)
         cmin = -99
         cint = -99
         ctitle2="NUMBER OF OBSERVATIONS PER GRID SQUARE"
       ELSEIF (cfieldname(jf) == 'obs') THEN
         cmin = cmin_2(i)
         cint = cint_2(i)
         ctitle2="MEAN OBSERVATION"
       ELSEIF (cfieldname(jf) == 'fg') THEN
         cmin = cmin_2(i)
         cint = cint_2(i)
         ctitle2="MEAN FIRST GUESS"
       ELSEIF (cfieldname(jf) == 'an') THEN
         cmin = cmin_2(i)
         cint = cint_2(i)
         ctitle2="MEAN ANALYSIS"
       ELSEIF (cfieldname(jf) == 'fso') THEN
         cmin = -1.
         cint = 0.1
         ctitle2="FORECAST SENSITIVITY TO OBSERVATION"
       ELSEIF (cfieldname(jf) == 'anso') THEN
         cmin = -1.
         cint = 0.1
         ctitle2="ANALYSE SENSITIVITY TO OBSERVATION"
       ELSEIF (cfieldname(jf) == 'fgdep') THEN
         cmin = cmin_3(i)
         cint = cint_3(i)
         ctitle2="MEAN FIRST GUESS DEPARTURE (OBS-FG)"
       ELSEIF (cfieldname(jf) == 'fgdep_bcor') THEN
         cmin = cmin_3(i)
         cint = cint_3(i)
         ctitle2="MEAN BCORR FIRST GUESS DEPARTURE (OBS-FG)"
       ELSEIF (cfieldname(jf) == 'andep') THEN
         cmin = cmin_4(i)
         cint = cint_4(i)
         ctitle2="MEAN ANALYSIS DEPARTURE (OBS-AN)"
       ELSEIF (cfieldname(jf) == 'andep_bcor') THEN
         cmin = cmin_4(i)
         cint = cint_4(i)
         ctitle2="MEAN BCORR ANALYSIS DEPARTURE (OBS-AN)"
       ELSEIF (cfieldname(jf) == 'bcor') THEN
         cmin = cmin_5(i)
         cint = cint_5(i)
         ctitle2="MEAN BIAS CORRECTION"
       ELSEIF (cfieldname(jf) == 'obs_stdv') THEN
         cmin = cmin_6(i)
         cint = cint_6(i)
         ctitle2="STDV OF OBSERVATIONS"
       ELSEIF (cfieldname(jf) == 'obs_rms') THEN
         cmin = cmin_6(i)
         cint = cint_6(i)
         ctitle2="RMS OF OBSERVATIONS"
       ELSEIF (cfieldname(jf) == 'fso_stdv') THEN
         cmin = 0.
         cint = 0.2
         ctitle2="STDV OF FORECAST SENSITIVITY TO OBSERVATION"
       ELSEIF (cfieldname(jf) == 'fso_rms') THEN
         cmin = 0.
         cint = 0.2
         ctitle2="RMS OF FORECAST SENSITIVITY TO OBSERVATION"
       ELSEIF (cfieldname(jf) == 'anso_stdv') THEN
         cmin = 0.
         cint = 0.2
         ctitle2="STDV OF ANALYSE SENSITIVITY TO OBSERVATION"
       ELSEIF (cfieldname(jf) == 'anso_rms') THEN
         cmin = 0.
         cint = 0.2
         ctitle2="RMS OF ANALYSE SENSITIVITY TO OBSERVATION"
       ELSEIF (cfieldname(jf) == 'fgdep_stdv') THEN
         cmin = cmin_7(i)
         cint = cint_7(i)
         ctitle2="STDV OF FIRST GUESS DEPARTURE"
       ELSEIF (cfieldname(jf) == 'fgdep_rms') THEN
         cmin = cmin_7(i)
         cint = cint_7(i)
         ctitle2="RMS OF FIRST GUESS DEPARTURE"
       ELSEIF (cfieldname(jf) == 'andep_stdv') THEN
         cmin = cmin_8(i)
         cint = cint_8(i)
         ctitle2="STDV OF ANALYSIS DEPARTURE"
       ELSEIF (cfieldname(jf) == 'andep_rms') THEN
         cmin = cmin_8(i)
         cint = cint_8(i)
         ctitle2="RMS OF ANALYSIS DEPARTURE"
       ELSEIF (cfieldname(jf) == 'bcor_stdv') THEN
         cmin = cmin_9(i)
         cint = cint_9(i)
         ctitle2="STDV OF BIAS CORRECTION"
       ELSEIF (cfieldname(jf) == 'bcor_rms') THEN
         cmin = cmin_9(i)
         cint = cint_9(i)
         ctitle2="RMS OF BIAS CORRECTION"
       ELSE
         cmin = cmin_9(i)
         cint = cint_9(i)
         autoscale=.true.
         ctitle2=cuser_items(jf)
       ENDIF

       if (.not.ldata(1)) then
         cmin = -1
         cint = 0.2
       endif

       IF (cfieldname(jf) == 'fso' .or. cfieldname(jf) == 'anso' &
           .or. cfieldname(jf) == 'fso_stdv' .or. cfieldname(jf) == 'anso_stdv' ) then
         ctitle2=TRIM(ctitle2)//' []'
       ELSEIF (cfieldname(jf) /= 'number') THEN
         ctitle2=TRIM(ctitle2)//' '//TRIM(y_tit)
       ENDIF 
       ctitle2=trim(ctitle2)//' ('//trim(cflag(iflag))//')'
       if (plot_only_land) ctitle2=trim(ctitle2)//' - over land'
       if (plot_only_sea) ctitle2=trim(ctitle2)//' - over sea'

!      set titles if not specified by the user
       IF (LEN_TRIM(ctext) == 0) THEN
          if (trim(ctitle3) == '') ctitle3='Data Period = '//cdate_start//' - '//cdate_end 
       ELSE
          if (trim(ctitle3) == '') ctitle3='Data Period = '//cdate_start//' - '//cdate_end
       ENDIF
       if (nhours .gt. 0) then
        chour="HOUR ="
        do ihour=1, nhours
         if (ihour == 1) then
           write(chour,'(a,a1,i2.2)') trim(chour),' ',hours(ihour)
         else
           write(chour,'(a,a1,i2.2)') trim(chour),',',hours(ihour)
         endif
        enddo
       endif
       if (trim(ctitle3) == '') write(ctitle3,'(a,a3,2a)') trim(ctitle3),' , ',trim(chour)

 
       if (trim(ctitle1) == "" ) then
         ctitle_part1=''
         ctitle_part2=''
         ctitle_part3=''
         ctitle_part4=''
         MODE_TITLE=MODE
         if ( trim(MODE) == 'tb' ) MODE_TITLE="RADIANCES"
         if ( trim(MODE) == 'o3' ) MODE_TITLE="OZONE"
         if ( trim(MODE) == 'co' ) MODE_TITLE="CO"
         if ( trim(MODE) == 'aerosol' ) MODE_TITLE="AEROSOL"
         if ( trim(MODE) == 'go3' ) MODE_TITLE="GEMS ozone"
         if ( trim(MODE) == 'no2' ) MODE_TITLE="Nitrogen dioxide"
         if ( trim(MODE) == 'co2' ) MODE_TITLE="Carbone dioxide"
         if ( trim(MODE) == 'gpsros' ) MODE_TITLE="Setting RO"
         if ( trim(MODE) == 'gpsror' ) MODE_TITLE="Rising RO"
         if ( trim(MODE) == 'pwc' )   MODE_TITLE='Total Column Water Vapor'
         if ( trim(MODE) == 'slm' )   MODE_TITLE='Soil moisture'

         ctitle_part1="Statistics for "//' '// trim(mode_title)//'  from ' 
         ctitle_part2=trim(csat(1))//'/'//trim(csens(1))//''//trim(cstreams(1))
         if (nsat .gt. 1) ctitle_part2=trim(csens(1))//''//trim(cstreams(1))
         if (nfile .gt. 1) then
           ctitle_part3=' vs '//trim(csat(2))//'/'//trim(csens(2))//''//trim(cstreams(2))
           if (nsat .gt. 1) ctitle_part3=' vs '//trim(csens(2))//''//trim(cstreams(2))
         endif
         ctitle=trim(ctitle_part1)//' '//trim(ctitle_part2)//' '//trim(ctitle_part3)
       else
         ctitle=trim(ctitle1)
       endif

       if (orbitmode == 1 .and. index(mode,'gpsro') .ge. 1) then
          ctitle=trim(ctitle)//" (Setting)"
       elseif ( orbitmode == 1 ) then
          ctitle=trim(ctitle)//" (Ascending)"
       endif
       if (orbitmode == 2 .and. index(mode,'gpsro') .ge. 1) then
          ctitle=trim(ctitle)//" (Rising)"
       elseif ( orbitmode == 2 ) then
          ctitle=trim(ctitle)//" (Descending)"
       endif

       if (trim(ctitle4) == '') then

         write (chan_suffix,'(I4)') isel_chan(i)
         if ( trim(MODE) == 'tb' ) then
          if (satellite == 54) then ! MET-7
            if ( isel_chan(i) == 1 ) WRITE(chan_suffix,'(a)') 'WV'
            if ( isel_chan(i) == 2 ) WRITE(chan_suffix,'(a)') 'IR'
          elseif (satellite >= 55 .and. satellite < 59) then  ! MET-8 and MET-9
            if (isel_chan(i) == 1) write(chan_suffix,'(a)') 'IR3.9'
            if (isel_chan(i) == 2) write(chan_suffix,'(a)') 'WV6.2'
            if (isel_chan(i) == 3) write(chan_suffix,'(a)') 'WV7.3'
            if (isel_chan(i) == 4) write(chan_suffix,'(a)') 'IR8.7'
            if (isel_chan(i) == 5) write(chan_suffix,'(a)') 'IR9.7'
            if (isel_chan(i) == 6) write(chan_suffix,'(a)') 'IR10.8'
            if (isel_chan(i) == 7) write(chan_suffix,'(a)') 'IR12.1'
            if (isel_chan(i) == 8) write(chan_suffix,'(a)') 'IR13.4'
          elseif ( satellite ==171 .or. satellite ==172) then ! MTSAT 1 and 2
            if (isel_chan(i) == 1) write(chan_suffix,'(a)') 'IR10.8'
            if (isel_chan(i) == 2) write(chan_suffix,'(a)') 'IR12.0'
            if (isel_chan(i) == 3) write(chan_suffix,'(a)') 'WV6.8'
            if (isel_chan(i) == 4) write(chan_suffix,'(a)') 'IR3.8'
          elseif ( satellite >=250 .and. satellite <= 255) then  ! GOES-11
            if (isel_chan(i) == 1) write(chan_suffix,'(a)') 'IR3.9'
            if (isel_chan(i) == 2) write(chan_suffix,'(a)') 'WV6.7'
            if (isel_chan(i) == 3) write(chan_suffix,'(a)') 'IR10.7'
            if (isel_chan(i) == 4) write(chan_suffix,'(a)') 'IR12.0'
          elseif ( satellite >=256 .and. satellite < 260 ) then ! GOES-12 and GOES-13
            if (isel_chan(i) == 1) write(chan_suffix,'(a)') 'IR3.9'
            if (isel_chan(i) == 2) write(chan_suffix,'(a)') 'WV6.7'
            if (isel_chan(i) == 3) write(chan_suffix,'(a)') 'IR10.7'
            if (isel_chan(i) == 4) write(chan_suffix,'(a)') 'IR13.3'
          endif
         endif


         ctitle_part1=''
         ctitle_part2=''
         ctitle_part3=''
         ctitle_part4=''
         if (nfile == 1) then
           ctitle_part1='EXP = '//trim(cexpver(1))
         else
           ctitle_part1='EXP = '//trim(cexpver(1))//'_vs_'//trim(cexpver(2))
           if (trim(cexpver(1)) == trim(cexpver(2))) ctitle_part1='EXP = '//trim(cexpver(1))
         endif
         if (llpress) then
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
           ctitle_part3=TRIM(ADJUSTL(ctop))//' Km'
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
         if (isel_fov(1) /= 0) then
           write(ctitle_part4,'(A,I2.2,A,I2.2,A)') '(FOVS: ',int(isel_fov(1)-fovsize),'-',isel_fov(1),')'
         endif
         ctext_h=trim(ctitle_part1)//', '//trim(ctitle_part2)//' '//trim(ctitle_part3)//' '//trim(ctitle_part4)
       else
         ctext_h=trim(ctitle4)
       endif

       if (ncol==0) then
         ncolours=22
         colours1=colours2
       else
         ncolours=ncol
         colours1=colours
       endif

       call magplt(mode,array_plot(:,:),ndata_plot,mask_lonlat,&
               cmin,cint,dotsize,miss_val                 ,&
               plot_land,anwlon,aselon,anwlat,aselat  ,&
               projection,hemisphere                 ,&
               TRIM(ctitle),TRIM(ctitle2),TRIM(ctitle3),TRIM(ctext_h),&
               cfieldname(jf),lsubstract,autoscale,plot_title,lplot_outl,isel_flag(iflag))

      enddo    ! loop flags
    enddo      ! loop channels
  enddo loopplotfields  ! loop fields
                 

!-------------------------------------------------------------------------------
! Section 3: Plot the fields
!-------------------------------------------------------------------------------

  CALL PCLOSE
  if (allocated(array_data)) deallocate(array_data)
  if (allocated(array)) deallocate(array)
  if (allocated(array2)) deallocate(array2)
  if (allocated(array_plot)) deallocate(array_plot)
  if (allocated(ndata_plot)) deallocate(ndata_plot)
  if (allocated(ndata)) deallocate(ndata)
  if (allocated(array_plot_s)) deallocate(array_plot_s)

CONTAINS
  SUBROUTINE MAGPLT(mode,array,ndata,mask_lonlat           ,&
                 cmin,cint,dotsize,defo                    ,&
                 plot_land,anwlon,aselon,anwlat,aselat     ,& 
                 projection,hemisphere                     ,&   
                 ctitle1,ctitle2,ctitle3,ctext,cfield_name ,&
                 lsubstract,autoscale,lplot_title,lplot_outl,flag_in)
!---------------------------------------------------------------------------------
    implicit none


! 1. in/output variables
!----------------------------------

    integer, intent(in)    :: flag_in
    real   , INTENT(INOUT) ::  &
      array(nrlon,nrlat)   ,&!
      ndata(nrlon,nrlat)   ,&!
      defo                 ,&! missing data
      dotsize                  

    real , INTENT(INOUT) :: cmin,cint
    real                ::anwlon,aselon,anwlat,aselat ! section to plot

    logical,  INTENT(in) :: mask_lonlat(nrlon,nrlat)

    logical,  INTENT(IN) :: plot_land,lsubstract,lplot_title,autoscale, lplot_outl  

    CHARACTER (LEN=240), INTENT(IN) :: cfield_name

    CHARACTER(LEN=*),INTENT(IN)     :: ctitle1,ctitle2,ctitle3,ctext,projection,hemisphere 

    CHARACTER (LEN=240), INTENT(IN) :: mode

    CHARACTER (LEN=80)  :: clist(15)

    character (len=20)  :: colours(ncolours)

! 2. specifications for plot layout
!-----------------------------------
! page size and offset
    integer, parameter :: nplotx = 1        ! Number of plots in the x direction
    integer, parameter :: nploty = 1        ! Number of plots in the y direction
    integer, SAVE      :: nplot=0
    integer            :: IMAR(30)
    integer            :: IK, ii
    integer            :: plt, i,j,num_valid
    integer            :: pos1(2),pos2(2)
    integer            :: level0

    real, parameter    :: px = 29.7
    real, parameter    :: py = 21.0
    real, parameter    :: xoffy = 0.0          ! Offset of each plot
    real, parameter    :: yoffx = 0.0
    real               :: lalo_inc=30.  ! increment for latlon grid overlay
    real               :: psubx, psuby, xpos, ypos
    real               :: HMAR(30)
    real               :: ZMIN1, ZMAX1, ZCINT,ZK
    real               :: zmin2, zmax2, zpr
    real               :: levels0

! 4. others
!------------
    real               :: zmin,zmax,zmean,data(nrlon,nrlat),dummy
    logical            :: mask(nrlon,nrlat)
    logical            :: lpdf, lautoscale

    data IMAR/30*18/
    data HMAR/30*0.1/
  
!-----------------------------------------------------------------------

  Lautoscale=autoscale
! Enable Autoscaling for "All" data (except for gpsro as GRAS contains few but very noisy obs)
! if ( flag_in == 2 .and. index(mode,'gpsro') .lt. 1  ) lautoscale=.true.

  nplot=nplot+1
  PRINT *,'MAGPLT field ctitle1   : ',TRIM(ctitle1)
  PRINT *,'MAGPLT field ctitle2   : ',TRIM(ctitle2)

  colours(:)=colours1(:)

! get minmax and mean of field (straight mean of the plot-array, not used currently)
   mask=.true.
   WHERE (array == defo .or. .not.mask_lonlat) mask=.false.
   zmin=MINVAL(array,MASK=mask)
   zmax=MAXVAL(array,MASK=mask)
   data=1.
   num_valid=SUM(ndata,MASK=mask)
   if (lsubstract) then
     num_valid=SUM(data,MASK=mask)
     zmean=SUM(array*data,MASK=mask)
   else
     num_valid=SUM(ndata,MASK=mask)
     zmean=SUM(array*ndata,MASK=mask)
   endif
   if (num_valid == 1) num_valid=0
   if (num_valid /= 0) then
      zmean=zmean/num_valid
      ZMAX1=ZMAX
      ZMIN1=ZMIN
   elseif ( num_valid == 0 .and. abs(zmax) .lt. 10000. ) then
      zmean=0
      ZMAX1=CEILING(ZMAX)
      ZMIN1=FLOOR(ZMIN)
   else
      zmean=0
      ZMAX1=1.
      ZMIN1=-1
   endif

!  if autoscaling, tune the scale based on statistics pdf
   if (lautoscale .and. num_valid .ge. 10) then
     lpdf=.false.
     cint=-99.
     cmin=-99.
     num_valid=SUM(ndata,MASK=mask)
     do while (.not.lpdf) 
       pos1=minloc(array,MASK=mask) 
       pos2=maxloc(array,MASK=mask) 
       mask(pos1(1),pos1(2))=.false. 
       mask(pos2(1),pos2(2))=.false. 
       if (SUM(ndata,MASK=mask)*100/num_valid .lt. 99.) then
         lpdf=.true.
         zmin2=minval(array,MASK=mask)
         zmax2=maxval(array,MASK=mask)
         if (zmin2 .lt. 0. .and. zmax2 .gt. 0 ) then
            if (abs(zmax2) .lt. abs(zmin2)) then
               zmax2=abs(zmin2)
             else
               zmin2=-1.*zmax2
             endif
         endif
       endif
     enddo  
   elseif (num_valid /= 0) then
     zmin2=zmin1
     zmax2=zmax1
     if (zmin2 .lt. 0. .and. zmax2 .gt. 0 ) then
       if (abs(zmax2) .lt. abs(zmin2)) then
          zmax2=abs(zmin2)
       else
          zmin2=-1.*zmax2
       endif
     endif
   else
     zmin2=zmin1
     zmax2=zmax1
     if (zmin2 .lt. 0. .and. zmax2 .gt. 0 ) then
       if (abs(zmax2) .lt. abs(zmin2)) then
          zmax2=abs(zmin2)
       else
          zmin2=-1.*zmax2
       endif
     endif
   endif

  PRINT *,'MAGPLT min/max/mean of field: ',zmin,zmax,zmean

! setup plotting area for POLAR_STEREOGRAPHIC plot
    IF(projection=='POLAR_STEREOGRAPHIC')THEN
       IF(hemisphere=='NORTH') aselat=anwlat
       IF(hemisphere=='SOUTH') anwlat=aselat
    ENDIF

!Initialise the MAGICS plot package
!-----------------------------------

    IF (nplot == 1) THEN
      CALL PSETR('SUPER_PAGE_X_LENGTH',px)
      CALL PSETR('SUPER_PAGE_Y_LENGTH',py)
      CALL PSETC('PAGE_ID_LINE','OFF')
      CALL PSETC('PAGE_FRAME','OFF')
      CALL PSETC('PAGE_FRAME_COLOUR','BLACK')
      CALL PSETR('PAGE_X_POSITION',0.0)
  

      CALL PSETC('SUBPAGE_FRAME','ON')
      CALL PSETC('SUBPAGE_FRAME_COLOUR','TAN')
      CALL PSETC('SUBPAGE_MAP_PROJECTION',TRIM(projection))
      CALL PSETC('SUBPAGE_MAP_HEMISPHERE',TRIM(hemisphere))
      CALL PSETR('SUBPAGE_Y_LENGTH',16.5)

      CALL PSETC('LEGEND','ON')

      ZK=abs((anwlat-aselat)/(aselon-anwlon))
      CALL PSETC('LEGEND_DISPLAY_TYPE','CONTINUOUS')
      CALL PSETR('PAGE_Y_LENGTH',py)

      call psetc('LEGEND_BOX_MODE','POSITIONAL')
      CALL PSETR('LEGEND_TEXT_HEIGHT',0.4)
      if ( TRIM(projection) == 'POLAR_STEREOGRAPHIC') then
         CALL PSETR('SUBPAGE_Y_POSITION',1.0)
         CALL PSETR('SUBPAGE_X_POSITION',6.0)
         CALL PSETR('SUBPAGE_Y_LENGTH',16. )
         call psetr('LEGEND_BOX_X_POSITION',22. )
         call psetr('LEGEND_BOX_Y_POSITION',0.5)
         call psetr('LEGEND_BOX_X_LENGTH',4.5)
         call psetr('LEGEND_BOX_Y_LENGTH',17. )

         call psetc('text_mode','POSITIONAL')
         CALL PSETR('text_font_size',0.5)
         CALL PSETR ('TEXT_BOX_X_POSITION',7.5)
         CALL PSETR ('TEXT_BOX_Y_POSITION',17.5)
         CALL PSETR ('TEXT_BOX_X_LENGTH',13.0)
         CALL PSETR ('TEXT_BOX_Y_LENGTH',4.5)
      elseif ( ABS(anwlat-aselat) <= 150.) THEN
         CALL PSETR('SUBPAGE_Y_POSITION',1.5)
         CALL PSETR('SUBPAGE_X_POSITION',2.0)
         CALL PSETR('SUBPAGE_X_LENGTH',23.)
         CALL PSETR('SUBPAGE_Y_LENGTH',11.+ZK*3 )
         CALL PSETR('SUBPAGE_X_POSITION',2.0+ZK*5.)
         CALL PSETR('SUBPAGE_Y_POSITION',2.0)
         call psetr('LEGEND_BOX_X_POSITION',25.85-ZK*4.)
         call psetr('LEGEND_BOX_Y_POSITION',1.5)
         call psetr('LEGEND_BOX_X_LENGTH',4.5)
         call psetr('LEGEND_BOX_Y_LENGTH',10.+ZK+3)
        
         CALL PSETR('SUBPAGE_Y_LENGTH',ZK*14.5)
         CALL PSETR('SUBPAGE_X_LENGTH',Zk*23.)
         call psetr('LEGEND_BOX_Y_LENGTH',ZK*15.5)

         call psetc('text_mode','POSITIONAL')
         CALL PSETR('text_font_size',0.5)
         CALL PSETR ('TEXT_BOX_X_POSITION',7.5)
         CALL PSETR ('TEXT_BOX_Y_POSITION',17.)
         CALL PSETR ('TEXT_BOX_X_LENGTH',13.0)
         CALL PSETR ('TEXT_BOX_Y_LENGTH',4.5)
      else
         CALL PSETR('SUBPAGE_Y_POSITION',2.0)
         CALL PSETR('SUBPAGE_X_POSITION',2.0)
         CALL PSETR('SUBPAGE_Y_LENGTH',13.0)
         CALL PSETR('SUBPAGE_X_LENGTH',23.)
         CALL PSETR('PAGE_Y_POSITION',1.)

         CALL PSETC('LEGEND','ON')
         call psetc('LEGEND_BOX_MODE','POSITIONAL')
         call psetr('LEGEND_BOX_X_POSITION',25.25)
         call psetr('LEGEND_BOX_Y_POSITION',1.5)
         call psetr('LEGEND_BOX_X_LENGTH',4.5)
         call psetr('LEGEND_BOX_Y_LENGTH',12.)


         call psetc('text_mode','POSITIONAL')
         CALL PSETR('text_font_size',0.6)
         CALL PSETR ('TEXT_BOX_X_POSITION',7.5)
         CALL PSETR ('TEXT_BOX_Y_POSITION',16.)
         CALL PSETR ('TEXT_BOX_X_LENGTH',13.0)
         CALL PSETR ('TEXT_BOX_Y_LENGTH',4.5)
      endif
      CALL PSETC('legend_entry_plot_direction','column')
      CALL PSETC('LEGEND_DISPLAY_TYPE','CONTINOUS')
      CALL PSETC('LEGEND_TEXT_FORMAT','(F6.2)')
   ENDIF

! select geographical area to plot
!----------------------------------
!PRINT *,'geo_plot : plot section lon/lat:',anwlon,aselon,aselat,anwlat
      CALL PSETR('SUBPAGE_LOWER_LEFT_LATITUDE',aselat)                 
      CALL PSETR('SUBPAGE_LOWER_LEFT_LONGITUDE',anwlon)               
      CALL PSETR('SUBPAGE_UPPER_RIGHT_LATITUDE',anwlat)
      CALL PSETR('SUBPAGE_UPPER_RIGHT_LONGITUDE',aselon)

! Define the projection, grid and get topography if requested
!--------------------------------------------------
      CALL PSETC('MAP_GRID','ON')
      CALL PSETC('MAP_GRID_COLOUR','BLACK')
      IF ((anwlat-aselat) < 200. ) lalo_inc=30.
      IF ((anwlat-aselat) < 150. ) lalo_inc=15.
      CALL PSETR('MAP_GRID_LATITUDE_INCREMENT',lalo_inc)
      CALL PSETR('MAP_GRID_LONGITUDE_INCREMENT',lalo_inc)
      CALL PSETC('MAP_GRID_LINE_STYLE','SOLID')
      CALL PSETI('MAP_GRID_THICKNESS',1)
      CALL PSETR('MAP_GRID_LONGITUDE_REFERENCE',-180.0)

      CALL PSETC('MAP_LABEL_QUALITY','MEDIUM')
      CALL PSETR('MAP_LABEL_HEIGHT',0.4)

      CALL PSETC('MAP_COASTLINE','ON')
      CALL PSETC('MAP_COASTLINE_RESOLUTION','MEDIUM')
      CALL PSETC('MAP_COASTLINE_STYLE','SOLID')
      CALL PSETC('MAP_COASTLINE_COLOUR','BLACK')
      CALL PSETI('MAP_COASTLINE_THICKNESS',4)
      CALL PSETC('MAP_COASTLINE_LAND_SHADE','ON')
      CALL PSETC('MAP_COASTLINE_LAND_SHADE_COLOUR','BEIGE') 
  
      CALL PSETC('CONTOUR','OFF')
      CALL PSETC('CONTOUR_LEVEL_SELECTION_TYPE','LEVEL_LIST')
      CALL PSETC('CONTOUR_HILO','OFF')
      CALL PSETC('CONTOUR_SHADE','ON')

      IF ( index(mode,'gpsro') .ge. 1 .or. TRIM(mode) == 'rh2m' ) THEN 
        CALL PSETR('CONTOUR_SHADE_DOT_SIZE',0.15)
        CALL PSETC('CONTOUR_SHADE_TECHNIQUE','CELL_SHADING')
        if (lgridshading) CALL PSETC('CONTOUR_SHADE_TECHNIQUE','GRID_SHADING')
        CALL PSETC('CONTOUR_SHADE_CELL_METHOD','INTERPOLATE')
        CALL PSETR('CONTOUR_SHADE_CELL_RESOLUTION',15.)
        CALL PSETC('CONTOUR_SHADE_METHOD','DOT')
      ELSE
        CALL PSETR('CONTOUR_SHADE_DOT_SIZE',0.15)
        CALL PSETC('CONTOUR_SHADE_TECHNIQUE','CELL_SHADING')
        if (lgridshading) CALL PSETC('CONTOUR_SHADE_TECHNIQUE','GRID_SHADING')
        CALL PSETC('CONTOUR_SHADE_CELL_METHOD','INTERPOLATE')
        CALL PSETR('CONTOUR_SHADE_CELL_RESOLUTION',15.)
        CALL PSETC('CONTOUR_SHADE_METHOD','DOT')
      ENDIF

      CALL PSETC('CONTOUR_LABEL_QUALITY','HIGH')
      CALL PSETC('INPUT_FIELD_ORGANIZATION','REGULAR')
      CALL PSETR('INPUT_FIELD_INITIAL_LONGITUDE',zgrwest)
      CALL PSETR('INPUT_FIELD_INITIAL_LATITUDE',zgrnorth)
      CALL PSETR('INPUT_FIELD_LONGITUDE_STEP',zglon)
      CALL PSETR('INPUT_FIELD_LATITUDE_STEP',-1*zglat)

! Create the title text lines
!-----------------------------
      CALL PSETR('TEXT_REAL_1',zmin)
      CALL PSETR('TEXT_REAL_2',zmax)
      CALL PSETR('TEXT_REAL_3',zmean)

      CALL PSETC('TEXT_CHARACTER_1',TRIM(ctitle1))
      CALL PSETC('TEXT_CHARACTER_2',TRIM(ctitle2))
      CALL PSETC('TEXT_CHARACTER_3',TRIM(ctitle3))
      CALL PSETC('TEXT_CHARACTER_4',TRIM(ctext))

      CALL PSETI('TEXT_LINE_COUNT',5)
      CALL PSETC('TEXT_LINE_1','@TEXT_CHARACTER_1@')
      CALL PSETC('TEXT_LINE_2','@TEXT_CHARACTER_2@')
      CALL PSETC('TEXT_LINE_3','@TEXT_CHARACTER_3@')
      CALL PSETC('TEXT_LINE_4','@TEXT_CHARACTER_4@')
      IF (zmean /= miss_val ) THEN
         CALL PSETC('TEXT_LINE_5', 'Min:   @TEXT_REAL_1@ '//&
                                '         '              //&
                                'Max:   @TEXT_REAL_2@ '//&
                                '         '              //&
                                'Mean:   @TEXT_REAL_3@')
      ELSE
         CALL PSETC('TEXT_LINE_5', 'Min:   @TEXT_REAL_1@ '//&
                                '         '              //&
                                'Max:   @TEXT_REAL_2@ ')
      ENDIF
      if (lplot_title) CALL PTEXT

! Plotting of data.
!-----------------------------
      if ((zmax1 == miss_val .and. zmin1 == miss_val)  .or. (zmax1 == 0. .and. zmin1 == 0.)) ARRAY=miss_val
      CALL PSET2R('INPUT_FIELD',ARRAY,nrlon,nrlat)

! set contour intervals
! check if field with +/- values
      if ((zmax1 == miss_val .and. zmin1 == miss_val)  .or. (zmax1 == 0. .and. zmin1 == 0.)) then
         zmax1= 5.
         zmin1=-5.
         cint=0.5
         do level=1,ncolours
            levels(level)=zmin1+cint*level
         enddo
      endif
      IF (zmin1 == zmax1) then
        zmax1=2*zmax1
        zmin1=zmin1-zmin1
        zmax2=zmax1
        zmin2=zmin1
      ENDIF  

      IF ((cmin == -99. .and. cint == -99.) .or. cmin == -88) THEN
         if ( zmax2 .gt. 0. .and. zmin2 .lt. 0.) then
           cint=-1*zmin2/(floor(ncolours/2.)+1.)
            DO level=floor(ncolours/2.)-1,1,-1
              levels(level)=-cint*(floor(ncolours/2.)-level)
            ENDDO
            DO level=2+floor(ncolours/2.),ncolours
              levels(level)=cint*(level-1-floor(ncolours/2.))
            ENDDO
            levels(1)=min(zmin1,levels(1))
            levels(ncolours)=max(zmax1,levels(ncolours))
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
            cint=(zmax2-zmin2)/real(ncolours)
            if (cfield_name == "number") then
        !       cint=int(cint)+1
            endif
            if (cint==0.) then
              cint=0.01
            endif
            if ( zmax2 .gt. 0 .and. zmax1 .lt. 0. ) zmax2=zmax1
            if ( zmin2 .lt. 0 .and. zmin1 .gt. 0. ) zmin2=zmin1
            DO level=1,ncolours
               levels(level)=zmin2+cint*(level-1)
            ENDDO
            levels(1)=zmin1
            if (cfield_name == "number") levels(1)=max(zmin2, 0.2)
            levels(ncolours)=max(zmax1,levels(ncolours))
            if (levels(1)==0.) levels(1)=0.01
            CALL PSET1R('CONTOUR_LEVEL_LIST', levels, ncolours)
            CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
            CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',colours,ncolours)
            CALL PSETC('LEGEND_TEXT_FORMAT','(f7.2)')
            if (cint .lt. 0.01) CALL PSETC('LEGEND_TEXT_FORMAT','(f9.4)')
            if (cint .gt. 1000) CALL PSETC('LEGEND_TEXT_FORMAT','(I6)')
         endif
      ELSEIF (cmin == -99.) THEN
         if (cfield_name == "number") then
            cint=int(cint)+1
            zmin1=max(zmin1, 1.)
         endif
         levels(1)=zmin1
         DO level=2,ncolours
             levels(level)=zmin1+((level-1)*cint)
         ENDDO
         levels(1)=min(zmin1,levels(1))
         levels(ncolours)=max(zmax1,levels(ncolours))
         CALL PSET1R('CONTOUR_LEVEL_LIST', levels, ncolours)
         CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST',colours,ncolours)
         CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD','LIST')
         CALL PSETC ('LEGEND_DISPLAY_TYPE','CONTINUOUS')
         CALL PSETC('LEGEND_TEXT_FORMAT','(f7.2)')
         if (cint .lt. 0.01) CALL PSETC('LEGEND_TEXT_FORMAT','(f9.4)')
         if (cint .gt. 1000) CALL PSETC('LEGEND_TEXT_FORMAT','(I6)')
      ELSE
         if (cfield_name == "number") cint=int(cint)+1
         DO level=1,ncolours
            levels(level)=cmin+cint*(level-1)
         ENDDO
         if (lplot_outl) then
          levels(1)=min(zmin1,levels(1))
          levels(ncolours)=max(zmax1,levels(ncolours))
         endif
         CALL PSET1R('CONTOUR_LEVEL_LIST', levels, ncolours)
         CALL PSET1C('CONTOUR_SHADE_COLOUR_LIST', colours, ncolours)
         CALL PSETC('CONTOUR_SHADE_COLOUR_METHOD', 'LIST')
         CALL PSETC ('LEGEND_DISPLAY_TYPE','CONTINUOUS')
         CALL PSETC('LEGEND_TEXT_FORMAT','(f7.2)')
         if (cint .lt. 0.01) CALL PSETC('LEGEND_TEXT_FORMAT','(f9.4)')
         if (cint .gt. 1000) CALL PSETC('LEGEND_TEXT_FORMAT','(I6)')
      ENDIF
      CALL PCONT
! plot coastline
      if(.not. plot_land) CALL PCOAST
      CALL PSETC('MAP_COASTLINE_LAND_SHADE','OFF')
      CALL PCOAST

! set new page
      CALL PNEW('PAGE')

  END SUBROUTINE MAGPLT

END PROGRAM obstat_geo_plot
