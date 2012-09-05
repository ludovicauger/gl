PROGRAM obstat_hist_plot

!
! DESCRIPTION
! -----------
!  Produce area averaged time series of statistics from obstat gridded statistics in GRIB2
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
! M. DAHOUI        ECMWF         200906          *Original based on satmon sat_hist_plot.F90*

  use grib_api
  use mod_obstat_plot
  use String_Utility

  implicit none


! Panels related definitions (provided through the namelist) and driven by the script hist_templates
  integer :: nbpanels                    ,&! number of panels requested by the user
             c_nbc(npanel)               ,&! number of curves per panel      
             ncurves(npanel)               ! number of curves for each panel

  character (len=20):: c1_var(maxlines),c2_var(maxlines),&! variable to plot
                       c3_var(maxlines),c4_var(maxlines)  ! variable to plot
  character (len=20):: c1_tit(maxlines),c2_tit(maxlines),&! titles of variables to plot
                       c3_tit(maxlines),c4_tit(maxlines)  ! titles of variables to plot
  character (len=20):: c1_clr(maxlines),c2_clr(maxlines),&! colours of variables to plot 
                       c3_clr(maxlines),c4_clr(maxlines)  ! colours of variables to plot
  character (len=20):: c1_sty(maxlines),c2_sty(maxlines),&! style type of curves for variables to plot 
                       c3_sty(maxlines),c4_sty(maxlines)  ! style ype of curves for variables to plot

  real    :: fac_data      ! multiplication factor (=1 by default)

! scaling variables
! 1. Variables for grid specification
  real    ::                &
    cint_1(maxchan)=-99.   ,&! contour interval (for field 1)
    cint_2(maxchan)=-99.   ,&! contour interval (for field 2)
    cint_3(maxchan)=-99.   ,&! contour interval (for field 3)
    cint_4(maxchan)=-99.   ,&! contour interval (for field 4)
    cmin_1(maxchan)=-99.   ,&! minimum value for field 1 (=-99. if +/- plot)
    ninc_1(maxchan)=-99.   ,&! maximum value for field 1 (=-99. if +/- pobslot)
    cmin_2(maxchan)=-99.   ,&! minimum value for field 2 (=-99. if +/- plot)
    ninc_2(maxchan)=-99.   ,&! maximum value for field 2 (=-99. if +/- plot)
    cmin_3(maxchan)=-99.   ,&! minimum value for field 3 (=-99. if +/- plot)
    ninc_3(maxchan)=-99.   ,&! maximum value for field 3 (=-99. if +/- plot)
    cmin_4(maxchan)=-99.   ,&! minimum value for field 4 (=-99. if +/- plot)
    ninc_4(maxchan)=-99.   ,&! maximum value for field 4 (=-99. if +/- plot)
    fac(maxfields)=1.        ! scaling factor for each field read

  character (len=20) :: mode

  character (len=240):: file_gr(2) ! GRIB2 input file (max=2)


  integer :: i, j, jf, jff, it, is, ig
  integer :: ii, ip, ict, iret, ich
  integer :: ichan,ichan1
  integer :: nsats,isat,iarea,iflag,ifov

  integer :: itime_shift

  integer, allocatable :: times(:)

  real    :: zrms

  ! variables for time accounting
  integer :: k1,k2,k3
  real    :: ztime,ztprev,timsoft

  real    :: pres_bb, pres_tt

  real      ::                     &
    cmin(npanel)=1.               ,&! min value per panel
    ninc(npanel)=1.               ,&! max value per panel
    cint(npanel)=1.                 ! int value per panel

  real, allocatable  ::            &
           plotarr(:,:,:)         ,&! holding intermediate statistics
           plotarr2(:,:,:)        ,&! holding intermediate statistics
           znum(:,:,:)            ,&! holding intermediate statistics
           plotarray(:,:,:)         ! holding statistics to plot

  character (len=240):: mode_title
  character (len=80) :: ctext_h=" ",cpres="",ctext_fov=" "
  character (len=7)  :: ctop, cbot
  character (len=10) :: cdate_start, cdate_end
  character (len=30) :: clegend(npanel,maxlines)        ,&
                        ccolor(npanel,maxlines)='BLUE'  ,&
                        cstyle(npanel,maxlines)='solid' 
  character (len=50) :: cdata
  character (len=10) :: ctem            !   
  character (len=10) :: areaname(maxarea)=''
  character (len=3)  :: cgroupstat      ! switch to group statistics from different sats/sensors/channels
  character (len=19) :: cstart, cend
  character (len=50) :: cdummy          ! local string variables
  character (len=7)  :: chan_suffix

  logical :: l_stdv(maxfields)=.false., l_rms(maxfields)=.false.
  logical :: l_bias, l_norm(4)=.true.
  logical :: l_count(4)=.false.
  logical :: lctime, ldata(2)
  logical :: level_found
  logical, allocatable :: mask(:,:,:,:),mask_pt(:,:,:)

! Namelists
!-------------------------------------------------------------------------------
  NAMELIST /input/mode,file_gr,ctitle,nsat,lsolt,cgroupstat
  NAMELIST /selection/nselect,isel_chan,isel_chan2,nsurf,isel_surf,&
                 nuser_flags,cuser_flags,narea,zarea_lonwest      ,&
                 zarea_loneast,zarea_latnorth,zarea_latsouth      ,&
                 areaname,nflag,isel_flag,pres_t,pres_b,isel_fov  ,&
                 fovsize,gpsvertbin,orbitmode
  NAMELIST /dates/date_start,date_end,step
  NAMELIST /plot/cint_1,cmin_1,ninc_1,cint_2,cmin_2,ninc_2,cint_3 ,&
          cmin_3,ninc_3,cint_4,cmin_4,ninc_4,nbpanels,c_nbc,c1_var,&
          c2_var,c3_var,c4_var,c1_tit,c2_tit,c3_tit,c4_tit,c1_clr ,&
          c2_clr,c3_clr,c4_clr,c1_sty,c2_sty,c3_sty,c4_sty        ,&
          autoscale,fac_data,y_tit

!-------------------------------------------------------------------------------
! Begin program sat_hist_plot
!-------------------------------------------------------------------------------
! start timer
!call system_clock(k1,k2,k3)
!if (k3/=0) then
!  ztime=float(k1)/float(k2)
!else
!  ztime=0.
!endif
!ztprev=ztime
write(0,*) 'BEGIN of sat_hist_plot'

!-------------------------------------------------------------------------------
! Section 1: Setup from namelist and definitions here
!-------------------------------------------------------------------------------
! Section 1.1: read namelist input parameters and initialise fields
!-------------------------------------------------------------------------------
  read(*,input,end=10)
10 continue

  read(*,selection,end=11)
11 continue

  read(*,dates,end=12)
12 continue

  read(*,plot,end=13)
13 continue

  MODE=strlowcase(MODE)     ! convert MODE to lowercase

  isel_fov(1)=int(isel_fov(1)*fovsize) ! construct the selected FOV

  allocate(csurf(maxfiles,nsurf))
  allocate(cflag(maxfiles,nflag))
  csens(:)=""
  csat(:)=""
  cexpver(:)=""

! number of input files
  nfile=1
  if (TRIM(file_gr(2)) /= 'none') nfile=2
  
! Definition of required fields
  nfields=1
! Panel 1 settings
  ncurves(1) = c_nbc(1)
  do i=1, ncurves(1)
   do ig=1, nfile
     ii=i+(ig-1)*ncurves(1)
     clegend(1,ii) = trim(c1_tit(i))        
     ccolor(1,ii)  = trim(c1_clr(i))      
     cstyle(1,ii)  = trim(c1_sty(i))
     cfields(1,ii) = trim(c1_var(i))
     if (index(cfields(1,ii),'count') .ge. 1) l_count(1)=.true.
     if (index(cfields(1,ii),'obs') .ge. 1 .and. &
        & index(mode,'gpsro') .ge. 1 .and. .not.lplot_normalized) l_norm(1)=.false.
     if (ig ==1) then
       fields_idx(nfields) = nfields
       cfields_in(nfields)=cfields(1,ii)
       nfields=nfields+1
     endif
   enddo
  enddo

! Panel 2 settings
  if (nbpanels .ge. 2) then
    ncurves(2) = c_nbc(2)
    do I=1, ncurves(2)
     do ig=1, nfile
      ii=i+(ig-1)*ncurves(2)
      clegend(2,ii) = trim(c2_tit(i))        
      ccolor(2,ii)  = trim(c2_clr(i))      
      cstyle(2,ii)  = trim(c2_sty(i))
      cfields(2,ii) = trim(c2_var(i))
      if (index(cfields(2,ii),'count') .ge. 1) l_count(2)=.true.
      if (index(cfields(2,ii),'obs') .ge. 1 .and. &
        & index(mode,'gpsro') .ge. 1 .and. .not.lplot_normalized) l_norm(2)=.false.
      if (ig ==1) then
        fields_idx(nfields) = nfields
        cfields_in(nfields)=cfields(2,ii)
        nfields=nfields+1
      endif
     enddo
    enddo
  endif

! Panel 3 settings
  if (nbpanels .ge. 3) then
    ncurves(3) = c_nbc(3)
    do I=1, ncurves(3)
     do ig=1, nfile
      ii=i+(ig-1)*ncurves(3)
      clegend(3,ii) = trim(c3_tit(i))         
      ccolor(3,ii)  = trim(c3_clr(i))       
      cstyle(3,ii)  = trim(c3_sty(i))
      cfields(3,ii) = trim(c3_var(i))
      if (index(cfields(3,ii),'count') .ge. 1) l_count(3)=.true.
      if (index(cfields(3,ii),'obs') .ge. 1 .and. &
        & index(mode,'gpsro') .ge. 1 .and. .not.lplot_normalized) l_norm(3)=.false.
      if (ig ==1) then
        fields_idx(nfields) = nfields
        cfields_in(nfields)=cfields(3,ii)
        nfields=nfields+1
      endif
     enddo
    enddo
  endif

! Panel 4 settings
  if (nbpanels .ge. 4) then
    ncurves(4) = c_nbc(4)
    do i=1, ncurves(4)
     do ig=1, nfile
      ii=i+(ig-1)*ncurves(4)
      clegend(4,ii) = trim(c4_tit(i))        
      ccolor(4,ii)  = trim(c4_clr(i))       
      cstyle(4,ii)  = trim(c4_sty(i))
      cfields(4,ii) = trim(c4_var(i))
      if (index(cfields(4,ii),'count') .ge. 1) l_count(4)=.true.
      if (index(cfields(4,ii),'obs') .ge. 1 .and. &
        & index(mode,'gpsro') .ge. 1 .and. .not.lplot_normalized) l_norm(4)=.false.
      if (ig ==1) then
        fields_idx(nfields) = nfields
        cfields_in(nfields)=cfields(4,ii)
        nfields=nfields+1
      endif
     enddo
    enddo
  endif
  nfields=nfields-1

! Check the presence of requested fields and add mandatory ones
  idx_bcor=-1
  idx_vbcor=-1
  idx_fgdep=-1
  idx_andep=-1
  idx_fgdep_stdv=-1
  idx_andep_stdv=-1
  idx_fgdep_bcor=-1
  idx_andep_bcor=-1
  idx_nbr_all=-1
  idx_nbr_disp=-1
  idx_nbr_used=-1
  idx_nbr_active=-1
  idx_fg=-1
  idx_an=-1
  idx_obs=-1
  if (.not.any(cfields_in=='count')) then 
    nfields=nfields+1
    cfields_in(nfields)='count'
  endif
  do jf=1, nfields
    if (index(cfields_in(jf),'stdv') .gt. 1) then
      cdummy=cfields_in(jf)(1:len(trim(cfields_in(jf)))-5)
      l_stdv(jf)=.true.
      l_bias=.false.
      do jff=1, nfields
         if (cfields_in(jff) == cdummy) then
           l_bias=.true.
           fields_idx(jf)=jff
         endif
      enddo
      if (.not.l_bias) then
         nfields=nfields+1
         cfields_in(nfields)=cdummy
         fields_idx(jf)=nfields
      endif
    elseif (index(cfields_in(jf),'rms') .gt. 1) then
      cdummy=cfields_in(jf)(1:len(trim(cfields_in(jf)))-4)
      l_rms(jf)=.true.
      l_bias=.false.
      do jff=1, nfields
         if (cfields_in(jff) == cdummy) then
           l_bias=.true.
           fields_idx(jf)=jff
         endif
      enddo
      if (.not.l_bias) then
         nfields=nfields+1
         cfields_in(nfields)=cdummy
         fields_idx(jf)=nfields
      endif
    endif
  enddo
  do jf=1, nfields
    if (trim(cfields_in(jf)) == 'count' ) then
      idx_nbr=jf
    elseif (trim(cfields_in(jf)) == 'count_displayed' ) then
      idx_nbr_disp=jf
    elseif (trim(cfields_in(jf)) == 'count_all' ) then
      idx_nbr_all=jf
    elseif (trim(cfields_in(jf)) == 'count_active' ) then
      idx_nbr_active=jf
    elseif (trim(cfields_in(jf)) == 'count_used' ) then
      idx_nbr_used=jf
    elseif (trim(cfields_in(jf)) == 'bcor' ) then
      idx_bcor=jf
    elseif (trim(cfields_in(jf)) == 'vbcor' ) then
      idx_vbcor=jf
    elseif (trim(cfields_in(jf)) == 'fgdep' ) then
      idx_fgdep=jf
    elseif (trim(cfields_in(jf)) == 'andep' ) then
      idx_andep=jf
    elseif (trim(cfields_in(jf)) == 'fgdep_stdv' ) then
      idx_fgdep_stdv=jf
    elseif (trim(cfields_in(jf)) == 'andep_stdv' ) then
      idx_andep_stdv=jf
    elseif (trim(cfields_in(jf)) == 'fgdep_bcor' ) then
      idx_fgdep_bcor=jf
    elseif (trim(cfields_in(jf)) == 'andep_bcor' ) then
      idx_andep_bcor=jf
    elseif (trim(cfields_in(jf)) == 'fg' ) then
      idx_fg=jf
    elseif (trim(cfields_in(jf)) == 'an' ) then
      idx_an=jf
    elseif (trim(cfields_in(jf)) == 'obs' ) then
      idx_obs=jf
    endif
  enddo
  if (idx_fgdep_bcor .ne. -1 .and. idx_fgdep == -1 ) then
     nfields=nfields+1
     cfields_in(nfields)='fgdep'
     idx_fgdep=nfields
  elseif ( idx_fgdep_bcor == -1 .and. idx_fgdep .ne. -1) then
     nfields=nfields+1
     cfields_in(nfields)='fgdep_bcor'
     idx_fgdep_bcor=nfields
  endif
  if (idx_andep_bcor .ne. -1 .and. idx_andep == -1 ) then
     nfields=nfields+1
     cfields_in(nfields)='andep'
     idx_andep=nfields
  elseif (idx_andep_bcor == -1 .and. idx_andep .ne. -1 ) then
     nfields=nfields+1
     cfields_in(nfields)='andep_bcor'
     idx_andep_bcor=nfields
  endif
  if (idx_fgdep_bcor .ne. -1  .and. idx_vbcor == -1 ) then
     nfields=nfields+1
     cfields_in(nfields)='vbcor'
     idx_vbcor=nfields
  endif
  if (idx_vbcor .ne. -1 .and. idx_bcor == -1 ) then
     nfields=nfields+1
     cfields_in(nfields)='bcor'
     idx_bcor=nfields
  endif
  if ( idx_andep_bcor .ne. -1 .and. idx_bcor == -1 ) then
     nfields=nfields+1
     cfields_in(nfields)='bcor'
     idx_bcor=nfields
  endif
  if ( idx_fg .ne. -1 .and. idx_fgdep == -1 ) then
     nfields=nfields+1
     cfields_in(nfields)='fgdep'
     idx_fgdep=nfields
  endif
  if ( idx_an .ne. -1 .and. idx_andep == -1 ) then
     nfields=nfields+1
     cfields_in(nfields)='andep'
     idx_andep=nfields
  endif
  if ( (idx_fg .ne. -1 .or. idx_an .ne. -1) .and. idx_obs == -1 ) then
     nfields=nfields+1
     cfields_in(nfields)='obs'
     idx_obs=nfields
  endif

  if ( idx_fgdep_stdv .ne. -1) fields_idx(idx_fgdep_stdv)=idx_fgdep_bcor
  if ( idx_andep_stdv .ne. -1) fields_idx(idx_andep_stdv)=idx_andep_bcor

  do j=1, nbpanels
    do i=1, ncurves(j)
      do jf=1, nfields
        if ( cfields(j,i) == cfields_in(jf) ) ifields_idx(j,i)=jf
      enddo
    enddo
  enddo

  if (mod(step,2)==0) then
   itime_shift=int(step/2.)
  else
    itime_shift=0
  endif

! dates 
  yy1=date_start/1000000
  mm1=(date_start - yy1*1000000)/10000
  dd1=(date_start - yy1*1000000 - mm1*10000)/100
  hh1=date_start - yy1*1000000 - mm1*10000 - dd1*100
  call hourincr(yy1,mm1,dd1,hh1,-1*itime_shift,yy1,mm1,dd1,hh1,iret)
  date_start=yy1*1000000+mm1*10000+dd1*100+hh1
  day_start=yy1*1000000+mm1*10000+dd1*100

  yy2=date_end/1000000
  mm2=(date_end - yy2*1000000)/10000
  dd2=(date_end - yy2*1000000 - mm2*10000)/100
  hh2=date_end - yy2*1000000 - mm2*10000 - dd2*100
  call hourincr(yy2,mm2,dd2,hh2,itime_shift,yy2,mm2,dd2,hh2,iret)
  date_end=yy2*1000000+mm2*10000+dd2*100+hh2
  day_end=yy2*1000000+mm2*10000+dd2*100

  call hourdiff(yy2,mm2,dd2,hh2,yy1,mm1,dd1,hh1,dtime,iret)
  if (iret /= 0) then
     print *,'ERROR in HOURDIFF, date1/2 :',yy1,mm1,dd1,hh1,yy2,mm2,dd2,hh2
     call exit(1)
  endif
  ndates=dtime/step+1
  print *,'Plot time series from/to ',date_start,' ',date_end, &
            ' with ',ndates,' time steps'

  if (.not.allocated(times)) allocate(times(ndates))
  do it=1, ndates
      call HOURINCR(yy1, mm1, dd1, hh1, (it-1)*step,&
      yy2, mm2, dd2, hh2, iret)
      times(it)=yy2*1000000+mm2*10000+dd2*100+hh2
  enddo

  ldata(:)=.false.

! Scaling factor
!---------------
  fac(:)=1.
  csurf(:,:)=""


! Reading data from grib fields
  allocate (statH(maxfiles,maxsats))
  allocate (statH2(maxfiles,maxsats))

! loop over input grib files
  do ig=1, nfile

    call obstat_read_grib(mode,ig,file_gr(ig),ldata(ig))


    ! stop timer
!call system_clock(k1,k2,k3)
!if (k3/=0) then
!  ztime=float(k1)/float(k2)
!else
!  ztime=0.
!endif
!if (ztime<ztprev) ztime=ztime+float(k3)/float(k2)
!   write(*,*) "Time1=", ztime-ztprev

    if (.not.ldata(ig)) then
      write (*,*)  "There is no data for the requested period in file ", ig
      write (*,*)  "Blank plot is being generated"
      zgrnorth(ig)=88.75
      zgrsouth(ig)=-88.75
      zgrwest(ig)=60.00
      zgreast(ig)=300.00
      zglon(ig)=120.00
      zglat(ig)=2.5
      nrlon(ig)=3
      nrlat(ig)=72
      nbrpts(ig)=216
      cflag(ig,:)="No "
      csurf(ig,:)="All surface types"
    endif

  enddo

  ! check if statistics grouping is requested
  if (nselect .gt. 1 .and. trim(cgroupstat) == 'yes') then
     nchannels=1
  else
     nchannels=nselect
  endif

! Define virtual fields (e.g FG and AN  fields)
! uncorrected departures
  do ig=1, nfile
   do isat=1, nsat

!   if bcorctl is not available use bcor instead
    if (.not.lvbcor .and. idx_vbcor/=-1) then
        statH(ig,isat)%array_data(:,idx_vbcor,:,:,:,:,:)=statH(ig,isat)%array_data(:,idx_bcor,:,:,:,:,:)
        if (lmerge_orbit) then
          statH2(ig,isat)%array_data(:,idx_vbcor,:,:,:,:,:)=statH2(ig,isat)%array_data(:,idx_bcor,:,:,:,:,:)
        endif
    endif

    if (idx_vbcor /= -1) then
     where (statH(ig,isat)%array_data(:,idx_fgdep_bcor,:,:,:,:,:) == grib_missing) &
        statH(ig,isat)%array_data(:,idx_fgdep_bcor,:,:,:,:,:)= 0.
     if (lmerge_orbit) then
       where (statH2(ig,isat)%array_data(:,idx_fgdep_bcor,:,:,:,:,:) == grib_missing) &
        statH2(ig,isat)%array_data(:,idx_fgdep_bcor,:,:,:,:,:)= 0.
     endif
    endif
    if (idx_fgdep_bcor .ne. -1 ) then
     statH(ig,isat)%array_data(:,idx_fgdep_bcor,:,:,:,:,:)=statH(ig,isat)%array_data(:,idx_fgdep,:,:,:,:,:)
     where (statH(ig,isat)%array_data(:,idx_fgdep,:,:,:,:,:) /= grib_missing .and. &
        statH(ig,isat)%array_data(:,idx_vbcor,:,:,:,:,:) /= grib_missing ) &
     statH(ig,isat)%array_data(:,idx_fgdep,:,:,:,:,:)=statH(ig,isat)%array_data(:,idx_fgdep,:,:,:,:,:)+&
         statH(ig,isat)%array_data(:,idx_vbcor,:,:,:,:,:)
     if (lmerge_orbit) then
       statH2(ig,isat)%array_data(:,idx_fgdep_bcor,:,:,:,:,:)=statH2(ig,isat)%array_data(:,idx_fgdep,:,:,:,:,:)
       where (statH2(ig,isat)%array_data(:,idx_fgdep,:,:,:,:,:) /= grib_missing .and. &
        statH2(ig,isat)%array_data(:,idx_vbcor,:,:,:,:,:) /= grib_missing ) &
       statH2(ig,isat)%array_data(:,idx_fgdep,:,:,:,:,:)=statH2(ig,isat)%array_data(:,idx_fgdep,:,:,:,:,:)+&
         statH2(ig,isat)%array_data(:,idx_vbcor,:,:,:,:,:)
     endif
    endif
    if (idx_andep_bcor .ne. -1 ) then
     statH(ig,isat)%array_data(:,idx_andep_bcor,:,:,:,:,:)=statH(ig,isat)%array_data(:,idx_andep,:,:,:,:,:)
     where (statH(ig,isat)%array_data(:,idx_andep,:,:,:,:,:) /= grib_missing .and. &
        statH(ig,isat)%array_data(:,idx_bcor,:,:,:,:,:) /= grib_missing ) &
     statH(ig,isat)%array_data(:,idx_andep,:,:,:,:,:)=statH(ig,isat)%array_data(:,idx_andep,:,:,:,:,:)+&
         statH(ig,isat)%array_data(:,idx_bcor,:,:,:,:,:)
     if (lmerge_orbit) then
       statH2(ig,isat)%array_data(:,idx_andep_bcor,:,:,:,:,:)=statH2(ig,isat)%array_data(:,idx_andep,:,:,:,:,:)
       where (statH2(ig,isat)%array_data(:,idx_andep,:,:,:,:,:) /= grib_missing .and. &
        statH2(ig,isat)%array_data(:,idx_bcor,:,:,:,:,:) /= grib_missing ) &
       statH2(ig,isat)%array_data(:,idx_andep,:,:,:,:,:)=statH2(ig,isat)%array_data(:,idx_andep,:,:,:,:,:)+&
         statH2(ig,isat)%array_data(:,idx_bcor,:,:,:,:,:)
     endif
    endif
!  FG and AN are computed here only if they were not present in the GRIB file
    if (idx_fg .ne. -1 ) then
     where (statH(ig,isat)%array_data(:,idx_fgdep,:,:,:,:,:) /= grib_missing .and. &
         statH(ig,isat)%array_data(:,idx_obs,:,:,:,:,:)/=grib_missing .and. &
         statH(ig,isat)%array_data(:,idx_fg,:,:,:,:,:) == 0.) &
         statH(ig,isat)%array_data(:,idx_fg,:,:,:,:,:)=statH(ig,isat)%array_data(:,idx_obs,:,:,:,:,:)-&
         statH(ig,isat)%array_data(:,idx_fgdep,:,:,:,:,:)
     if (lmerge_orbit) then
       where (statH2(ig,isat)%array_data(:,idx_fgdep,:,:,:,:,:) /= grib_missing .and. &
         statH2(ig,isat)%array_data(:,idx_obs,:,:,:,:,:)/=grib_missing .and. &
         statH2(ig,isat)%array_data(:,idx_fg,:,:,:,:,:)==0.) &
         statH2(ig,isat)%array_data(:,idx_fg,:,:,:,:,:)=statH2(ig,isat)%array_data(:,idx_obs,:,:,:,:,:)-&
         statH2(ig,isat)%array_data(:,idx_fgdep,:,:,:,:,:)
     endif
    endif
    if (idx_an .ne. -1 ) then
     where (statH(ig,isat)%array_data(:,idx_andep,:,:,:,:,:) /= grib_missing .and. &
         statH(ig,isat)%array_data(:,idx_obs,:,:,:,:,:)/=grib_missing .and. &
         statH(ig,isat)%array_data(:,idx_an,:,:,:,:,:) == 0.) &
         statH(ig,isat)%array_data(:,idx_an,:,:,:,:,:)=statH(ig,isat)%array_data(:,idx_obs,:,:,:,:,:)-&
         statH(ig,isat)%array_data(:,idx_andep,:,:,:,:,:)
     if (lmerge_orbit) then
       where (statH2(ig,isat)%array_data(:,idx_andep,:,:,:,:,:) /= grib_missing .and. &
         statH2(ig,isat)%array_data(:,idx_obs,:,:,:,:,:)/=grib_missing .and. &
         statH2(ig,isat)%array_data(:,idx_an,:,:,:,:,:) == 0.) &
         statH2(ig,isat)%array_data(:,idx_an,:,:,:,:,:)=statH2(ig,isat)%array_data(:,idx_obs,:,:,:,:,:)-&
         statH2(ig,isat)%array_data(:,idx_andep,:,:,:,:,:)
     endif
    endif
   enddo
  enddo
    ! stop timer
!call system_clock(k1,k2,k3)
!if (k3/=0) then
!  ztime=float(k1)/float(k2)
!else
!  ztime=0.
!endif
!if (ztime<ztprev) ztime=ztime+float(k3)/float(k2)
!   write(*,*) "Time2=", ztime-ztprev

! Allocation of working data arrays
  allocate(mask(nfile,nsat,maxval(nbrpts),ndates))
  allocate(mask_pt(nfile,maxval(nbrpts),ndates))
  allocate(plotarr(nfile,maxfields,ndates)); plotarr=missing_value
  allocate(znum(nfile,maxfields,ndates)); znum=missing_value
  allocate(plotarr2(nfile,maxfields,ndates)); plotarr2=missing_value
  allocate(plotarray(ndates,maxlines,npanel)) ; plotarray=missing_value

!-------------------------------------------------------------------------------
! Time range
!-------------------------------------------------------------------------------
  write (ctem,'(i10)') date_start
  cstart=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  write (ctem,'(i10)') date_end
  cend  =ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  
! Title definition (if the title is not provided by the user)
  if ( trim(ctitle) == " ") then
    ctitle_part1=''
    ctitle_part2=''
    ctitle_part3=''
    ctitle_part4=''
    mode_title=mode
    if ( trim(mode) == 'tb' )       mode_title='RADIANCES'
    if ( trim(mode) == 'o3' )       mode_title='OZONE'
    if ( trim(mode) == 'co' )       mode_title='CO'
    if ( trim(mode) == 'Aerosol' )  mode_title='AEROSOL'
    if ( trim(mode) == 'go3' )      mode_title='GEMS ozone'
    if ( trim(mode) == 'no2' )      mode_title='Nitrogen dioxide'
    if ( trim(mode) == 'co2' )      mode_title='Carbone dioxide'
    if ( trim(mode) == 'gpsros' )   mode_title='Setting RO'
    if ( trim(mode) == 'gpsror' )   mode_title='Rising RO'
    if ( trim(mode) == 'pwc' )   mode_title='Total Column Water Vapor'
    if ( trim(mode) == 'slm' )   mode_title='Soil moisture'

    cstreams(1)='('//trim(cstreams(1))//')'
    if (streams(1) == 0) cstreams(1)='(Global)'
    if (streams(1) == 255) cstreams(1)=''
    ctitle_part1="Statistics for "//' '// trim(mode_title)//'  from '
    ctitle_part2=trim(csat(1))//'/'//trim(csens(1))//' '//trim(cstreams(1))
    ctext='EXP = '//' '//trim(cexpver(1))
    if (nsat .gt. 1) ctitle_part2=trim(csens(1))//' '//trim(cstreams(1))
    if (nfile .gt. 1) then
      cstreams(2)='('//trim(cstreams(2))//')'
      if (streams(2) == 0) cstreams(2)='(Global)'
      if (streams(2) == 255) cstreams(2)=''
      ctitle_part3=' vs '//trim(csat(2))//'/'//trim(csens(2))//' '//trim(cstreams(2))
      if (nsat .gt. 1) ctitle_part3=' vs '//trim(csens(2))//' '//trim(cstreams(2))
      if ( trim(cexpver(1)) /= trim(cexpver(2))) then
        ctext='EXP1('//trim(cexpver(1))//') versus EXP2('//trim(cexpver(2))//')'
      endif
      ctitle4="[Second data set with black symbols]"
    endif
    ctitle1=trim(ctitle_part1)//' '//trim(ctitle_part2)//' '//trim(ctitle_part3)
    if (lsolt) ctitle1="Solar Time "//trim(ctitle1)
  else
    ctext='EXP = '//' '//trim(cexpver(1))
    ctitle1=trim(ctitle)
  endif

  if (orbitmode == 1 .and. trim(mode) == 'gpsro') then
    ctitle1=trim(ctitle1)//" (Rising)"
  elseif ( orbitmode == 1 ) then
    ctitle1=trim(ctitle1)//" (Ascending)"
  endif
  if (orbitmode == 2 .and. trim(mode) == 'gpsro') then
    ctitle1=trim(ctitle1)//" (Setting)"
  elseif ( orbitmode == 2 ) then
    ctitle1=trim(ctitle1)//" (Descending)"
  endif

  call POPEN


 ! loop over requested areas
 loopareas: do iarea=1, narea

! Define grid boxes for the computation of statistics over the selected area
  do ig=1, nfile
   if ( zgrnorth(ig) .lt. zarea_latnorth(iarea)) then
    if ((zgrnorth(ig)+(zglat(ig)/2)) .lt. zarea_latnorth(iarea)) then
      write(*,*)  "Area requested outside statistics domain! 1", zgrnorth(ig), zarea_latnorth(iarea)
      cycle loopareas
    else
      ilat1=1
    endif
   else 
    ilat1=ceiling((zgrnorth(ig)+(zglat(ig)/2)-zarea_latnorth(iarea))/zglat(ig))
   endif
   if ( zgrsouth(ig) .gt. zarea_latsouth(iarea)) then
    if ((zgrsouth(ig)-(zglat(ig)/2)) .gt. zarea_latsouth(iarea)) then
      write(*,*)  "Area requested outside statistics domain! 2", zgrsouth(ig), zarea_latsouth(iarea)
      cycle loopareas
    else
      ilat2=nrlat(ig)
    endif
   else 
     ilat2=floor(abs((zgrsouth(ig)-(zglat(ig)/2)-zarea_latsouth(iarea)))/zglat(ig))
     ilat2=nrlat(ig)-ilat2
   endif
   if ( zgrwest(ig) .gt. zarea_lonwest(iarea) ) then
    if ( (zgrwest(ig)-(zglon(ig)/2)) .gt. zarea_lonwest(iarea) ) then
      write(*,*)  "Area requested outside statistics domain! 3", zgrwest(ig), zarea_lonwest(iarea),&
        & (zgrwest(ig)-(zglon(ig)/2)) 
      cycle loopareas
    else
      ilon1=1
    endif
   else
     ilon1=ceiling((zarea_lonwest(iarea)-zgrwest(ig)+(zglon(ig)/2))/zglon(ig))
   endif
   if ( zgreast(ig) .lt. zarea_loneast(iarea) ) then
    if ( (zgreast(ig)+(zglon(ig)/2)) .lt. zarea_loneast(iarea) ) then
      write(*,*)  "Area requested outside statistics domain! 4", zgreast(ig), zarea_loneast(iarea)
       cycle loopareas
    else
      ilon2=nrlon(ig)
    endif
   else
      ilon2=floor((zgreast(ig)+(zglon(ig)/2)-zarea_loneast(iarea))/zglon(ig))
      ilon2=nrlon(ig)-ilon2
   endif

!   Print *,  "The selected area is=", ilat1, ilat2, ilon1, ilon2

   ! mask the data which are not needed
   mask_pt(ig,:,:)=.false.
   do ilat=1, nrlat(ig)
    do ilon=1, nrlon(ig)
      if (ilat .ge. ilat1 .and. ilat .le. ilat2 ) then
        if (ilon1 .gt. ilon2 .and. (ilon .ge. ilon1 .or. ilon .le. ilon2) ) then
         ip=(ilat-1)*nrlon(ig)+ilon
         mask_pt(ig,ip,:)=.true.
         if (lsolt) mask_pt(ig,ip+nbrpts_in,:)=.true.
        elseif ( ilon .ge. ilon1 .and. ilon .le. ilon2 ) then
         ip=(ilat-1)*nrlon(ig)+ilon
         mask_pt(ig,ip,:)=.true.
         if (lsolt) mask_pt(ig,ip+nbrpts_in,:)=.true.
        endif
      endif
    enddo
   enddo
  enddo
  
  ! loop over surfaces
  loopsurf: do is=1, nsurf
    if (trim(csurf(1,is))=="") then
       write (*,*)  "There is no data for the requested surface type "
       cycle loopsurf
    endif
   if (trim(areaname(iarea)) == '') then
     write(ctitle3,'(4(A,F5.1),3A)') 'Area: lon_w= ',zarea_lonwest(iarea),', lon_e= ',zarea_loneast(iarea),', &
     & lat_s= ',zarea_latsouth(iarea),', lat_n= ',zarea_latnorth(iarea), ' (over ',TRIM(csurf(1,is)),')'
   else
     write(ctitle3,'(2A,4(A,F5.1),3A)') 'Area (',trim(areaname(iarea)),') : &
     & lon_w= ',zarea_lonwest(iarea),', lon_e= ',zarea_loneast(iarea),', &
     & lat_s= ',zarea_latsouth(iarea),', lat_n= ',zarea_latnorth(iarea), ' (over ',TRIM(csurf(1,is)),')'
   endif

   ! loop over chennels (if the grouping is requested nchannels=1)
   do ich=1, nchannels
    write (chan_suffix,'(I4)') isel_chan(ich) 
    if ( trim(mode) == 'tb') then
     if (satellite == 54) then ! MET-7
       if ( isel_chan(ich) == 1 ) WRITE(chan_suffix,'(a)') 'WV'
       if ( isel_chan(ich) == 2 ) WRITE(chan_suffix,'(a)') 'IR'
     elseif (satellite >= 55 .and. satellite < 59) then  ! MET-8 and MET-9
       if (isel_chan(ich) == 1) write(chan_suffix,'(a)') 'IR3.9'
       if (isel_chan(ich) == 2) write(chan_suffix,'(a)') 'WV6.2'
       if (isel_chan(ich) == 3) write(chan_suffix,'(a)') 'WV7.3'
       if (isel_chan(ich) == 4) write(chan_suffix,'(a)') 'IR8.7'
       if (isel_chan(ich) == 5) write(chan_suffix,'(a)') 'IR9.7'
       if (isel_chan(ich) == 6) write(chan_suffix,'(a)') 'IR10.8'
       if (isel_chan(ich) == 7) write(chan_suffix,'(a)') 'IR12.1'
       if (isel_chan(ich) == 8) write(chan_suffix,'(a)') 'IR13.4'
     elseif ( satellite ==171 .or. satellite ==172) then ! MTSAT 1 and 2
       if (isel_chan(ich) == 1) write(chan_suffix,'(a)') 'IR10.8'
       if (isel_chan(ich) == 2) write(chan_suffix,'(a)') 'IR12.0'
       if (isel_chan(ich) == 3) write(chan_suffix,'(a)') 'WV6.8'
       if (isel_chan(ich) == 4) write(chan_suffix,'(a)') 'IR3.8'
     elseif ( satellite >=250 .and. satellite <= 255) then  ! GOES-11 
       if (isel_chan(ich) == 1) write(chan_suffix,'(a)') 'IR3.9'
       if (isel_chan(ich) == 2) write(chan_suffix,'(a)') 'WV6.7'
       if (isel_chan(ich) == 3) write(chan_suffix,'(a)') 'IR10.7'
       if (isel_chan(ich) == 4) write(chan_suffix,'(a)') 'IR12.0'
     elseif ( satellite >=256 .and. satellite < 260 ) then ! GOES-12 and GOES-13
       if (isel_chan(ich) == 1) write(chan_suffix,'(a)') 'IR3.9'
       if (isel_chan(ich) == 2) write(chan_suffix,'(a)') 'WV6.7'
       if (isel_chan(ich) == 3) write(chan_suffix,'(a)') 'IR10.7'
       if (isel_chan(ich) == 4) write(chan_suffix,'(a)') 'IR13.3'
     endif
    endif

    do iflag=1, nflag

      ctitle_part2=''
      ctitle_part3=''
      ctitle_part4=''

      if (llpress) then
        ctitle_part2='Level = '
        if (nselect .gt. 1) ctitle_part2='Levels = '
        pres_tt=pres_t(ich)/100.
        pres_bb=pres_b(nselect)/100.
        WRITE(ctop,'(F7.2)') pres_tt
        WRITE(cbot,'(F7.2)') pres_bb
        ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' hPa'
      elseif (index(mode,'gpsro') .ge. 1) then
        ctitle_part2='Impact height = '
        if (nselect .gt. 1) ctitle_part2='Impact heights = '
        write(ctop,'(I4)') isel_chan(1)*gpsvertbin/1000
        ctitle_part3=TRIM(ADJUSTL(ctop))//' Km'
        if (nselect .gt. 1) write(cbot,'(I4)') isel_chan(nselect)*gpsvertbin/1000
        if (nselect .gt. 1) ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))//' Km'
      elseif (index(mode,'10mwindspeed') .ge. 1) then
        ctitle_part2='Best ambiguous wind'
        ctitle_part3=''
      else
        ctitle_part2='Channel = '
        if (nselect .gt. 1) ctitle_part2='Channels = '
!        write(ctop,'(I4)') isel_chan(1)
        write(ctop,'(a)') chan_suffix
        ctitle_part3=TRIM(ADJUSTL(ctop))
        if (nselect .gt. 1) write(cbot,'(I4)') isel_chan(nselect)
        if (nselect .gt. 1) ctitle_part3=TRIM(ADJUSTL(ctop))//' - '//TRIM(ADJUSTL(cbot))
      endif
      if (isel_fov(1) /= 0) then
         write(ctitle_part4,'(A,I2.2,A,I2.2,A)') '(FOVS: ',int(isel_fov(1)-fovsize),'-',isel_fov(1),')'
      endif
      if (nfile==2 .and. isel_chan(ich) /= isel_chan2(ich)) then
        write(ctitle_part2,'(A,I4.4)') 'Chan ', isel_chan(ich)
        write(ctitle_part3,'(A,I4.4)') ' vs Chan ',isel_chan2(ich)
        if ( trim(csens(1)) /= trim(csens(2)) ) &
          write(ctitle_part2,'(A,I4.4,3A,I4.4,A)') 'Chan ', isel_chan(ich),' [', trim(csens(1))
          write(ctitle_part3,'(A,I4.4,3A,I4.4,A)') 'vs Chan ', isel_chan2(ich),' [', trim(csens(2))
      endif
      ctext_h=trim(ctitle_part2)//''//trim(ctitle_part3)//''//trim(ctitle_part4)
     
!     Generic title (line 2) for gpsro data counts
      if (nbpanels == 1 .and. index(mode,'gpsro') .ge. 1) ctext_h="Data counts"
      ctext_h=trim(ctext_h)//', '//trim(cflag(1,iflag))//' data'
      write(cstep,'(A,I3,A)') "[ time step = ",step," hours ]"
      ctitle2=trim(ctext_h)//" "//trim(cstep)

! normalise data over the selected area
      !loop over input files
      do ig=1, nfile
       plotarr(ig,:,:)=0.
       plotarr2(ig,:,:)=0.
       znum(ig,:,:)=0.
       ! loop over fields
       do jf=1, nfields
         ! loop over satellites
        do isat=1, nsat
          ! loop over FOvs
         do ifov=1, nfov
          ! loop over grid points
          do ip=1,nbrpts(ig)
            do ichan=1, nselect-nchannels+1
             if ( nchannels == nselect ) then
               ichan1=ich
             else
               ichan1=ichan
             endif
             ! loop over times
             do it=1, ndates
              do ict=(it-1)*ntime_av+1, it*ntime_av
              if (ltimes(ig,ict) .and. mask_pt(ig,ip,1)) then
                if (jf == idx_nbr_all .or. jf == idx_nbr_used .or. jf == idx_nbr_active .or. jf == idx_nbr_passive ) then
                  if ( statH(ig,isat)%array_data(ifov,jf,is,ichan1,1,ip,ict) /= grib_missing) then
                    znum(ig,jf,it)=znum(ig,jf,it)+statH(ig,isat)%array_data(ifov,jf,is,ichan1,1,ip,ict)
                    plotarr(ig,jf,it)=plotarr(ig,jf,it)+statH(ig,isat)%array_data(ifov,jf,is,ichan1,1,ip,ict)
                  endif
                  if ( lmerge_orbit .and. statH2(ig,isat)%array_data(ifov,jf,is,ichan1,1,ip,ict) /= grib_missing) then
                    znum(ig,jf,it)=znum(ig,jf,it)+statH2(ig,isat)%array_data(ifov,jf,is,ichan1,1,ip,ict)
                    plotarr(ig,jf,it)=plotarr(ig,jf,it)+statH2(ig,isat)%array_data(ifov,jf,is,ichan1,1,ip,ict)
                  endif
                elseif (jf == idx_nbr .or. jf == idx_nbr_disp) then
                  if ( statH(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict) /= grib_missing) then
                    znum(ig,jf,it)=znum(ig,jf,it)+statH(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict)
                    plotarr(ig,jf,it)=plotarr(ig,jf,it)+statH(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict)
                  endif
                  if ( lmerge_orbit .and. statH2(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict) /= grib_missing) then
                    znum(ig,jf,it)=znum(ig,jf,it)+statH2(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict)
                    plotarr(ig,jf,it)=plotarr(ig,jf,it)+statH2(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict)
                  endif
                elseif (l_stdv(jf) .or. l_rms(jf)) then
                  if ( statH(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict) /= grib_missing .and. &
                   statH(ig,isat)%array_data(ifov,fields_idx(jf),is,ichan1,iflag,ip,ict) /= grib_missing .and. &
                    statH(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict) /= 0. .and. &
                    statH(ig,isat)%array_data(ifov,fields_idx(jf),is,ichan1,iflag,ip,ict) /= 0.) then
                    znum(ig,jf,it)=znum(ig,jf,it)+statH(ig,isat)%array_data(ifov,idx_nbr,is,ichan1,iflag,ip,ict)
                    zrms=(statH(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict)**2)+&
                       (statH(ig,isat)%array_data(ifov,fields_idx(jf),is,ichan1,iflag,ip,ict)**2)
                    zrms=zrms*statH(ig,isat)%array_data(ifov,idx_nbr,is,ichan1,iflag,ip,ict)
                    plotarr(ig,jf,it)=plotarr(ig,jf,it)+zrms
                    plotarr2(ig,jf,it)=plotarr2(ig,jf,it)+statH(ig,isat)%array_data(ifov,fields_idx(jf),is,ichan1,iflag,ip,ict)*&
                        statH(ig,isat)%array_data(ifov,idx_nbr,is,ichan1,iflag,ip,ict)
                  endif
                  if ( lmerge_orbit .and. statH2(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict) /= grib_missing .and. &
                   statH2(ig,isat)%array_data(ifov,fields_idx(jf),is,ichan1,iflag,ip,ict) /= grib_missing .and. &
                    statH2(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict) /= 0. .and. &
                   statH2(ig,isat)%array_data(ifov,fields_idx(jf),is,ichan1,iflag,ip,ict) /= 0.) then
                    znum(ig,jf,it)=znum(ig,jf,it)+statH2(ig,isat)%array_data(ifov,idx_nbr,is,ichan1,iflag,ip,ict)
                    zrms=(statH2(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict)**2)+&
                        (statH2(ig,isat)%array_data(ifov,fields_idx(jf),is,ichan1,iflag,ip,ict)**2)
                    zrms=zrms*statH2(ig,isat)%array_data(ifov,idx_nbr,is,ichan1,iflag,ip,ict)
                    plotarr(ig,jf,it)=plotarr(ig,jf,it)+zrms
                    plotarr2(ig,jf,it)=plotarr2(ig,jf,it)+statH2(ig,isat)%array_data(ifov,fields_idx(jf),is,ichan1,iflag,ip,ict)*&
                        statH2(ig,isat)%array_data(ifov,idx_nbr,is,ichan1,iflag,ip,ict)
                  endif
                else
                  if ( statH(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict) /= grib_missing .and. &
                      statH(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict) /= 0. ) then
                    znum(ig,jf,it)=znum(ig,jf,it)+statH(ig,isat)%array_data(ifov,idx_nbr,is,ichan1,iflag,ip,ict)
                    plotarr(ig,jf,it)=plotarr(ig,jf,it)+&
                     statH(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict)*statH(ig,isat)%array_data(ifov,idx_nbr,is,ichan1, &
                      & iflag,ip,ict)
                  endif
                  if ( lmerge_orbit .and. statH2(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict) /= grib_missing .and. &
                     statH2(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict) /= 0. ) then
                    znum(ig,jf,it)=znum(ig,jf,it)+statH2(ig,isat)%array_data(ifov,idx_nbr,is,ichan1,iflag,ip,ict)
                    plotarr(ig,jf,it)=plotarr(ig,jf,it)+&
                     statH2(ig,isat)%array_data(ifov,jf,is,ichan1,iflag,ip,ict)*statH2(ig,isat)%array_data(ifov,idx_nbr,is, &
                       & ichan1,iflag,ip,ict)
                  endif
                endif
              endif
              enddo
             enddo  ! end loop times
            enddo  ! end loop grid points
           enddo
          enddo  ! end loop satellites
        enddo  ! end loop fields

        ! get the final statistics for the selected area
        do it=1,ndates
          if ( znum(ig,jf,it) /= 0 ) then
            if ( jf == idx_nbr .or. jf == idx_nbr_disp .or. jf == idx_nbr_all .or.  &
                 jf == idx_nbr_used .or. jf == idx_nbr_active .or. jf == idx_nbr_passive) then
              plotarr(ig,jf,it)=plotarr(ig,jf,it)
            elseif (.not.l_stdv(jf) .and. .not.l_rms(jf)) then
              plotarr(ig,jf,it)=plotarr(ig,jf,it)/znum(ig,jf,it)
              plotarr(ig,jf,it)=fac_data*plotarr(ig,jf,it)
            elseif (l_stdv(jf) .or. l_rms(jf)) then
              plotarr2(ig,jf,it)=plotarr2(ig,jf,it)/znum(ig,jf,it)
              plotarr(ig,jf,it)=(plotarr(ig,jf,it)/znum(ig,jf,it))-(plotarr2(ig,jf,it)**2)
              plotarr(ig,jf,it)=sqrt(max(0., plotarr(ig,jf,it)))
              plotarr(ig,jf,it)=fac_data*plotarr(ig,jf,it)
            endif
          else
            plotarr(ig,jf,it)=missing_value
          endif
        enddo
       enddo
      enddo

      ! assign the the appropriate panels and curves
      do j=1, nbpanels
        do i=1, ncurves(j)
          do it=1, ndates
           do ig=1, nfile
             ii=i+(ig-1)*ncurves(j)
             plotarray(it,ii,j)=plotarr(ig,ifields_idx(j,i),it)
           enddo
          enddo
        enddo
        ! temporary solution to produce GPSRO number of profiles. This can be obtained by deviding the data counts
        ! associated to one level by 5 (according to Sean Healy)
        if (nbpanels == 1 .and. index(mode,'gpsro') .ge. 1) then
           where (plotarray /= missing_value) plotarray=plotarray/5.
        endif

        ! define scales
        select case (cfields(j,1))
        case('obs','fg','an')
           cmin(j)=cmin_3(ich) ; ninc(j)=ninc_3(1) ; cint(j)=cint_3(ich)
        case ('fgdep','andep','fgdep_bcor','andep_bcor','bcor')
           cmin(j)=cmin_1(ich) ; ninc(j)=ninc_1(1) ; cint(j)=cint_1(ich)
        case ('fgdep_stdv','andep_stdv','obs_stdv','bcor_stdv')
           cmin(j)=cmin_2(ich) ; ninc(j)=ninc_2(1) ; cint(j)=cint_2(ich)
        case ('count_all','count_used','count_active','count_passive','count_displayed','count')
           cmin(j)=cmin_4(ich) ; ninc(j)=ninc_4(1) ; cint(j)=cint_4(ich)
        end select 
       enddo

        ! Perform the plotting
        call mag_hist_plot(mode,nfile,ndates,maxlines,nbpanels,plotarray,clegend  ,&
                 cint,cmin,ninc,ncurves*nfile,ccolor,cstyle,cstart,cend,times     ,&
                 ctitle1,ctitle2,ctitle3,ctext,y_tit,l_count(1:nbpanels),l_norm(1:nbpanels),isel_flag(iflag))

    enddo          !close channels loop
   enddo           !close flags loop
  enddo loopsurf   !close surfaces loop
 enddo loopareas   !close areas loop


 call pclose

 ! deallocate arrays
 do ig=1, nfile
  do isat=1, nsat
    if (associated(statH(ig,isat)%array_data)) deallocate(statH(ig,isat)%array_data)
  enddo
 enddo
 if (allocated(plotarray)) deallocate (plotarray)
 if (allocated(plotarr)) deallocate(plotarr)
 if (allocated(plotarr2)) deallocate(plotarr2)

    ! stop timer
!call system_clock(k1,k2,k3)
!if (k3/=0) then
!  ztime=float(k1)/float(k2)
!else
!  ztime=0.
!endif
!if (ztime<ztprev) ztime=ztime+float(k3)/float(k2)
!   write(*,*) "Time4=", ztime-ztprev


 contains

 subroutine mag_hist_plot(mode,nfile,ndates,nlines,npanels,array,clegend  ,&
                       cint,cmin,ninc,ncurves,ccolor,cstyle         ,&
                       cstart,cend,times                            ,&
                       ctitle1,ctitle2,ctitle3,ctext,y_tit,l_count,l_norm,flag_in)

!-------------------------------------------------------------------------------
!
! Description:
!   Plots four panels of timeseries with the given arrays, legends, y-text
!   (Based on old plotroutines, more generalized here)
!
! Author : Christina K"opken
!
! History:
! Version    cdate       Name
! ---------- ---------- ----
! Initial    20010813   Christina K"opken
!            20030313   mod   Removing drop out of missing data from geos
!===============================================================================
!
! Declarations:
!===============================================================================

!IMPLICIT NONE

  real, intent(inout) ::             &
    array(ndates,nlines,npanels)    ,&!
    cmin(npanels),ninc(npanels),cint(npanels)


  integer, intent(in) :: &
    npanels             ,&!
    nlines              ,&!
    ndates              ,&!
    nfile               ,&!
    ncurves(npanels)    ,&!
    times(ndates)

  integer, intent(in) :: flag_in

  logical, intent(in) :: l_count(npanels), l_norm(npanels)

  character(len=*),intent(in)  :: mode,ctitle1,ctitle2,ctitle3,ctext
  character(len=*),intent(in)  :: y_tit(npanels)
  character(len=30),intent(in) :: clegend(npanel,nlines), &
                                  ccolor(npanel,nlines),cstyle(npanel,nlines)

! Local variables
!----------------------
  character(len=19) :: &
    cdate(ndates)  ,&
    axis_date_position(ndates),&
    cstart        ,&
    cend          

  character(len=11)  :: lpap
  integer, PARAMETER :: nplotx = 1        ! number of plots in the x direction
  integer            :: nploty            ! number of plots in the y direction
  real, PARAMETER    :: xoffy = 2.8       ! offset of each plot
  real, PARAMETER    :: yoffx = 1.3
  real               :: px, py, yleg, psubx, psuby, tick
  real               :: xpos(100), ypos(100)
  character(len=10)  :: ctem,grid_date

  integer ::  & 
    nplot    ,&!
    i,j,jj,np,&
    ngrid, npa

!-------------------------------------------------------------------------------
! Begin Subroutine mag_hist_plot
!-------------------------------------------------------------------------------

   if (npanels > 4) then
     print *,'mag_hist_plot is done for 4 panels, fixed, sorry'
     print *,'Needs modifying of page layout !'
     STOP
   endif

   np=npanels

!------------------------------------------------------------------------------
! Section 3: INITIALIZE PLOTTING
!------------------------------------------------------------------------------
 lpap='A4'
  if ((lpap(1:1) == 't') .or. (lpap(1:1) == 'T')) then
    px = 29.7
    py = 21.0
    call psetc ('ps_device',    'ps_a4')
  elseif ((lpap(1:2) == 'A4') .or. (lpap(1:2) == 'a4')) then
    py = 29.7
    px = 21.0
    if (np==1) then
      py = 14.7
      px = 21.0
    elseif (np==2) then
      py = 20.7
      px = 21.0
    elseif (np==3) then
      py = 26.7
      px = 21.0
    endif
    call psetc ('ps_device',    'ps_a4')
  elseif ((lpap(1:2) == 'A3') .or. (lpap(1:2) == 'a3')) then
    lpap = 'PS_COL_A3'
    px = 29.7
    py = 42.0
    call psetc ('ps_device',    'ps_a3')
  else
    write(6,*) 'Illegal plot option...abort'
    stop
  endif
  CALL psetc ('output_format','ps')
  call psetc ('ps_file_name', 'ps')
  call psetc('layout','positional')
  call psetc('plot_start','top')
  call psetr('super_page_y_length',py)
  call psetr('super_page_x_length',px)
  call psetc('page_frame_colour','black')
  call psetc('page_id_line','off')
  call psetc('page_id_line_system_plot','off')
  call psetc('page_id_line_date_plot','off')
  call psetc('page_id_line_errors_plot','off')
  call psetc('page_id_line_logo_plot','off')
  call psetr('page_id_line_height',0.25)
  call psetc('subpage_map_projection','none')

 
  yleg = 4.                              ! y - length of legend at top of page

! Now set the subpage size
!-----------------------------
  nploty=np
  psubx = (px/real(nplotx))
  psuby = ((py-yleg)/real(nploty))-0.2
  
 
!! Now calculate the page positions for each plot in arrays xpos,ypos
!! Top -> bottom, Top -> bottom etc
!-----------------------------
  nplot = 0
  do i=1, nplotx
    do j=1, nploty
      nplot = nplot + 1
      xpos(nplot) =  0.
      ypos(nplot) = (py-yleg) - real(j)*psuby
    enddo
  enddo
  call psetr('subpage_x_length',psubx-2.*xoffy)
  call psetr('subpage_y_length',psuby-2.*yoffx)
  call psetr('subpage_x_position',xoffy)
  call psetr('subpage_y_position',yoffx)
  call psetr('subpage_x_position',xoffy)
  call psetr('subpage_y_position',yoffx)

!--------------------------------------------------------------------
! Set titles : Plot 2xmax_chan radiance curves for each satid.
!              legend for whole page.
!------------------------------------------------------------------------------

  call psetc('subpage_frame','on')
  call psetc('page_frame','off')
  call psetc('legend','on')            ! magics++ 2.12
  call psetc('LEGEND_BOX_MODE','POSITIONAL')
  call psetr('LEGEND_BOX_X_POSITION',xoffy-1.)
  call psetr('LEGEND_BOX_Y_POSITION',psuby-yoffx+0.2)
  call psetr('LEGEND_BOX_X_LENGTH',psubx-1.5*xoffy)
  call psetr('LEGEND_BOX_Y_LENGTH',1.1)
  call psetc('text_Border','on')
  call pseti('text_line_count',2)
  call psetr('legend_text_height',0.4)
  call pseti('legend_column_count',4)

!------------------------------------------------------------------------------
! Section 4: do the plotting
!------------------------------------------------------------------------------

!  print *,'mag_hist_plot ',trim(ctitle1)
!  print *,'mag_hist_plot ',trim(ctitle2)
!  print *,'mag_hist_plot ',trim(ctitle3)
!  print *,'mag_hist_plot ',trim(ctext)

! Plot fields    
!------------------------------------------------------------------------------

! Set time axis
  ngrid=0
  grid_date='00'
  do jj=1, ndates
     write (ctem,'(i10)') times(jj)
     if (ctem(7:8) /= grid_date) then
       ngrid=ngrid+1
       axis_date_position(ngrid)=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
       grid_date=ctem(7:8)
     endif
     cdate(jj)=ctem(1:4)//'-'//ctem(5:6)//'-'//ctem(7:8)//' '//ctem(9:10)//':00:00'
  enddo

  do nplot = 1,np
! 1st panel

    if (nplot == 1) then
       call psetr('page_x_length',psubx)
       call psetr('page_y_length',psuby+yleg)
       call psetr('page_x_position',xpos(nplot))
       call psetr('page_y_position',ypos(nplot))
       call psetc('text_BorDER','off')
     
       call psetc('text_colour','BLACK')
       call psetr('text_font_size',0.45)
       call pseti('text_line_count',5)
       CALL PSETR('text_font_size',0.45)
       call psetc('text_mode','POSITIONAL')
       CALL PSETR ('TEXT_BOX_X_POSITION',4.0)  
       CALL PSETR ('TEXT_BOX_Y_POSITION',7.+4.-nploty)  
       CALL PSETR ('TEXT_BOX_X_LENGTH',13.0)    
       CALL PSETR ('TEXT_BOX_Y_LENGTH',4.5)    

       call psetr('text_line_height_ratio_1',0.8)
       call psetc('text_line_1',trim(ctitle1))
       call psetr('text_line_height_ratio_2',0.6)
       call psetc('text_line_2',trim(ctitle2))
       call psetr('text_line_height_ratio_3',0.5)
       call psetc('text_line_3',trim(ctitle3))
       call psetr('text_line_height_ratio_4',0.5)
       call psetc('text_line_4',trim(ctext))
       call psetr('text_line_height_ratio_5',0.5)
       call psetc('text_line_5',trim(ctitle4))
       call ptext
    else
       call psetr('page_x_position',xpos(nplot))
       call psetr('page_y_position',ypos(nplot))
    endif
    call psetc('subpage_frame','on')
    call psetc('page_frame','off')

    if (ncurves(nplot) > 0)  then
        npa=nplot
        call panel_plot(mode,nfile,npa,xpos(npa),ypos(npa),ndates,cstart,cend,&
                  axis_date_position(1:ngrid),ngrid ,&
                  cmin(npa),ninc(npa),cint(npa),ncurves(npa)   ,&
                  array(1:ndates,1:ncurves(npa),npa), &
                  cdate,ccolor(npa,1:ncurves(npa))   ,&
                        cstyle(npa,1:ncurves(npa))   ,&
                  y_tit(npa)," ",clegend(npa,1:ncurves(npa)),l_count(npa),l_norm(npa),flag_in)
      endif

    if (nplot == 1) call psetr('page_y_length',psuby)

  enddo

! set new page
  call pnew('super_page')

RETURN
!-------------------------------------------------------------------------------
end SUBROUTINE mag_hist_plot

!-------------------------------------------------------------------------------
SUBROUTINE panel_plot(mode,nfile,noplot,xpos,ypos,ndates,cstart,cend   ,&
                      axis_date_position,ngrid,ymin,ymax,tick    ,&
                      ncurves,z,cdate,ccolor,cstyle              ,&
                      cylab,cy2lab,clegend,l_count,l_norm,flag_in)
!------------------------------------------------------------------------------
! This subroutine plots one panel on a subpage using magics suibroutine
!-------------------------------------------------------------------------------

  IMPLICIT NonE

  integer, intent(in)    :: ndates,ncurves,ngrid,noplot,nfile,flag_in
  real,    intent(inout) :: z(ndates,ncurves)
  real,    intent(in)    :: xpos,ypos
  real,    intent(in)    :: ymin,ymax,tick
  logical, intent(in)    :: l_count, l_norm

  integer                :: i,j,k,ij,ik
  integer                :: icurv
  integer                :: num_valid
  real                   :: scf, zrmean, zrsdev
  real                   :: nbyy, nbmm, nbdd
  real                   :: zmin, zmax
  real                   :: ymin_t, ymax_t, tick_t

  real                   :: zz1(2)



  character(len=30),intent(in):: clegend(ncurves)
  character(len=30),intent(in):: ccolor(ncurves),cstyle(ncurves)
  character(len=*), intent(in):: mode, cy2lab
  character(len=*)            :: cylab
  character(len=19),intent(in):: cstart,cend,cdate(ndates),axis_date_position(ndates)

  character(len=19)    :: axis_date_position_list(ngrid)
  character(len=19)    :: czz2(2)

  logical              :: mask(ndates,ncurves)
  logical              :: Lautoscale,lcalc_new_limits

!---------------------------
! Beginning of Routine
!---------------------------

   missing_value=-2147483647.
   mask=.true.
   Lautoscale=AutoScale
   lcalc_new_limits=.true. ! Key to calculate new upper and lower limits
   icurv=ncurves/nfile

   WHERE (z == missing_value) mask=.false.

   num_valid=SUM(z,MASK=mask)
   if (SUM(z,MASK=mask) /= 0.) then
     zmin=minVAL(z,MASK=mask)
     zmax=maxVAL(z,MASK=mask)
   else
     zmin=0
     zmax=1
   endif

   ymin_t=ymin
   ymax_t=ymax
   tick_t=tick

   if ( ymin_t == -99 .and. tick_t == -99) Lautoscale=.true.
!  for 'all' data enable the autoscaling (except for gpsro as GRAS contains few but very noisy obs)
   if ( flag_in == 2 .and. index(mode,'gpsro') .lt. 1  ) Lautoscale=.true.

   if (ymin_t == -99) ymin_t=zmin
   ymax_t=ymin_t+ymax_t*tick_t


!   print *,'panel_plot : time range : ',cstart,cend
!   print *,'panel_plot : min,max,tick',ymin_t,ymax_t,tick_t
!   print *,'min/max of data : ',zmin,zmax
!   print *,clegend(1:ncurves)
!   print *,ccolor(1:ncurves)
!   print *,cstyle(1:ncurves)

   if (l_count) then
      cylab='Number'
      !lautoscale=.true.
   elseif (trim(cylab) == 'Number' .or. trim(cylab) == '[ ]') then
      cylab=''
   elseif (.not.l_norm) then
      cylab='microradians'
   endif

!-----------------------------------------------
!  Autoscaling (controlled by LAutoScale switch)
!-----------------------------------------------

   if ( LAutoScale ) then

!     Procedure to filter unusual values (determination of Mean and Std and establishment of
!     new max and min values
!     -------------------------------------------------------------------------------------
      if ( ymin_t == -99 .or. tick_t == -99) lcalc_new_limits=.true.
      

!     When statistics are Missed : keep the missing_value values
!     ----------------------------------------------------

      if ( lcalc_new_limits ) then
        if ( abs(zmax) == missing_value .or. abs(zmin) == missing_value ) then
            print *, "No statistics found"
        elseif (.not.l_count) then

!         Factor for the definition of upper and lower limits
!         ---------------------------------------------------

            if ( abs(zmax) .LT. 1. ) then
               scf=1.2
            else
               scf=1.1
            endif

            if ( zmax .LT. 0. ) then
               ymax_t=0.
            elseif ( zmax .LT. 0.02 ) then
               ymax_t=0.02
            elseif ( zmax .LT. 0.2 ) then
               ymax_t=0.2
            elseif ( zmax .GE. 0.2 .AND. zmax .LE. 1. ) then
               ymax_t=zmax
            else
               ymax_t=nint(scf*zmax)+1
            endif

            if ( zmin .LE. 0. ) then
               if ( zmin .GT. -0.02 ) then
                   ymin_t=-0.02
               elseif ( zmin .GT. -0.2 ) then
                   ymin_t=-0.2
               elseif ( zmin .LE. -0.2 .AND. zmin .GT. -1. ) then
                   ymin_t=zmin
               else
                   ymin_t=nint(scf*zmin)
               endif
            elseif ( zmin .LT. 1. ) then
               ymin_t=0
            else
               ymin_t=nint(zmin/scf)-1
            endif
!         Definition of y-axis resolution
!         -------------------------------

            tick_t=(ymax_t-ymin_t)/10
            if (tick_t == 0.) then
                tick_t=0.01
            endif
            if ( tick_t .LE. 0.02 ) then
                 tick_t=tick_t
            elseif ( tick_t .GT. 0.02 .AND. tick_t .LE. 0.05 ) then
                 tick_t=0.05
            elseif ( tick_t .GT. 0.05 .AND. tick_t .LE. 0.1 ) then
                 tick_t=0.1
            elseif ( tick_t .GT. 0.1 .AND. tick_t .LE. 0.2 ) then
                 tick_t=0.2
            elseif ( tick_t .GT. 0.2 .AND. tick_t .LT. 1. ) then
                 tick_t=0.5
            elseif ( tick_t .GE. 1. .AND. tick_t .LT. 2. ) then
               tick_t=1
            elseif ( tick_t .GE. 2. .AND. tick_t .LT. 4. ) then
               tick_t=2
            elseif ( tick_t .GE. 4. .AND. tick_t .LT. 10. ) then
               tick_t=5
            elseif ( tick_t .GE. 10. .AND. tick_t .LT. 20. ) then
               tick_t=10
            elseif ( tick_t .LE. 50.) then
               tick_t=20
            endif


!     Appropriate scaling for observations counts (generally high values)
!     -------------------------------------------------------------------
        else
            scf=1.05
            ymax_t=10**(int(LOG10(scf*zmax)))
            ymax_t=(1+int(abs(zmax)/ymax_t))*ymax_t

            if ( ymax_t/zmax .GT. 4. ) then
                  ymax_t=ymax_t/4
            elseif ( ymax_t/zmax .GT. 2. ) then
                  ymax_t=ymax_t/2
            endif

            ymin_t=0.

            tick_t=ymax_t/10
        endif
     endif


!     Assign unusual values to upper/lower limits (with Magic++, this procedure is not needed)
!     ---------------------------------------------------------------------

      do J=1, ncurves
        do I=1, ndates
           if ( Z(I,J) .GT. ymax_t .AND. Z(I,J) .NE. missing_value ) then
              Z(I,J) = ymax_t
           endif
           if ( Z(I,J) .LT. ymin_t .AND. Z(I,J) .NE. missing_value ) then
              Z(I,J) = ymin_t
           endif
        enddo
     enddo

   endif

!  end Autoscaling
!-------------------------------

! setting and plotting of x axis
!-------------------------------
  call psetr('axis_tick_label_height',0.35)
  call preset('axis_tick_interval')
  call psetc('axis_type','date')
  call psetc('axis_orientation','horizontal')
  call psetc('axis_position','bottom')
  call psetc('axis_date_min_value',cstart)
  call psetc('axis_date_max_value',cend)
  call psetc('axis_date_type','days')
  call psetc('axis_title','on')
  call psetc('axis_hours_label','off')
  call psetc('axis_years_label','on')
  call psetc('axis_days_label','number')
  call psetr('axis_days_label_height',0.4)
  call psetc('axis_months_label','on')
  call psetr('axis_months_label_height',0.4)

  call psetc('axis_tick','on')
  call psetc('axis_tick_label','on')
  call psetc('axis_minor_tick','off')      
  call psetc('axis_grid','on')            
  call psetc('axis_grid_colour','grey')
  call pseti('axis_grid_thickness',1)
  call psetc('axis_grid_line_style','solid')

  call psetc('axis_line','on')
  call pseti('axis_line_thickness',4)
  call pseti('axis_tick_thickness',4)
  call psetc('axis_title','off')
  call psetr('axis_days_label_height',0.35)
  call psetr('axis_months_label_height',0.35)
  call psetr('axis_years_label_height',0.35)

  nbdd=ndates*step/24
  nbmm=nbdd/30
  nbyy=nbmm/12
  if ( nbyy .lt. 5 ) then
   if (nbmm .lt. 4) then
    call psetc('axis_date_type','days')
    call psetc('axis_hours_label','off')
    call psetc('axis_days_label','number')
    call psetc('axis_months_label','on')
    call psetc('axis_years_label','on')
    call psetr('axis_tick_interval',3.)
    call pseti('axis_tick_label_frequency',1)
    if (nbdd .lt. 30) call psetr('axis_tick_interval',1.)
   else
    call psetc('axis_date_type','months')
    call psetc('axis_hours_label','off')
    call psetc('axis_days_label','off')
    call psetc('axis_months_label','on')
    call psetc('axis_years_label','on')
    call psetr('axis_tick_interval',1.)
    if (nbmm .gt. 30) call psetr('axis_tick_interval',3.)
    call pseti('axis_tick_label_frequency',1)
   endif
  else
    call psetc('axis_date_type','years')
    call psetc('axis_hours_label','off')
    call psetc('axis_days_label','off')
    call psetc('axis_months_label','off')
    call psetc('axis_years_label','on')
    call psetr('axis_tick_interval',1.)
    call pseti('axis_tick_label_frequency',1)
    if (nbyy .gt. 15) call pseti('axis_tick_label_frequency',2)
    if (nbyy .gt. 30) call pseti('axis_tick_label_frequency',4)
  endif

  call paxis

  call psetc('axis_orientation','vertical')
  call psetc('axis_type','regular')
  call psetc('axis_position','left')

  call psetc('axis_tick_label_type','number')
  if (trim(cylab) == 'Number') then
    call psetc('axis_tick_label_format','(I6)')
  else
    if (tick_t .lt. 0.01) then
      call psetc('axis_tick_label_format','(F7.4)')
    else
      call psetc('axis_tick_label_format','(AUTOMATIC)')
    endif
  endif

  call psetc('axis_tick_label_position','on_tick')
  call pseti('axis_tick_label_frequency',1)
  call psetc('axis_minor_tick','off')

  call psetc('axis_grid','on')          
  call psetc('axis_grid_colour','grey')
  call pseti('axis_grid_thickness',1)
  call psetc('axis_grid_line_style','solid')


  call psetc('axis_line','on')
  call pseti('axis_line_thickness',4)
  call pseti('axis_tick_thickness',4)
  call psetc('axis_tick','on')
  call psetc('axis_tick_label','on')
  call psetc('axis_title','on')
  call psetc('axis_title_orientation','vertical')
  call psetr('axis_title_height',0.35)
  if (trim(mode) == 'limb' .and. trim(cylab) /= 'number') then
    call psetc('axis_title_text','normalised')
  else
    call psetc('axis_title_text',cylab)
  end if
  call psetr('axis_min_value',ymin_t)
  call psetr('axis_max_value',ymax_t)
  call psetc('axis_tick','on')
  call psetr('axis_tick_interval',tick_t)
  call pseti('axis_tick_label_frequency',2)
  call paxis

! graph
!--------
   call psetc('graph_line','on')
  call psetc('graph_type','curve')
  call psetc('graph_curve_method','straight')
  call psetr('graph_y_suppress_below',ymin_t)
  call psetr('graph_y_suppress_above',ymax_t)
  call psetc('graph_missing_data_mode','ignore')

! Zero line
!-----------
  zz1(1) = 0.0
  zz1(2) = 0.0
  czz2(1) = cstart
  czz2(2) = cend
  CALL psetc('legend','off')            ! magics++ 2.12
  CALL pset1c('graph_curve_date_x_values',czz2,2)
  CALL pset1r('graph_curve_y_values',zz1,2)
  CALL pseti('graph_line_thickness',6)
  CALL psetc('graph_line_colour','black')
  call psetc('graph_line_style','solid')
  CALL pgraph
  CALL psetc('legend','on')            ! magics++ 2.12


! curves
!-------
  do i=1,ncurves
     call pset1c('graph_curve_date_x_values',cdate,ndates)

     call psetc('graph_missing_data_mode','ignore')
     call pseti('graph_missing_data_thickness',1)
     call psetc('graph_missing_data_style',cstyle(i))
     call psetc('graph_missing_data_colour',ccolor(i))
     if ( i .gt. icurv ) then
       call psetc('graph_symbol','on')
       call pseti ('graph_symbol_marker_index',18)
       call psetr ('graph_symbol_height',0.15)
       call psetc ('graph_symbol_colour','BLACK')
     else
       call psetc('graph_symbol','on')
       call pseti ('graph_symbol_marker_index',18)
       call psetr ('graph_symbol_height',0.15)
       call psetc ('graph_symbol_colour',ccolor(i))
     endif

     call pseti('graph_line_thickness',6)
     call psetr('legend_text_height',0.4)
     call psetc('graph_line_style',cstyle(i))
     call psetc('graph_line_colour',ccolor(i))
     call psetc('legend_user_text',clegend(i))
     call psetc('legend_title','off')

     call pset1r('graph_curve_y_values',z(1,i),ndates)
     call psetr('graph_y_suppress_below',ymin_t)
     call psetr('graph_y_suppress_above',ymax_t)
     call pgraph
  enddo


  call psetc('subpage_frame','on')
  call pnew('page')

  RETURN
  end SUBROUTINE panel_plot


END PROGRAM obstat_hist_plot
