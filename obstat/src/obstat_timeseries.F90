
PROGRAM timeseries

!
!-----------------------------
! Vanda Da Costa Bechtold 2003
! Lars Isaksen and Dick Dee June 2004: More general and introduce varBC plots
!
      implicit none

integer,parameter ::jptmax=70000         ! max. number of x/y values
integer,parameter ::jppmax=30            ! max. number of varbc parameters
integer,parameter ::nc=max(11,jppmax)   ! max. number of curves per graph
integer,parameter ::jpnuptra=2          ! max. number of outer loops -1
integer,parameter ::jpcostmax=5         ! max. number of cost function types
 
integer :: ierr = 0
integer :: inb,jp_s
real    :: fac
character(len=2)    format, imon, fmon
character(len=3)    cnd_mva 
character(len=30)   reg, creg
character(len=15)   plev
character(len=15)   varno
character(len=13)   units
character(len=60)   obstype
character(len=30)   date, prevdate
character(len=6)    expver,expver2
character(len=4)    stream
character(len=12)   wkstn, colour,curshp(nc),curcol(nc) 
character(len=19),  dimension(jptmax)::datexval,datexval_mv,datexval_bc
character(len=19),  dimension(jptmax,2)::idatexval
character(len=19)   axmaxdate,axmindate
character(len=10)   idate, fdate
character(len=90)   file_ps
character(len=33)   DATADIR
character(len=80)   fg_file, an_file, varbc_file, bcor_file, obs_file
character(len=80)   screen_stat_fg, varbcparam_file, varbcparam_file2, condition_file
character(len=1000), dimension(3)::text 
!character(len=8*jppmax)  cline
character(len=1000)  cline, clinee
character(len=11) mode
character(len=12)   chfmt
character(len=12)   coffset, cobsoffset
character(len=4), dimension(jptmax):: year
character(len=2), dimension(jptmax):: month, day, hour
character(len=2), dimension(4):: utc
character(len=20)   ext
character(len=8)    rmsstdev
character(len=2)    chflag
character(len=50)   cflagfilter
character(len=200)  overdir
character(len=200)  cvarbctitle, cvarbctitle_disp, color_begin, color_end, cfont_end
integer nind_underscore, ntext

logical print, screen_stat, lnodata, moving_average_weighted, llfound

logical :: lvarbcinit = .false.
logical :: llobsfile = .false.
logical :: llscreen_stat = .false.
logical :: llvarbiasfile = .false.
logical :: llbiascorfile = .false.
logical :: lfirst_biascor = .true.
logical :: lfirst_stdrms_obs = .true.
logical :: lsat = .false.
logical :: lstdev = .true.
logical :: lobsplot = .false.
logical :: lobsvalueonlyplot = .false.

integer j,k,jpt,jptfg,jptan,jptobs,jptvarbc,jptbiascor,jptscreen,ndays,jpcurv,i,ir,ic,hr
integer jp, jpr, jpp, jb
integer ireg,ifirst 
integer nshift, normobs, ncount
integer pic,pop,num,lulog 
integer ncurv ,curthi(nc),ntxt
integer nd_mva,ioffset_biascor,jfg,jbc
real zmin_nobs,zmax_nobs,zint_nobs, zmin_nscreen,zmax_nscreen 
integer iparam(jppmax), ncostvalues
integer jloop,iloops,jcount1,jcount2,jpt1,jpt2,nuptra,jn,totalobs
integer :: iexp1=1
integer :: iexp2=2
integer :: maxnuptra=0
integer :: nvarbc_ix,nfac

integer, dimension(jptmax):: yyyymm_an, ddhh_an
integer, dimension(jptmax):: yyyymm_fg, ddhh_fg
integer, dimension(jptmax):: yyyymm_obs, ddhh_obs
integer, dimension(jptmax):: yyyymm_vb, ddhh_vb
integer, dimension(jptmax):: yyyymm_bc, ddhh_bc
real, dimension(jptmax):: nobs_an,nobs_fg,nobs_obs
real, dimension(jptmax):: nobs_bc
real, dimension(jptmax,2):: nobs_vb
real, dimension(jptmax):: nt_fg,np_fg,nbl_fg
real, dimension(jptmax):: nfl_fg,nu_fg,nrej_fg
real, dimension(jptmax):: nt_obs,np_obs,nbl_obs
real, dimension(jptmax):: nfl_obs,nu_obs,nrej_obs


real ymin, ymax, yint
real ymin_dep,ymax_dep,yint_dep,ymin_nobs,ymax_nobs,yint_nobs,ymin_obs,ymax_obs,yint_obs
real ymin_vb,ymax_vb,ymin_bc,ymax_bc
real range_dep, range_nobs
real zmin_dep,zmax_dep,zint_dep,zmin_obs,zmax_obs,zint_obs
real zsum,zsum2,znum
real zcondition, zmissing,zmean_rebase_bc,zmean_rebase_bc_plot,zscaling
real zfirst_stdrms_obs,zfirst_stdrms_obs_plot,zpercentmin

real, dimension(jptmax):: minval_an,maxval_an,mean_an,stdrms_an,an
real, dimension(jptmax):: minval_fg,maxval_fg,mean_fg,stdrms_fg,fg
real, dimension(jptmax):: minval_obs,maxval_obs,mean_obs,stdrms_obs
real, dimension(jptmax):: minval_vb,maxval_vb,mean_vb,stdrms_vb
real, dimension(jptmax):: minval_bc,maxval_bc,mean_bc,stdrms_bc,mean_bc_p0
real, dimension(jptmax,jppmax,2):: varbc_p
real, dimension(jppmax):: varbc_pp, varbc_pp_all
real, dimension(jppmax,2):: varbc_p0
real, dimension(jptmax):: pres_fg, pres_an, pres_obs
real, dimension(jptmax):: pres_vb, pres_bc
real, dimension(jptmax):: mva_fg,  mva_an
real, dimension(jptmax):: mva_vb, mva_bc
real, dimension(jptmax):: mva_ndat
real, dimension(jptmax,0:jpnuptra):: condition_number
real, dimension(jptmax,nc):: yval
real, dimension(jptmax,6) :: ndat
real, dimension(jptmax,0:jpnuptra,jpcostmax) :: cost_values
real, dimension(jpcostmax) :: cost_values_read

logical lbiascor, lvarbcparam, lcondition, lrebase_biascor, lrebase_stdrms_obs
logical lmoving_average, loverlay, lvarbc, lseparate, logscale, lpercentage
integer nflagfilter, i6hrstep
integer iyear1,imon1,iday1,ihour1,imin1
integer iyear2,imon2,iday2,ihour2,imin2,idatediff,iretrieve
      
data utc/'00', '06', '12', '18'/
namelist /namtsplot / DATADIR,obstype,expver,expver2,stream,screen_stat, &
 & lseparate,plev,varno,reg,idate,fdate,lsat,lstdev,lvarbc,lbiascor,lvarbcparam, &
 & lcondition,lobsplot,lobsvalueonlyplot,lrebase_biascor,lrebase_stdrms_obs, &
 & i6hrstep,nflagfilter,lmoving_average, loverlay, overdir, logscale, lpercentage, &
 & cvarbctitle
!
!-----------------------------
!

DATADIR='/era/work/erv/obstat/DATA_BestERA'
obstype='SYNOP-Ps'
expver='ERA-40'
expver2='none'
stream='DA'
screen_stat = .false.
lseparate = .false.
plev=''
varno=''
reg='Tropics'
idate='1999070100'
fdate='1999070818'
lsat = .false.
lstdev = .true.
lvarbc = .false.
lbiascor = .true.
lvarbcparam = .false.
lcondition = .false.
logscale = .false.
lpercentage = .false.
lobsplot = .false.
lobsvalueonlyplot = .false.
lrebase_biascor = .true.
lrebase_stdrms_obs = .true.
i6hrstep=2
nflagfilter=5
lmoving_average = .true.
loverlay = .false.
overdir='not_defined'
cvarbctitle=''

!
! -----------------------------------------------------------
!  Read the namelist
 
open(2,file='timeseries.nam',iostat=ierr)
read(2,namtsplot,iostat=ierr)
write(6,namtsplot)
close(2)

print=.false.
lnodata=.false.
moving_average_weighted=.false.
zfirst_stdrms_obs=0.
zmean_rebase_bc=0.
nd_mva=4  
zmissing=-99999.
lulog=6

if ( lvarbcparam ) then
  screen_stat = .false.
  reg = 'Global'
  lsat = .true.
  if ( plev == '' .and. cvarbctitle == '' ) then
     write(6,*) 'Must define plev or cvarbctitle when lvarbcparam=.true.'
     stop
  endif
  cvarbctitle_disp=cvarbctitle
  nind_underscore=index(cvarbctitle_disp,'_')
  do while (nind_underscore>0)
    cvarbctitle_disp(nind_underscore:nind_underscore)=' '
    nind_underscore=index(cvarbctitle_disp,'_')
  enddo
endif

if (lobsvalueonlyplot) lobsplot=.true.

if ( screen_stat ) then
  pop = 1
else
  pop = 2
endif

if (reg == 'N_Hemis') then
  creg='Northern Hemisphere'
elseif (reg == 'S_Hemis') then
  creg='Southern Hemisphere'
elseif (reg == 'N_Midlat') then
  creg='N. Midlatitudes'
elseif (reg == 'S_Midlat') then
  creg='S. Midlatitudes'
else
  creg=reg
endif

! Default flagfilter is 5 (=used data). If something else is specified the 
! filenames will have this number as suffix
chflag(:)=''
if (nflagfilter>=100) then
  write(6,*) ' nflagfilter too large: ',nflagfilter
  call abort()
elseif (nflagfilter>=10) then
  write(chflag(1:2), '(i2)') nflagfilter
elseif (nflagfilter>=1) then
  write(chflag(1:1), '(i1)') nflagfilter
else
  write(6,*) ' nflagfilter too small: ',nflagfilter
  call abort()
endif

if (nflagfilter==1) then
  cflagfilter(:)='Active data'
elseif (nflagfilter==2) then
  cflagfilter(:)='All data'
elseif (nflagfilter==5) then
  cflagfilter(:)='Used data'
elseif (nflagfilter==9) then
  cflagfilter(:)='Data accepted by first guess check'
elseif (nflagfilter==11) then
  cflagfilter(:)='VarBC passive data'
elseif (nflagfilter==12) then
  cflagfilter(:)='Good data'
elseif (nflagfilter==13) then
  cflagfilter(:)='first guess rejected data'
elseif (nflagfilter==15) then
  cflagfilter(:)='Day time reo3 data'
elseif (nflagfilter==16) then
  cflagfilter(:)='Night time reo3 data'
else
  cflagfilter(:)='Unknown flagfilter'
endif

! Rescale certain variables

if(obstype == 'SYNOP-Ps' .or. obstype == 'DRIBU-Ps' .or. obstype == 'METAR-Ps')then
  ! Use hPa instead of Pa
  zscaling=0.01
elseif(obstype == 'TEMP-q')then
  zscaling=1000.
elseif(trim(obstype(1:5)) == 'Ozone')then
  ! Use DU for ozone
  !zscaling=10**6/21.415
  zscaling=1.
else
  zscaling=1.
endif


!
! -----------------------------------------------------------
!  

!
!-----------------------------------------------------------------
!        open magics
!
if ( lobsplot ) then
  ext = '_obs.ps'
else
  if ( lsat ) then
    if ( screen_stat .and. .not. lobsplot ) then
      ext = '_num.ps'
    elseif ( lvarbcparam ) then
      ext = '_varbc_sat.ps'
    else
      ext = '_sat.ps'
    endif
  else
    ext = '_web.ps'
  endif
endif
            
if (lcondition) then
  cost_values(:,:,:)=0.
  file_ps='condition_number_'//trim(expver)//'_'//trim(stream)//'.ps'
else
  if ( cvarbctitle == '' ) then
    if ( plev /= '' ) then
      if (nflagfilter /= 5) then
        if (varno /= '') then
          file_ps=trim(obstype)//'_'//trim(plev)//'_'//trim(varno)//'_'//trim(reg)//'_'//trim(chflag)//trim(ext)
        else
          file_ps=trim(obstype)//'_'//trim(plev)//'_'//trim(reg)//'_'//trim(chflag)//trim(ext)
        endif
      else
        if (varno /= '') then
          file_ps=trim(obstype)//'_'//trim(plev)//'_'//trim(varno)//'_'//trim(reg)//trim(ext)
        else
          file_ps=trim(obstype)//'_'//trim(plev)//'_'//trim(reg)//trim(ext)
        endif
      endif
  
    else 
      if (nflagfilter /= 5) then
        file_ps=trim(obstype)//'_'//trim(reg)//'_'//trim(chflag)//trim(ext)
      else
        file_ps=trim(obstype)//'_'//trim(reg)//trim(ext)
      endif
    endif
  else
    if (nflagfilter /= 5) then
      file_ps=trim(cvarbctitle)//'_'//trim(reg)//'_'//trim(chflag)//trim(ext)
    else
      file_ps=trim(cvarbctitle)//'_'//trim(reg)//trim(ext)
    endif
  endif
endif

write(6,*) 'Output postscript file: ',file_ps

call popen

call psetc('PS_DEVICE','ps_a4')
call psetc('PS_FILE_NAME',file_ps)


!
!------------------------------------------------------------------
!     set min and max dates for abscissa
!

read(idate(1:4),'(i4)') iyear2
read(idate(5:6),'(i4)') imon2
read(idate(7:8),'(i4)') iday2
read(idate(9:10),'(i4)') ihour2

read(fdate(1:4),'(i4)') iyear1
read(fdate(5:6),'(i4)') imon1
read(fdate(7:8),'(i4)') iday1
read(fdate(9:10),'(i4)') ihour1

call hourdiff(iyear1,imon1,iday1,ihour1,&
            &iyear2,imon2,iday2,ihour2,idatediff,iretrieve)
idatediff=max(1,nint(idatediff/24.))
if(iretrieve /= 0) then
  write(6,*)iyear1,imon1,iday1,ihour1,imin1,&
           &iyear2,imon2,iday2,ihour2,imin2,idatediff,iretrieve
  write(6,*) 'error in datediff'
  call abort()
endif


write(axmindate,'(a4,a1,a2,a1,a2,x,a2,a6)') idate(1:4),'-',idate(5:6),'-',idate(7:8),idate(9:10),':00:00'
write(axmaxdate,'(a4,a1,a2,a1,a2,x,a2,a6)') fdate(1:4),'-',fdate(5:6),'-',fdate(7:8),fdate(9:10),':00:00'


!
!-----------------------------------------------------------
!

pic=1                  ! initialises the number of graphs 

if (screen_stat.and.lseparate) then
  hr=4
else
  hr=1
endif

loophour: do ic=1, hr,i6hrstep
   
  datexval(:)=''
  idatexval(:,:)=''
  yval(:,:)=0.
      
  zmin_dep=+1.e12
  zmax_dep=-1.e12
  zmin_obs=+1.e12
  zmax_obs=-1.e12
  zmin_nobs=9999999.
  zmax_nobs=0.
  zmin_nscreen=9999999.
  zmax_nscreen=0.
  if (screen_stat) then
    if (lseparate) then
      screen_stat_fg=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(reg)//'_'//utc(ic)//'_number'
    else
      screen_stat_fg=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(reg)//'_number'
    endif
    write(6,*) 'Input file ', trim(screen_stat_fg)
  elseif (lvarbcparam) then
    if ( cvarbctitle == '' ) then
      if ( varno /= '' ) then
        varbcparam_file = trim(DATADIR)//'/'//'varbc_'//trim(expver)//'_'//trim(obstype)//'_'//trim(plev)//'_'//trim(varno)
        varbcparam_file2 = trim(DATADIR)//'/'//'varbc_'//trim(expver2)//'_'//trim(obstype)//'_'//trim(plev)//'_'//trim(varno)
      else
        varbcparam_file = trim(DATADIR)//'/'//'varbc_'//trim(expver)//'_'//trim(obstype)//'_'//trim(plev)
        varbcparam_file2 = trim(DATADIR)//'/'//'varbc_'//trim(expver2)//'_'//trim(obstype)//'_'//trim(plev)
      endif
    else
      varbcparam_file = trim(DATADIR)//'/'//'varbc_'//trim(expver)//'_'//trim(cvarbctitle)
      varbcparam_file2 = trim(DATADIR)//'/'//'varbc_'//trim(expver2)//'_'//trim(cvarbctitle)
    endif
    write(6,*) 'Input file ', varbcparam_file
  elseif (lcondition) then
    condition_file = trim(DATADIR)//'/'//'condition_number_'//trim(expver)
    write(6,*) 'Input file ', condition_file
  else
    if (plev /= '') then
      fg_file=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(plev)//'_'//trim(reg)//'_FG'
      if (lobsplot) then
        obs_file=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(plev)//'_'//trim(reg)//'_OBS'
        !!!screen_stat_fg=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(plev)//'_'//trim(reg)//'_FG_number'
      else
        an_file=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(plev)//'_'//trim(reg)//'_AN'
        varbc_file=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(plev)//'_'//trim(reg)//'_VARBC'
        bcor_file=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(plev)//'_'//trim(reg)//'_BCOR'
      endif
    else
      fg_file=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(reg)//'_FG'
      if (lobsplot) then
        obs_file=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(reg)//'_OBS'
        !!!screen_stat_fg=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(reg)//'_FG_number'
      else
        an_file=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(reg)//'_AN'
        varbc_file=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(reg)//'_VARBC'
        bcor_file=trim(DATADIR)//'/'//trim(expver)//'_'//trim(obstype)//'_'//trim(reg)//'_BCOR'
      endif
    endif
    ! Default flagfilter is 5 (=used data). If something else is specified the 
    ! filenames will have this number as suffix
    if (nflagfilter /= 5) then
      fg_file=trim(fg_file)//'_'//trim(chflag)
      an_file=trim(an_file)//'_'//trim(chflag)
      varbc_file=trim(varbc_file)//'_'//trim(chflag)
      bcor_file=trim(bcor_file)//'_'//trim(chflag)
      if (lobsplot) obs_file=trim(obs_file)//'_'//trim(chflag)
    endif
    if (lvarbc)    write(6,*) 'Input file', trim(varbc_file)
    write(6,*) 'Input file', trim(fg_file)
    if (lobsplot) then
      write(6,*) 'Input file', trim(obs_file)
      !!!write(6,*) 'Input file', trim(screen_stat_fg)
    else
      write(6,*) 'Input file', trim(an_file)
    endif
  endif

  if (.not. lvarbcparam .and. .not. lcondition) then

    if (.not. screen_stat) then
      open(unit=9, file=fg_file, status='unknown')
    else
      open(unit=9, file=screen_stat_fg, status='unknown')
    endif
    do j=1, jptmax
      if (.not. screen_stat) then
        if(plev == '') read(9,*,end=3000) yyyymm_fg(j), nobs_fg(j), minval_fg(j),&
                                        & maxval_fg(j), mean_fg(j), stdrms_fg(j)
        if(plev /= '') read(9,*,end=3000) yyyymm_fg(j), pres_fg(j), nobs_fg(j),&
                                        & minval_fg(j), maxval_fg(j), mean_fg(j), stdrms_fg(j)
        if (lstdev) then
          if (nobs_fg(j).gt.0) then
            znum=nobs_fg(j)
            zsum=mean_fg(j)*znum
            zsum2=(stdrms_fg(j)**2)*znum
            stdrms_fg(j)=sqrt(max(0.,zsum2/znum-(zsum/znum)**2))
          else
            stdrms_fg(j)=0.
          endif
        endif
      else
        read(9,*,end=3000) yyyymm_fg(j),nt_fg(j),np_fg(j),nbl_fg(j),nfl_fg(j),nu_fg(j),nrej_fg(j)
        if (lpercentage) then
          if (nt_fg(j)>0) then
            if (nu_fg(j)>0) then
              zscaling=100./nu_fg(j)
            else
              zscaling=100./nt_fg(j)
            endif
            nt_fg(j)=   nt_fg(j)*zscaling
            np_fg(j)=   np_fg(j)*zscaling
            nbl_fg(j)=  nbl_fg(j)*zscaling
            nfl_fg(j)=  nfl_fg(j)*zscaling
            nrej_fg(j)= nrej_fg(j)*zscaling
            nu_fg(j)=   nu_fg(j)*zscaling
          endif
        endif
        if (logscale) then
          zpercentmin=0.01
          if (lpercentage) then
            zmissing=zpercentmin
            if (np_fg(j)<=0) np_fg(j)=zpercentmin
            if (nbl_fg(j)<=0) nbl_fg(j)=zpercentmin
            if (nfl_fg(j)<=0) nfl_fg(j)=zpercentmin
            if (nrej_fg(j)<=0) nrej_fg(j)=zpercentmin
          else
            zmissing=0.1
            if (np_fg(j)<=0) np_fg(j)=1
            if (nbl_fg(j)<=0) nbl_fg(j)=1
            if (nfl_fg(j)<=0) nfl_fg(j)=1
            if (nrej_fg(j)<=0) nrej_fg(j)=1
          endif
        endif
      endif

      write(date, '(i10.10)') yyyymm_fg(j)
      year(j)=date(1:4)
      month(j)=date(5:6)
      day(j)=date(7:8)
      hour(j)=date(9:10)
      write(datexval(j),'(a4,a1,a2,a1,a2,a1,a2,a6)')&
          & year(j),'-',month(j),'-',day(j),' ',hour(j),':00:00'

    enddo
    3000 continue
    close(9)

    jptfg=j-1                                  ! total no. of x/y values
    jpt=jptfg
     
    if (.not.screen_stat .and. .not. lobsplot) then

      open(unit=10, file=an_file, status='unknown')

      do j=1, jptmax
        if(plev == '') read(10,*,end=4000) yyyymm_an(j), nobs_an(j), minval_an(j),&
                                         & maxval_an(j), mean_an(j), stdrms_an(j)
        if(plev /= '') read(10,*,end=4000) yyyymm_an(j), pres_an(j),nobs_an(j),&
                                         & minval_an(j), maxval_an(j), mean_an(j), stdrms_an(j)
        if (lstdev) then
          if (nobs_an(j).gt.0) then
            znum=nobs_an(j)
            zsum=mean_an(j)*znum
            zsum2=(stdrms_an(j)**2)*znum
            stdrms_an(j)=sqrt(max(0.,zsum2/znum-(zsum/znum)**2))
          endif
        endif
      enddo
        
      4000 continue
      close(10)
  
      jptan=j-1                                  ! total no. of x/y values
  
  
      if (jptfg.ne.jptan .and. .not. lobsplot) then
        write(6,*) 'ERROR in timeseries: Number of time slots varies for fg and an' 
        write(6,*) 'Times slots for fg:',jptfg,'   an:',jptan
        cycle loophour
  !     call abort()
      endif

    endif

    if (.not. screen_stat .and. lvarbc ) then
      inquire(file=varbc_file, exist=llvarbiasfile)
      if (llvarbiasfile) then
        open(unit=11, file=varbc_file, status='unknown')
  
        do j=1, jptmax
          if(plev == '') read(11,*,end=5000) yyyymm_vb(j), nobs_vb(j,iexp1), minval_vb(j),&
                                        & maxval_vb(j), mean_vb(j), stdrms_vb(j)
          if(plev /= '') read(11,*,end=5000) yyyymm_vb(j), pres_vb(j), nobs_vb(j,iexp1),&
                                        & minval_vb(j), maxval_vb(j), mean_vb(j), stdrms_vb(j)
  
          if (lstdev) then
            if (nobs_vb(j,iexp1).gt.0) then
              znum=nobs_vb(j,iexp1)
              zsum=mean_vb(j)*znum
              zsum2=(stdrms_vb(j)**2)*znum
              stdrms_vb(j)=sqrt(max(0.,zsum2/znum-(zsum/znum)**2))
            else
              stdrms_vb(j)=0.
            endif
          endif
  
          write(date, '(i10.10)') yyyymm_vb(j)
          year(j)=date(1:4)
          month(j)=date(5:6)
          day(j)=date(7:8)
          hour(j)=date(9:10)
          write(datexval(j),'(a4,a1,a2,a1,a2,a1,a2,a6)')&
            & year(j),'-',month(j),'-',day(j),' ',hour(j),':00:00'
        enddo
    
        5000 continue
        close(11)
      endif

      jptvarbc=j-1                                  ! total no. of x/y values

      if (jptan.ne.jptvarbc .and. .not. lobsplot) then
        write(6,*) 'ERROR in timeseries: Number of time slots varies for fg, an and varbc '
        write(6,*) 'Times slots for fg:',jptfg,'   an:',jptan , '   varbc:', jptvarbc
        call abort()
      endif
 
    endif


    if (.not. screen_stat .and. lbiascor ) then
      inquire(file=bcor_file, exist=llbiascorfile)
      if (llbiascorfile) then
        open(unit=12, file=bcor_file, status='unknown')
  
        write(6,*) 'Input file', trim(bcor_file)
        do j=1, jptmax
          if(plev == '') read(12,*,end=6000) yyyymm_bc(j), nobs_bc(j), minval_bc(j),&
                                        & maxval_bc(j), mean_bc(j), stdrms_bc(j)
          if(plev /= '') read(12,*,end=6000) yyyymm_bc(j), pres_bc(j), nobs_bc(j),&
                                        & minval_bc(j), maxval_bc(j), mean_bc(j), stdrms_bc(j)
  
          if (lstdev) then
            if (nobs_bc(j).gt.0) then
              znum=nobs_bc(j)
              zsum=mean_bc(j)*znum
              zsum2=(stdrms_bc(j)**2)*znum
              stdrms_bc(j)=sqrt(max(0.,zsum2/znum-(zsum/znum)**2))
            else
              stdrms_bc(j)=0.
            endif
          endif

          if (lrebase_biascor) then
            if (nobs_bc(j).gt.0) then
              if (lfirst_biascor) then
                lfirst_biascor=.false. 
                zmean_rebase_bc=mean_bc(j)
              endif
              mean_bc(j)=mean_bc(j)-zmean_rebase_bc
            endif
          endif
  
          write(date, '(i10.10)') yyyymm_bc(j)
          year(j)=date(1:4)
          month(j)=date(5:6)
          day(j)=date(7:8)
          hour(j)=date(9:10)
          write(datexval_bc(j),'(a4,a1,a2,a1,a2,a1,a2,a6)')&
            & year(j),'-',month(j),'-',day(j),' ',hour(j),':00:00'
        enddo
    
        6000 continue
        close(12)
      endif

      jptbiascor=j-1                                  ! total no. of x/y values

      if (jptan .ne. jptbiascor .and. .not. lobsplot) then
        write(6,*) 'Warning in timeseries: Number of time slots varies for fg, an and biascor '
        write(6,*) 'Times slots for fg:',jptfg,'   an:',jptan , '   biascor:', jptbiascor
        !!call abort()
        if (jptan > jptbiascor) then
          ioffset_biascor=-99
          do jfg=1,jpt
            if (datexval_bc(1)==datexval(jfg)) then
              ioffset_biascor=jfg-1
              exit
            endif
          enddo
          if (ioffset_biascor<0 .or. ioffset_biascor+jptbiascor>jpt) then
            write(6,*) 'Error in timeseries: biascor dates outside fg/an range', &
             & 'First cycle ',datexval_bc(1), 'ioffset_biascor=',ioffset_biascor
            call abort()
          endif 
          do jbc=min(jpt,jptbiascor),1,-1
            yyyymm_bc(jbc+ioffset_biascor)=yyyymm_bc(jbc)
            nobs_bc(jbc+ioffset_biascor)=nobs_bc(jbc)
            minval_bc(jbc+ioffset_biascor)=minval_bc(jbc)
            maxval_bc(jbc+ioffset_biascor)=maxval_bc(jbc)
            mean_bc(jbc+ioffset_biascor)=mean_bc(jbc)
            stdrms_bc(jbc+ioffset_biascor)=stdrms_bc(jbc)
            pres_bc(jbc+ioffset_biascor)=pres_bc(jbc)
          enddo
          yyyymm_bc(1:ioffset_biascor)=0.
          nobs_bc(1:ioffset_biascor)=0.
          minval_bc(1:ioffset_biascor)=0.
          maxval_bc(1:ioffset_biascor)=0.
          mean_bc(1:ioffset_biascor)=0.
          stdrms_bc(1:ioffset_biascor)=0.
          pres_bc(1:ioffset_biascor)=0.
        else
          write(6,*) ' Warning: Plot skipped'
          cycle loophour
          !!!yyyymm_bc(:)=0.
          !!!nobs_bc(:)=0.
          !!!minval_bc(:)=0.
          !!!maxval_bc(:)=0.
          !!!mean_bc(:)=0.
          !!!stdrms_bc(:)=0.
          !!!pres_bc(:)=0.
        endif
      endif
 
    endif

    if (.not. screen_stat .and. lobsplot ) then
      inquire(file=obs_file, exist=llobsfile)
      if (llobsfile) then
        open(unit=13, file=obs_file, status='unknown')

        do j=1, jptmax
          if(plev == '') read(13,*,end=7000) yyyymm_obs(j), nobs_obs(j), minval_obs(j),&
                                           & maxval_obs(j), mean_obs(j), stdrms_obs(j)
          if(plev /= '') read(13,*,end=7000) yyyymm_obs(j), pres_obs(j),nobs_obs(j),&
                                           & minval_obs(j), maxval_obs(j), mean_obs(j), stdrms_obs(j)

          an(j)=mean_obs(j)-mean_an(j) 
          fg(j)=mean_obs(j)-mean_fg(j) 
          if (lstdev) then
            if (nobs_obs(j).gt.0) then
              znum=nobs_obs(j)
              zsum=mean_obs(j)*znum
              zsum2=(stdrms_obs(j)**2)*znum
              stdrms_obs(j)=sqrt(max(0.,zsum2/znum-(zsum/znum)**2))
            else
              stdrms_obs(j)=0.
            endif
          endif

          if (lrebase_stdrms_obs) then
            if (nobs_bc(j).gt.0) then
              if (lfirst_stdrms_obs) then
                lfirst_stdrms_obs=.false. 
                zfirst_stdrms_obs=stdrms_obs(j)
              endif
              stdrms_obs(j)=stdrms_obs(j)-zfirst_stdrms_obs
            endif
          endif

        enddo
        7000 continue
        close(13)
      else
        !!!write(6,*) 'ATTENTION !!! not found the input file ', obs_file 
        cycle loophour
      endif
      jptobs=j-1                                  ! total no. of x/y values
      if (jptan.ne.jptobs .or. jptfg.ne.jptobs) then
        write(6,*) 'WARNING: Number of time slots varies for an/fg and obs '
        write(6,*) 'Times slots for an/fg: ',jptan,'/',jptfg,'   obs: ',jptobs 
        write(6,*) 'Plotting obs values only - ignoring departure information'
        lobsvalueonlyplot = .true.
      endif

      inquire(file=screen_stat_fg, exist=llscreen_stat)
      if (llscreen_stat) then
        open(unit=14, file=screen_stat_fg, status='unknown')
        do j=1, jptmax
          read(14,*,end=7500) yyyymm_fg(j),nt_fg(j),np_fg(j),nbl_fg(j),nfl_fg(j),nu_fg(j),nrej_fg(j)
        enddo
        7500 continue
        close(14)
      else
        !!write(6,*) 'ATTENTION !!! not found the input file ', screen_stat_fg
      endif
        
      jptscreen=j-1                                  ! total no. of x/y values
      if (jptscreen.ne.jptobs) then
        write(6,*) 'ERROR in timeseries: Number of time slots varies for screen statistics and obs '
        write(6,*) 'Times slots for the screenning stat: ',jptscreen,'   obs: ',jptobs 
!       cycle loophour
!       call abort()
      endif

    endif

    if (lobsvalueonlyplot) then

      lmoving_average = .false. 
      jpt = jptobs
      do j=1, jpt
        write(date, '(i10.10)') yyyymm_obs(j)
        year(j)=date(1:4)
        month(j)=date(5:6)
        day(j)=date(7:8)
        hour(j)=date(9:10)
        write(datexval(j),'(a4,a1,a2,a1,a2,a1,a2,a6)')&
          & year(j),'-',month(j),'-',day(j),' ',hour(j),':00:00'
      enddo

    endif

    do j=1, jpt
      if (.not. screen_stat) then
        zmin_dep=min(mean_an(j)*zscaling,mean_fg(j)*zscaling,zmin_dep)
        if (lvarbc.and.llvarbiasfile)    zmin_dep=min(mean_vb(j)*zscaling,zmin_dep)
        if (lbiascor.and.llbiascorfile) zmin_dep=min(mean_bc(j)*zscaling,zmin_dep)
        zmax_dep=max(stdrms_an(j)*zscaling,stdrms_fg(j)*zscaling, &
                  &  mean_an(j)*zscaling,mean_fg(j)*zscaling,zmax_dep)
        if (lvarbc.and.llvarbiasfile)    zmax_dep=max(mean_vb(j)*zscaling,zmax_dep)
        if (lbiascor.and.llbiascorfile) zmax_dep=max(mean_bc(j)*zscaling,zmax_dep)
        if (lobsplot.and.llobsfile) then
          zmax_dep=max(stdrms_an(j)*zscaling,stdrms_fg(j)*zscaling, &
         & stdrms_obs(j)*zscaling,zmax_dep)
          if (mean_obs(j)/= 0. .and. an(j)/= 0. .and. fg(j)/= 0.) &
           &  zmin_obs=min(mean_obs(j)*zscaling,an(j)*zscaling,fg(j)*zscaling,zmin_obs)
          if (mean_obs(j)/= 0. .and. an(j)/= 0. .and. fg(j)/= 0.) &
           &  zmin_obs=min(mean_obs(j)*zscaling,an(j)*zscaling,fg(j)*zscaling,zmin_obs)
          zmax_obs=max(mean_obs(j)*zscaling,an(j)*zscaling,fg(j)*zscaling,zmax_obs)         
          zmin_nobs=min(nobs_obs(j),zmin_nobs)
          zmax_nobs=max(nobs_obs(j),zmax_nobs)
        else
          zmin_nobs=min(nobs_fg(j),zmin_nobs)
          zmax_nobs=max(nobs_fg(j),zmax_nobs)
        endif
        zmin_nscreen=min(nfl_fg(j),zmin_nscreen)
        zmax_nscreen=max(nt_fg(j),zmax_nscreen)
      else
        zmin_nobs=0
        zmax_nobs=max(nt_fg(j),zmax_nobs)
      endif
    enddo
    if (.not. screen_stat) then
      ymin_dep=zmin_dep
      ymax_dep=zmax_dep
      yint_dep=0.
    endif
    if (lobsplot) then
      ymin_obs=zmin_obs
      ymax_obs=zmax_obs
      yint_obs=0.
    endif
    !!!!!!if (.not. lobsplot) then
      ymin_nobs=real(zmin_nobs)
      ymax_nobs=real(zmax_nobs)
      yint_nobs=0.
    !!!!!!endif

  endif

  if (lcondition) then
    write(6,*) 'Opening file ', condition_file
    open(unit=9, file=condition_file, status='unknown')
    j = 0
    prevdate='0123456789'
    do
      read(9,*,end=3003) date, nuptra, zcondition, totalobs, &
        ncostvalues,cost_values_read(1:ncostvalues)
      if (prevdate(1:10) /= date(1:10)) then
        j = j + 1
        prevdate=date
      endif
      if (j>jptmax) then
        write(6,*) 'Increase jptmax!'
        call abort()
      elseif (nuptra < 0 ) then
        write(6,*) 'nuptra less than zero! ',nuptra
        call abort()
      elseif (nuptra > jpnuptra) then
        write(6,*) 'Increase jpnuptra!, nuptra=',nuptra
        call abort()
      else
        condition_number(j,nuptra) = zcondition
        cost_values(j,nuptra,1:ncostvalues)=cost_values_read(1:ncostvalues)
        write(datexval(j),'(a4,a1,a2,a1,a2,a1,a2,a6)')&
         & date(1:4),'-',date(5:6),'-',date(7:8),' ',date(9:10),':00:00'
        maxnuptra=max(maxnuptra,nuptra)
      endif
    enddo 
    3003 continue
    jpt=j                                  ! total no. of x/y values
  endif

  if (lvarbcparam) then
    if (loverlay) then 
      iloops=2
    else
      iloops=1
    endif
    overlayloop: do jloop=1,iloops
      if (jloop==1) then
        open(unit=9, file=varbcparam_file, status='unknown')
      else
        if ( cvarbctitle == '' ) then
          varbcparam_file2 = trim(overdir)//'/'//'varbc_'//trim(expver2)//'_'//trim(obstype)//'_'//trim(plev)
        else
          varbcparam_file2 = trim(overdir)//'/'//'varbc_'//trim(expver2)//trim(cvarbctitle)
        endif
        write(6,*) 'Overlay Input file ', varbcparam_file2
        open(unit=9, file=varbcparam_file2, status='unknown')
      endif

      
      j = 0
      do
        if ( cvarbctitle == '' ) then
          read(9,'(a10,1x,a)',end=3004) date,cline
          call countlist(cline,inb)
          inb=inb-2
          read(cline,fmt=*)  ncount,mode,varbc_pp_all
          if (index(mode,'to3')==0) then
            jp_s=4
            fac=1.
          else
            if ( varno == '') then
              jp_s=5
              fac=46696.
            elseif (trim(varno) == '174') then
              jp_s=6
              fac=1.
            else
              jp_s=6
              fac=46696.
            endif
          endif
          ncount=varbc_pp_all(jp_s)
        else
          read(9,'(a10,1x,a)',end=3004) date,cline
          call countlist(cline,inb)
          inb=inb-3
          read(cline,fmt=*)  nvarbc_ix,nfac,ncount,varbc_pp_all(1:inb)
          fac=float(nfac)
          jp_s=0
        endif
        jp = 0
        do jpp = jp_s+1, inb
          if (varbc_pp_all(jpp) /= 999) then
           jp = jp + 1
           iparam(jp) = jpp-jp_s-1
           varbc_pp(jp)=varbc_pp_all(jpp)
           varbc_pp(jp)=fac*varbc_pp(jp)
          endif
        enddo
        jpr = jp                              ! number of bias parameters

        if (date=='0000000000') then
          varbc_p0(1:jpr,jloop) = varbc_pp(1:jpr)
          lvarbcinit=.true.
        else
          j = j + 1
          if (j>jptmax) then
            write(6,*) 'Increase jptmax!'
          else
            varbc_p(j,1:jpr,jloop) = varbc_pp(1:jpr)
            nobs_vb(j,jloop) = ncount
            if (.not.loverlay) then 
              zmin_nobs = min(nobs_vb(j,jloop),zmin_nobs)
              zmax_nobs = max(nobs_vb(j,jloop),zmax_nobs)
            endif
            write(idatexval(j,jloop),'(a4,a1,a2,a1,a2,a1,a2,a6)')&
             & date(1:4),'-',date(5:6),'-',date(7:8),' ',date(9:10),':00:00'
          endif
        endif
      enddo 
      3004 continue
      close(9)
      if (jloop==1) then
        jpt1=j                                  ! total no. of x/y values
        jpt=j                                   ! total no. of x/y values
      else
        jpt2=j                                  ! total no. of x/y values
      endif
    enddo overlayloop
    if (loverlay) then 
      exp1loop: do jcount1=1,jpt1
        llfound=.false.
        exp2loop: do jcount2=1,jpt2
          if (idatexval(jcount1,iexp1)==idatexval(jcount2,iexp2)) then
            varbc_p0(1:jpr,iexp1)=varbc_p0(1:jpr,iexp1)-varbc_p0(1:jpr,iexp2) 
            varbc_p(jcount1,1:jpr,iexp1)=varbc_p(jcount1,1:jpr,iexp1)-varbc_p(jcount2,1:jpr,iexp2)
            nobs_vb(jcount1,iexp1) = nobs_vb(jcount1,iexp1) - nobs_vb(jcount2,iexp2)
            zmin_nobs = min(nobs_vb(jcount1,iexp1),zmin_nobs)
            zmax_nobs = max(nobs_vb(jcount1,iexp1),zmax_nobs)
            datexval(jcount1)=idatexval(jcount1,iexp1)
            llfound=.true.
            cycle exp2loop
          endif
        enddo exp2loop 
        if (.not. llfound) then
          !! Reset to zero because overlay is not available
          !! or call abort ............
        endif
        zmin_nobs = min(nobs_vb(jcount1,iexp1),zmin_nobs)
        zmax_nobs = max(nobs_vb(jcount1,iexp1),zmax_nobs)
      enddo exp1loop  
    else 
      datexval(:)=idatexval(:,iexp1)
    endif
    if (.not. lvarbcinit) then
      do jp = 1, jpr
        varbc_p0(jp,1) = varbc_p(1,jp,iexp1)
      enddo
    endif
    ymin_nobs = real(zmin_nobs)
    ymax_nobs = real(zmax_nobs)
    yint_nobs = 0.
  endif

  !-----------------------------------------------------------------
  !  compute moving average or weighted moving average
  !
  if (screen_stat) lmoving_average=.false.

  if (lmoving_average) then

    if (.not. lvarbcparam) then

      mva_fg(:)=0. 
      mva_an(:)=0. 
      mva_ndat(:)=0.
      nshift=nd_mva/2
      do j=1,jpt-nd_mva
        normobs=0
        ncount=0
        i=j+nshift
        do k=j,j+nd_mva-1
          if(stdrms_fg(k) > 0.) then
            if(moving_average_weighted) then
              ncount=ncount+1
              normobs=normobs+nobs_fg(k)
              mva_fg(i)=mva_fg(i)+real(nobs_fg(k))*stdrms_fg(k)           
              mva_an(i)=mva_an(i)+real(nobs_fg(k))*stdrms_an(k)          
            else
              ncount=ncount+1
              mva_fg(i)=mva_fg(i)+stdrms_fg(k)           
              mva_an(i)=mva_an(i)+stdrms_an(k)          
              mva_ndat(i)=mva_ndat(i)+real(nobs_fg(k))    
            endif
          endif
        enddo
        if(moving_average_weighted) then
          if(normobs > 0 .and. ncount > nshift) then
            mva_fg(i)=mva_fg(i)/real(normobs)    
            mva_an(i)=mva_an(i)/real(normobs)   
          else
            mva_fg(i)=0.
            mva_an(i)=0.
            mva_ndat(i)=0.
          endif
        else
          if(ncount > nshift) then
            mva_fg(i)=mva_fg(i)/real(ncount)        
            mva_an(i)=mva_an(i)/real(ncount)       
            mva_ndat(i)=mva_ndat(i)/real(ncount)    
          else
            mva_fg(i)=0.
            mva_an(i)=0.
            mva_ndat(i)=0.
          endif
        endif  ! moving_average_weighted
      enddo

    else ! if(lvarbcparam) then

      mva_ndat(:)=0.
      nshift=nd_mva/2
      do j=1,jpt-nd_mva
        normobs=0
        ncount=0
        i=j+nshift
        do k=j,j+nd_mva-1
          ncount=ncount+1
          mva_ndat(i)=mva_ndat(i)+real(nobs_vb(k,iexp1))
        enddo
        if(ncount > nshift) then
          mva_ndat(i)=mva_ndat(i)/real(ncount)
        else
          mva_ndat(i)=0.
        endif
      enddo

    endif

  endif ! moving average
      
  !
  ! ---------------------------------------------------------------------------
  !  copy the curve(s) to the plot arrays: yval (for rms/bias or data usage in case of screen_stat=.T.)
  !  and ndat (for the obs)
  !  For case .not. screening statistics
  !     yval(:,1) - 1st curve ob-fg rms 
  !     yval(:,2) - 2nd curve ob-an rms 
  !     yval(:,3) - 3rd curve ob-fg bias 
  !     yval(:,4) - 4th curve ob-an bias 
  !     yval(:,5) - 5rd curve mov. average of ob-fg rms OR  observations rms/stv for the case lobsplot 
  !     yval(:,6) - 6th curve mov. average of ob-an rms 
  !     yval(:,7) - 7rd curve mov. average of ob-fg bias 
  !     yval(:,8) - 8th curve mov. average of ob-an bias 
  !  For case lobsplot (plots the obs values and its rms/std)
  !     yval(:,9)  - 9th curve obs 
  !     yval(:,10) - 10th curve fg
  !     yval(:,11) - 11th curve an
  !  For case lobsvalueonlyplot (plots the obs values only)
  !     yval(:,9)  - 9th curve obs 
  !  For case .not. lobsplot
  !     ndat(:,1) - 1st curve number of used observations 
  !     ndat(:,2) - 2nd mov. average of used observations OR total data for the case lobsplot 
  !  For the case lobsplot (screening statistics on the 3rd plot) 
  !     ndat(:,3) - curve passive data 
  !     ndat(:,4) - curve blacklist data 
  !     ndat(:,5) - curve failed
  !     ndat(:,6) - curve var-QC rejected
  !  For case screening statistics
  !     yval(:,1) - 1st curve total data
  !     yval(:,2) - 2nd curve passive data  
  !     yval(:,3) - 3rd curve blacklist  
  !     yval(:,4) - 4th curve failed 
  !     yval(:,5) - 5rd curve used 
  !     yval(:,6) - 6th curve varQC-rejected 
     
  ymin_vb =  1.0e10
  ymax_vb = -1.0e10
  ymin_bc =  1.0e10
  ymax_bc = -1.0e10
  do j=1, jpt
    !!if(.not. screen_stat .and. .not. lvarbcparam .and. .not. lcondition) then
    if(lcondition) then
      do jn=0,nuptra
        yval(j,jn+1)=condition_number(j,jn)
      enddo
    elseif(screen_stat) then
      yval(j,1)=real(nt_fg(j))
      yval(j,2)=real(np_fg(j))
      yval(j,3)=real(nbl_fg(j))
      yval(j,4)=real(nfl_fg(j))
      yval(j,5)=real(nu_fg(j))
      yval(j,6)=real(nrej_fg(j))
    elseif(lvarbcparam) then
      do jp = 1, jpr
        yval(j,jp) = varbc_p(j,jp,iexp1) - varbc_p0(jp,iexp1)
        ymin_vb = min(yval(j,jp),ymin_vb)
        ymax_vb = max(yval(j,jp),ymax_vb)
      enddo
      ndat(j,1)=real(nobs_vb(j,iexp1))
      ndat(j,2)=mva_ndat(j)
    else
      yval(j,1)=stdrms_fg(j)*zscaling
      yval(j,2)=stdrms_an(j)*zscaling
      yval(j,3)=mean_fg(j)*zscaling
      yval(j,4)=mean_an(j)*zscaling
      if(lmoving_average) then
        yval(j,5)=mva_fg(j)*zscaling
        yval(j,6)=mva_an(j)*zscaling
      endif
      yval(j,7)=mean_vb(j)*zscaling
      yval(j,8)=mean_bc(j)*zscaling

      if (lobsplot .and. llobsfile .and. llscreen_stat) then
        ndat(j,1)=nu_fg(j)
        ndat(j,2)=nt_fg(j)
        ndat(j,3)=np_fg(j)
        ndat(j,4)=nbl_fg(j)
        ndat(j,5)=nfl_fg(j)
        ndat(j,6)=nrej_fg(j)
        if (ndat(j,2) .eq. 0) then
          ndat(j,:)=zmissing
          yval(j,:)=zmissing
        endif
      else
        ndat(j,1)=real(nobs_fg(j))
      endif

      if (lobsplot) then
        yval(j,9)=mean_obs(j)*zscaling
        if (.not.lobsvalueonlyplot) then
          yval(j,5)=stdrms_obs(j)*zscaling
          yval(j,10)=fg(j)*zscaling
          yval(j,11)=an(j)*zscaling
        else
          ndat(j,1)=real(nobs_obs(j))     
        endif
      endif
      if(lmoving_average) ndat(j,2)=mva_ndat(j)
    endif
    ! To ensure that MAGICS leaves gaps in the curve where no data is available
    if (screen_stat) then
      ndat(j,1)=nu_fg(j)
      ndat(j,2)=nt_fg(j)
      ndat(j,3)=np_fg(j)
      ndat(j,4)=nbl_fg(j)
      ndat(j,5)=nfl_fg(j)
      ndat(j,6)=nrej_fg(j)
      if (ndat(j,2) .eq. 0) then
        yval(j,:)=zmissing
      endif
    elseif (.not. lvarbcparam .and. .not. lcondition .and. .not. lobsplot) then
      if (ndat(j,1).eq.0) then
        yval(j,1:7)=zmissing
        yval(j,9:)=zmissing
      endif
      if (lbiascor.and.llbiascorfile) then
        if (nobs_bc(j).eq.0) then
          yval(j,8)=zmissing
        endif
      endif
    endif
  enddo
     
  ! --------------------------------------------------------------
  ! call the subroutine to plot the timeseries graphs 
  ! 
  if(.not. screen_stat .and. .not. lvarbcparam .and. .not. lcondition) then 
    num=jpt
    jpcurv=4
    ncurv=4
    ymin=ymin_dep
    ymax=ymax_dep
    yint=yint_dep
    curcol(1)='red'
    curcol(2)='blue'
    curcol(3)='red'
    curcol(4)='blue'
    curcol(5)='green'
    curcol(6)='violet'
    curcol(7)='brown'
    curcol(8)='black'
    curshp(1)='solid'
    curshp(2)='solid'
    curshp(3)='dot'
    curshp(4)='dot'
    curshp(5)='solid'
    curshp(6)='solid'
    curshp(7)='solid'
    curshp(8)='solid'
    curthi(1)=5
    curthi(2)=5
    curthi(3)=5
    curthi(4)=5
    curthi(5)=6
    curthi(6)=6
    curthi(7)=6
    curthi(8)=6
    if (lobsplot) then
      jpcurv=5
      ncurv=5
      curcol(5)='kelly_green'
      curshp(5)='solid'
      curthi(5)=5
    endif
    ntxt=2

    if (lmoving_average) write(cnd_mva, '(i3)') nd_mva


    units='undef'
    if ( index(obstype,'SYNOP-Ps')   > 0 .OR.               &
         index(obstype,'DRIBU-Ps')   > 0     )  units='hPa'

    if ( index(obstype,'SYNOP-RH2m') > 0 .OR.               &
         index(obstype,'SSMI-TCWV')  > 0 .OR.               &
         index(obstype,'TEMP-rh')    > 0     ) units='%'

    if ( index(obstype,'SYNOPland-gz')   > 0 )  units='(m/s)^2'

    if ( index(obstype,'TEMP-T')     > 0 .OR.            &
         index(obstype,'Drop-T')     > 0 .OR.            &
         index(obstype,'AIREP-T')    > 0 .OR.            &
         index(obstype,'TOVS')       > 0 .OR.            &
         index(obstype,'Meteosat')   > 0 .OR.            &
         index(obstype,'GOES')       > 0 .OR.            &
         index(obstype,'AIRS')       > 0 .OR.            &
         index(obstype,'SSMI-1C')       > 0 .OR.            &
         index(obstype,'Temp')  > 0     ) units='K'

    if ( index(obstype,'TEMP-q')     > 0 ) units='g/kg'

    if ( index(obstype,'Ozone')     > 0 ) units='DU'

    if ( index(obstype,'CO2')     > 0 ) units='ppm'

    if ( index(obstype,'PWC')     > 0 ) units='kg/m^2'

    if ( index(obstype,'TEMP-U')  > 0 .OR.               &
         index(obstype,'TEMP-V')  > 0 .OR.               &
         index(obstype,'Drop-wind')  > 0 .OR.            &
         index(obstype,'DRIBU-U') > 0 .OR.               &
         index(obstype,'DRIBU-10m_speed') > 0 .OR.                          & 
         index(obstype,'SYNOP-10m_speed') > 0 .OR.                          & 
         index(obstype,'PILOT-U') > 0 .OR.               &
         index(obstype,'PILOT-V') > 0 .OR.               &
         index(obstype,'SATOB-U') > 0 .OR.               &
         index(obstype,'SATOB-V') > 0 .OR.               &
         index(obstype,'AIREP-U') > 0 .OR.               &
         index(obstype,'AIREP-V') > 0     )  units ='m/s'

    if (plev == '')   text(1)=trim(expver)//' ('//trim(stream)//'): '&
      & //trim(obstype)//'  '//trim(creg)//'            '//trim(cflagfilter) 
    if (plev /= '')   text(1)=Trim(expver)//' ('//trim(stream)//'): '&
      & //trim(obstype)//'  '//trim(plev)//' hPa  '//trim(creg)//'            '//trim(cflagfilter) 
    call psetc('TEXT_QUALITY','high')
    if (lobsplot) then
      if (plev == '') then
        text(1)=trim(expver)//' ('//trim(stream)//'): '//trim(obstype)//'  '&
        & //trim(creg)//'            '//trim(cflagfilter) 
      else
        if(obstype(1:5) == 'Ozone' .or. obstype(1:3) == 'Temp' .or. obstype(1:3) == 'PWC') then
          text(1)=trim(expver)//' ('//trim(stream)//'): '//trim(obstype)//' Layer: '&
          &//trim(plev)//' Pa  '//trim(creg)//'            '//trim(cflagfilter) 
        else
          text(1)=trim(expver)//' ('//trim(stream)//'): '//trim(obstype)//'  '&
          &//trim(plev)//' hPa  '//trim(creg)//'            '//trim(cflagfilter) 
        endif
      endif
    endif
    call preset('TEXT_QUALITY')
    if (plev /= '' .AND. lsat) text(1)=trim(expver)//' ('//trim(stream)//')  : '&
     &//trim(obstype)//'  Ch '//trim(plev)//'  '//trim(creg)//'            '//trim(cflagfilter) 

    if (lstdev) then 
      rmsstdev='St. dev.'
    else
      rmsstdev='rms'
    endif
            
    if (lvarbc.and.llvarbiasfile) then
      ncurv=ncurv+1
      yval(:,ncurv)=yval(:,7)
      curcol(ncurv)=curcol(7)
      curshp(ncurv)=curshp(7)
      curthi(ncurv)=curthi(7)
    endif

    if (lbiascor.and.llbiascorfile) then
      ncurv=ncurv+1
      yval(:,ncurv)=yval(:,8)
      curcol(ncurv)=curcol(8)
      curshp(ncurv)=curshp(8)
      curthi(ncurv)=curthi(8)

      zmean_rebase_bc_plot=zmean_rebase_bc*zscaling
      if (abs(zmean_rebase_bc_plot)>0.1) then
        write(coffset,'(sp, f7.2)') -1.0*zmean_rebase_bc_plot
      elseif (abs(zmean_rebase_bc_plot)>0.01) then
        write(coffset,'(sp, f8.3)') -1.0*zmean_rebase_bc_plot
      elseif (abs(zmean_rebase_bc_plot)>0.001) then
        write(coffset,'(sp, f9.4)') -1.0*zmean_rebase_bc_plot
      else
        coffset = ' '
      endif
    endif
    
    if (lobsplot) then
      zfirst_stdrms_obs_plot=zfirst_stdrms_obs*zscaling
      if (abs(zfirst_stdrms_obs_plot)>0.1) then
        write(cobsoffset,'(sp, f7.2)') -1.0*zfirst_stdrms_obs_plot
      elseif (abs(zfirst_stdrms_obs_plot)>0.01) then
        write(cobsoffset,'(sp, f8.3)') -1.0*zfirst_stdrms_obs_plot
      elseif (abs(zfirst_stdrms_obs_plot)>0.001) then
        write(cobsoffset,'(sp, f9.4)') -1.0*zfirst_stdrms_obs_plot
      else
        cobsoffset = ' '
      endif
    endif



    if (lvarbc.and.llvarbiasfile .and. lbiascor.and.llbiascorfile) then
      call psetc('TEXT_QUALITY','high')
      text(2)=trim(rmsstdev)//' and bias (' // trim(units) // &
         &  ") <font colour='red'> OB-FG (red) </font> <font colour='blue'> OB-AN (blue) </font> &
         &  <font colour='black'> BIASCOR (black) </font>"//adjustl(trim(coffset))&
         & //" <font colour='brown'> VARBC (brown) </font>"
    elseif (lvarbc.and.llvarbiasfile) then
      text(2)=trim(rmsstdev)//' and bias (' // trim(units) // &
         &  ") <font colour='red'> OB-FG (red) </font> <font colour='blue'> &
         & OB-AN (blue) < </font> font colour='brown'> VARBC (brown) </font>"
    elseif (lobsplot.and.lbiascor.and.llbiascorfile) then
         text(2)=trim(rmsstdev)// '(solid lines)  and bias (dashed lines) (' // trim(units) //") &
         & <font colour='kelly_green'> OBS </font> "// adjustl(cobsoffset) // "<font colour='red'> &
         & OB-FG <font colour='blue'>  OB-AN </font> <font colour='black'>           BIASCOR </font>"// adjustl(trim(coffset))
    elseif (lobsplot) then
         text(2)=trim(rmsstdev)// '(solid lines)  and bias (dashed lines) (' // trim(units) //") &
         & <font colour='kelly_green'> OBS </font> "// adjustl(cobsoffset) // "<font colour='red'>  &
         & OB-FG </font> <font colour='blue'>  OB-AN </font>" 
    elseif (lbiascor.and.llbiascorfile) then
      text(2)=trim(rmsstdev)//' and bias (' // trim(units) // &
         &  ") <font colour='red'> OB-FG (red) </font> <font colour='blue'> OB-AN (blue) </font> &
         & <font colour='black'> BIASCOR (mean) </font>"//adjustl(trim(coffset))
    elseif (lcondition) then
      text(2)=trim(rmsstdev)//' and bias (' // trim(units) // &
         &  ") <font colour='red'> OB-FG (red) </font> <font colour='blue'> OB-AN (blue) </font>"
    else
      text(2)=trim(rmsstdev)//' and bias (' // trim(units) // &
         &  ")  <font colour='red'> OB-FG (red) </font> <font colour='blue'> OB-AN (blue) </font>"
    endif
    call preset('TEXT_QUALITY')
    
    if (.not.lobsplot) then

    call plot_curves(yval(1:jpt,:),jpt,jpcurv,num,ncurv,ntxt,&
                     format,pic,pop,&
                     axmindate,axmaxdate,idatediff,datexval(1:jpt),ymin,ymax,yint,&
                     text(1:ntxt),curcol(1:ncurv),curshp(1:ncurv),curthi(1:ncurv),print,lulog,logscale,zmissing)

    endif 

    if (lobsplot .and. llobsfile) then
      if (lobsvalueonlyplot) then
        jpcurv=1
        ncurv=1
        curcol(1)='red'
        yval(:,1)=yval(:,9)
      else 
        jpcurv=3
        ncurv=3
        curcol(1)='kelly_green'
        curcol(2)='red'
        curcol(3)='blue'
        yval(:,1)=yval(:,9)
        yval(:,2)=yval(:,10)
        yval(:,3)=yval(:,11)
      endif
      ymin=ymin_obs
      ymax=ymax_obs
      yint=yint_obs
      curshp(1)='solid'
      curshp(2)='solid'
      curshp(3)='solid'
      curthi(1)=5
      curthi(2)=5
      curthi(3)=5

      call psetc('TEXT_QUALITY','high')
      if (lobsvalueonlyplot) then
        Text(2)='<font colour="red">OBS  (' // trim(units) // ')'
      else
        Text(2)='<font colour=\"keyy_green\">OBS &
        &  <font colour=\"red\"> FG &
        &  <font colour=\"blue\"> AN &
        &  <font colour=\"black\"> (' // trim(units) //')'
      endif
      call preset('TEXT_QUALITY')

      call plot_curves(yval(1:jpt,:),jpt,jpcurv,num,ncurv,ntxt,&
                       format,pic,pop,&
                       axmindate,axmaxdate,idatediff,datexval(1:jpt),ymin,ymax,yint,&
                       text(1:ntxt),curcol(1:ncurv),curshp(1:ncurv),curthi(1:ncurv),print,lulog,logscale,zmissing)

      if (llscreen_stat) then
        num=jpt
        jpcurv=6
        ncurv=6
        ymin=0
        ymax=zmax_nscreen
        yint=0
        if (ymin .eq. ymax) then
          ymax=ymin+1.
          lnodata=.true.
        endif
        ndat(j,1)=nu_fg(j)
        ndat(j,2)=nt_fg(j)
        ndat(j,3)=np_fg(j)
        ndat(j,4)=nbl_fg(j)
        ndat(j,5)=nfl_fg(j)
        ndat(j,6)=nrej_fg(j)

        curcol(1)='green'
        curcol(2)='blue'
        curcol(3)='orange'
        curcol(4)='black'
        curcol(5)='red'
        curcol(6)='magenta'
        curshp(1)='solid'
        curshp(2)='dash'
        curshp(3)='solid'
        curshp(4)='dot'
        curshp(5)='solid'
        curshp(6)='dot'
        curthi(1)=7
        curthi(2)=6
        curthi(3)=4
        curthi(4)=6
        curthi(5)=6
        curthi(6)=6
        ntxt=2
   
        text(1)=trim(expver)//' ('//trim(stream)//'): Screening statistics  '&
            & //trim(obstype)//'  '//trim(creg)
        text(2)="<font colour='blue'>Total </font> &
         &<font colour='orange'>  Passive </font> &
         &<font colour='black'>  Blacklist </font> &
         &<font colour='red'>  Failed </font> &
         &<font colour='green'>  Used </font> &
         &<font colour='magenta'>  varQC-rejected </font> "
        if (lnodata) text(2)="<font colour='blue'> Total </font> (No Data) &
         &<font colour='orange'>  Passive </font> &
         &<font colour='black'> Blacklist </font> &
         &<font colour='red'>  Failed </font> &
         &<font colour='green'>  Used </font> &
         &<font colour='magenta'>  varQC-rejected </font> "
  
        call plot_curves(ndat(1:jpt,:),jpt,jpcurv,num,ncurv,ntxt,&
                         format,pic,pop,&
                         axmindate,axmaxdate,idatediff,datexval(1:jpt),ymin,ymax,yint,&
                         text(1:ntxt),curcol(1:ncurv),curshp(1:ncurv),curthi(1:ncurv),print,lulog,logscale,zmissing)
  
        lnodata=.false.
      endif 
    endif 

      if (moving_average_weighted) then 
        jpcurv=1
        ncurv=1
      else
        jpcurv=2
        ncurv=2
      endif
      ymin=ymin_nobs
      ymax=ymax_nobs
      if (ymin .eq. ymax) ymax=ymin+1.
      yint=yint_nobs
      curcol(1)='KELLY_GREEN'
      curcol(2)='BLACK'
      curshp(1)='solid'
      curshp(2)='solid'
      curthi(1)=4
      curthi(2)=4
      ntxt=2
      if (.not. lmoving_average) text(2)="<font colour='kelly_green'> Daily used observations (green)"
      if (lmoving_average) text(2)="<font colour='kelly_green'> Daily used observations (green) </font>"&
        & // "<font colour='black'> " // trim(cnd_mva) //" days MA (black) </font>"
      if (moving_average_weighted) text(2)="<font colour='kelly_green'> Daily used observations (green)"
      
      call plot_curves(ndat(1:jpt,:),jpt,jpcurv,num,ncurv,ntxt,&
                       format,pic,pop,&
                       axmindate,axmaxdate,idatediff,datexval(1:jpt),ymin,ymax,yint,&
                       text(1:ntxt),curcol(1:ncurv),curshp(1:ncurv),curthi(1:ncurv),print,lulog,logscale,zmissing)

  elseif (lcondition) then
    num=jpt
    jpcurv=nuptra+1
    ncurv=nuptra+1
    !!ymin=0.
    ymin=minval(condition_number(1:jpt,:),condition_number(1:jpt,:)>0.99)
    ymax=maxval(condition_number(1:jpt,:))
    yint=0.0
    curcol(1)='black'
    curcol(2)='blue'
    curcol(3)='red'
    curshp(1)='solid'
    curshp(2)='solid'
    curshp(3)='solid'
    curthi(1)=5
    curthi(2)=5
    curthi(3)=5
    ntxt=2
    text(1)=trim(expver)//' ('//trim(stream)//')  : Condition numbers'
    if (nuptra == 0) then
      text(2)=' First Minimization (black)'
    elseif (nuptra == 1) then
      text(2)=" First Minimization (black) <font colour='blue'>   Second Minimization (blue) </font>"
    elseif (nuptra == 2) then
      text(2)=" First Minimization (black) <font colour='blue'>   Second Minimization (blue) </font>  &
      & <font colour='red'>  Third Minimization (red) </font>"
    else
      write(6,*) ' obstat_timeseries: update curve layout and texts for nuptra > 2'
      call abort()
    endif
    call plot_curves(yval(1:jpt,:),jpt,jpcurv,num,ncurv,ntxt,&
                     format,pic,pop,&
                     axmindate,axmaxdate,idatediff,datexval(1:jpt),ymin,ymax,yint,&
                     text(1:ntxt),curcol(1:ncurv),curshp(1:ncurv),curthi(1:ncurv),print,lulog,logscale,zmissing)
      
    num=jpt
    jpcurv=nuptra+1
    ncurv=nuptra+1
    !!ymin=0.
    do jn=0,nuptra
      yval(1:jpt,jn+1)=cost_values(1:jpt,jn,2)
    enddo
    ymin=minval(yval(1:jpt,:),yval(1:jpt,:)>0.99)
    ymax=maxval(yval(1:jpt,:))
    yint=0.0
    curcol(1)='black'
    curcol(2)='blue'
    curcol(3)='red'
    curshp(1)='solid'
    curshp(2)='solid'
    curshp(3)='solid'
    curthi(1)=5
    curthi(2)=5
    curthi(3)=5
    ntxt=2
    text(1)=trim(expver)//' ('//trim(stream)//')  : Jb cost function values'
    if (nuptra == 0) then
      text(2)=' First Minimization (black)'
    elseif (nuptra == 1) then
      text(2)=" First Minimization (black) <font colour='blue'>   Second Minimization (blue) </font>"
    elseif (nuptra == 2) then
      text(2)=" First Minimization (black) &
       & <font colour='blue'>   Second Minimization (blue)  </font> &
       & <font colour='red'>  Third Minimization (red) </font>"
    else
      write(6,*) ' obstat_timeseries: update curve layout and texts for nuptra > 2'
      call abort()
    endif
    call plot_curves(yval(1:jpt,:),jpt,jpcurv,num,ncurv,ntxt,&
                     format,pic,pop,&
                     axmindate,axmaxdate,idatediff,datexval(1:jpt),ymin,ymax,yint,&
                     text(1:ntxt),curcol(1:ncurv),curshp(1:ncurv),curthi(1:ncurv),print,lulog,.false.,zmissing)
      
  elseif (lvarbcparam) then
    num=jpt
    jpcurv=jpr
    ncurv=jpr
    if (loverlay) then
      ymin=min(-0.05,ymin_vb)
      ymax=max( 0.05,ymax_vb)
    else
      ymin=min(-0.01,ymin_vb)
      ymax=max( 0.01,ymax_vb)
    endif
    yint=0.0
    curcol(1)='black'
    curcol(2)='blue'
    curcol(3)='magenta'
    curcol(4)='beige'
    curcol(5)='burgundy'
    curcol(6)='coral'
    curcol(7)='kelly_green'
    curcol(8)='navy'
    curcol(9)='sky'
    curcol(10)='RED'
    curcol(11)='CYAN'
    curcol(12)='BROWN'
    curcol(13)='KHAKI'
    curcol(14)='OLIVE'
    curcol(15)='ORANGE'
    curshp(1:15)='solid'
    curthi(1:15)=5
    if (jpr >= 7 ) then
      ntxt=3
    else
      ntxt=2
    endif
    write(cnd_mva, '(i3)') nd_mva
    if (loverlay) then
      if ( cvarbctitle == '' ) then
        text(1)=trim(expver)//'('//trim(stream)//') - '//trim(expver2)//'  : '&
         &//trim(obstype)//'  Ch '//trim(plev)//': Difference of bias Predictor Coefficients'
      else
        text(1)=trim(expver)//'('//trim(stream)//') - '//trim(expver2)//'  : '&
         &//trim(adjustl(cvarbctitle_disp))//': Difference of bias Predictor Coefficients'
      endif
    else
      if ( cvarbctitle == '' ) then
        text(1)=trim(expver)//' ('//trim(stream)//')  : '//trim(obstype)//'  Ch '//trim(plev)//': Bias Predictor Coefficients'
      else
        text(1)=trim(expver)//' ('//trim(stream)//')  : '//trim(adjustl(cvarbctitle_disp))//': Bias Predictor Coefficients'
      endif
    endif
    text(2)=''
    text(3)=''
    do jp = 1, jpr 
      if (abs(varbc_p0(jp,iexp1))>0.1) then
        write(coffset,'(sp, f7.2)') -1.0*varbc_p0(jp,iexp1)
      elseif (abs(varbc_p0(jp,iexp1))>0.01) then
        write(coffset,'(sp, f8.3)') -1.0*varbc_p0(jp,iexp1)
      elseif (abs(varbc_p0(jp,iexp1))>0.001) then
        write(coffset,'(sp, f9.4)') -1.0*varbc_p0(jp,iexp1)
      else
        coffset = ' '
      endif
      if (iparam(jp)<10) then
        chfmt='(2a,i1,2a,a)'
      else
        chfmt='(2a,i2,2a,a)'
      endif
      text(2)=""
      text(3)=""
      if (jp==1) write(text(2),chfmt) &
       trim(text(2)), "<font colour='black'> p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==2) write(text(2),chfmt) &
       trim(text(2)), "<font colour='blue'>   p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==3) write(text(2),chfmt) &
       trim(text(2)), "<font colour='magenta'>   p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==4) write(text(2),chfmt) &
       trim(text(2)), "<font colour='beige'>   p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==5) write(text(2),chfmt) &
       trim(text(2)), "<font colour='burgundy'>   p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==6) write(text(2),chfmt) &
       trim(text(2)), "<font colour='coral'>   p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==7) write(text(2),chfmt) &
       trim(text(2)), "<font colour='kelly_green'>   p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==8) write(text(3),chfmt) &
       trim(text(3)), "<font colour='navy'> p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==9) write(text(3),chfmt) &
       trim(text(3)), "<font colour='sky'>    p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==10) write(text(3),chfmt) &
       trim(text(3)), "<font colour='red'>   p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==11) write(text(3),chfmt) &
       trim(text(3)), "<font colour='cyan'>   p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==12) write(text(3),chfmt) &
       trim(text(3)), "<font colour='brown'>   p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==13) write(text(3),chfmt) &
       trim(text(3)), "<font colour='khaki'>   p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==14) write(text(3),chfmt) &
       trim(text(3)), "<font colour='olive'>   p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
      if (jp==15) write(text(3),chfmt) &
       trim(text(3)), "<font colour='orange'>  p(", iparam(jp), ')', adjustl(trim(coffset)),"</font>"
    enddo
    call plot_curves(yval(1:jpt,:),jpt,jpcurv,num,ncurv,ntxt,&
                     format,pic,pop,&
                     axmindate,axmaxdate,idatediff,datexval(1:jpt),ymin,ymax,yint,&
                     text(1:ntxt),curcol(1:ncurv),curshp(1:ncurv),curthi(1:ncurv),print,lulog,logscale,zmissing)

    jpcurv=2
    ncurv=2
    ymin=ymin_nobs
    ymin=int(ymin/2)
    ymax=ymax_nobs
    ymax=int(ymax_nobs*1.5)
    if (ymin .eq. ymax) ymax=ymin+1.
    yint=yint_nobs
    curcol(1)='KELLY_GREEN'
    curcol(2)='BLACK'
    curshp(1)='solid'
    curshp(2)='solid'
    curthi(1)=4
    curthi(2)=4
    ntxt=1
    if (.not. lmoving_average) text(1)="<font colour='kelly_green'> Used observations (green) </font>"
    if (lmoving_average) text(1)="<font colour='kelly_green'> Used observations (green) </font> "&
     &//trim(cnd_mva)//" value <font colour='black'> Moving Average (black) </font>"

       
    call plot_curves(ndat(1:jpt,:),jpt,jpcurv,num,ncurv,ntxt,&
                     format,pic,pop,&
                     axmindate,axmaxdate,idatediff,datexval(1:jpt),ymin,ymax,yint,&
                     text(1:ntxt),curcol(1:ncurv),curshp(1:ncurv),curthi(1:ncurv),print,lulog,logscale,zmissing)
     
  else           ! screening statistics
    num=jpt
    jpcurv=6
    ncurv=6
    ymin=ymin_nobs
    if (logscale) then
      if (lpercentage) then
        ymin=max(zpercentmin,ymin)
      else
        ymin=max(1.,ymin)
      endif
    endif
    ymax=ymax_nobs
    if (ymin .eq. ymax) then
      ymax=ymin+1.
      lnodata=.true.
    endif
    yint=yint_nobs
    curcol(1)='blue'
    curcol(2)='orange'
    curcol(3)='black'
    curcol(4)='red'
    curcol(5)='green'
    curcol(6)='magenta'
    curshp(1)='solid'
    curshp(2)='solid'
    curshp(3)='solid'
    curshp(4)='solid'
    curshp(5)='solid'
    curshp(6)='solid'
    curthi(1)=6
    curthi(2)=6
    curthi(3)=6
    curthi(4)=6
    curthi(5)=6
    curthi(6)=6
    ntxt=2
  
    if (lseparate) then
      text(1)=trim(expver)//' ('//trim(stream)//')  : Screening statistics  '&
      & //trim(obstype)//'  '//trim(utc(ic))//' UTC  '//trim(creg)
    else
      text(1)=trim(expver)//' ('//trim(stream)//')  : Screening statistics  '&
      & //trim(obstype)//'  '//trim(creg)
    endif
    text(2)='Total (blue) Passive (orange) Blacklist (black) &
     &Failed (red) Used (green) varQC-rejected (magenta)'
    if (lnodata) text(2)='Total (No Data) (blue) Passive (orange) Blacklist (black) &
     &Failed (red) Used (green) varQC-rejected (magenta)'

    call plot_curves(yval(1:jpt,:),jpt,jpcurv,num,ncurv,ntxt,&
                     format,pic,pop,&
                     axmindate,axmaxdate,idatediff,datexval(1:jpt),ymin,ymax,yint,&
                     text(1:ntxt),curcol(1:ncurv),curshp(1:ncurv),curthi(1:ncurv),print,lulog,logscale,zmissing)

    lnodata=.false.
  endif
enddo loophour 


!
!     close magics
!     ------------
      call pclose

end program timeseries
