subroutine genopt(idx,IGsat,iGsensor,mode,cpress)

!
!    DESCRIPTION
!    -----------
!    Produce generic plotting option file for statistics
!    Comprehensive tests are performed to ensure that the
!    production of options matching the generated stats
!    --------------------------------------------------
!
!    INTERFACE
!    ---------
!    CALL GENOPT(idx,IGsat,iGsensor,mode,cpress)
!    where    idx        =   stat block index
!             IGsat      =   satellite identifier
!             IGsensor   =   Instrument identifier
!             mode       =   monitoring mode
!             cpress     =   type of vertical coordinate (channel or pressure)
!
!    EXTERNALS
!    ---------
!     None
!
!    MODIFICATIONS
!
!    M. DAHOUI          ECMWF             2010/04/01          *Original*


use globvar
use statsoft
use general
use globvar
use obsdata

implicit none

integer, intent(in)            :: idx, IGsat, IGsensor
integer, allocatable           :: levels(:)
integer, allocatable           :: pres_top(:), pres_bot(:)
character(LEN=15), intent(in)  :: mode
character(LEN=3), intent(in)   :: cpress

character(LEN=80)              :: optfile
character(LEN=3000)            :: cdummy
character(LEN=3)               :: citm, ciitm
character(LEN=20)              :: cuser_flags(5), ckey

integer                        :: ii,ik,ij,il,nlevs,nparams, nscans
integer                        :: isc, if, is, it, iitm, iflag
integer                        :: ityp
integer                        :: iuser_flags(5)
logical                        :: lldata
logical                        :: llairs, lliasi, llcris

  lliasi=(IGsensor==16)
  llairs=(IGsensor==11)
  llcris=(IGsensor==27)

  allocate(levels(sta(idx)%nbbin))
  nparams=sta(idx)%nbitm
  nscans=max(1,sta(idx)%nbbin2)
  ityp=sta(idx)%typ(1)

  if (sta(idx)%fovgrib == 'y') nscans=1
  if (sta(idx)%orbitstat == 'y') nscans=2
  if (trim(cpress)=="yes") then
    allocate(pres_top(sta(idx)%nbbin))
    allocate(pres_bot(sta(idx)%nbbin))
    nlevs=0
    do ii=1, sta(idx)%nbbin
     lldata=.false.
     if (sta(idx)%lowresgrib == 'y') then
      do it=1, sta(idx)%nbr_tslot
       do isc=1, nscans
        do is=1, sta(idx)%nbsurf
         do if=1, sta(idx)%nbflag
           lldata=(lldata .or. sum(statgridH(idx)%statH(it,ii,isc,2*nparams+1,if,is)%stat2D(:,:))>0)
         enddo
        enddo
       enddo
      enddo
     elseif (sta(idx)%highresgrib == 'y') then
      do it=1, sta(idx)%nbr_tslot
       do isc=1, nscans
        do if=1, sta(idx)%nbflag
          lldata=(lldata .or. sum(statgridG(idx)%statG(it,ii,isc,2*nparams+1,if)%stat2D(:,:))>0)
        enddo
       enddo
      enddo
     endif
     if (sta(idx)%pres_t(ii)/=rindef .and. lldata) then
       nlevs=nlevs+1
       levels(nlevs)=ii
       pres_top(ii)=sta(idx)%pres_t(ii)      
       pres_bot(ii)=sta(idx)%pres_b(ii)      
     else
       pres_top(ii)=99
       pres_bot(ii)=99
     endif
    enddo
  else
    nlevs=0
    if (lliasi .or. llairs .or. llcris) then
     do ii=1, sta(idx)%nbbin
      lldata=.false.
      if (sta(idx)%lowresgrib == 'y') then
        do it=1, sta(idx)%nbr_tslot
         do isc=1, nscans
          do is=1, sta(idx)%nbsurf
           do if=1, sta(idx)%nbflag
             lldata=(lldata .or. sum(statgridH(idx)%statH(it,ii,isc,2*nparams+1,if,is)%stat2D(:,:))>0)
           enddo
          enddo
         enddo
        enddo
      elseif (sta(idx)%highresgrib == 'y') then
        do it=1, sta(idx)%nbr_tslot
         do isc=1, nscans
          do if=1, sta(idx)%nbflag
           lldata=(lldata .or. sum(statgridG(idx)%statG(it,ii,isc,2*nparams+1,if)%stat2D(:,:))>0)
          enddo
         enddo
        enddo
      endif
      if (lldata) then
        if (sta(idx)%nbchannels .gt. 0 ) then
          nlevs=nlevs+1
          levels(nlevs)=sta(idx)%channels(ii)
        else
          nlevs=nlevs+1
          if (lliasi) levels(nlevs)=miasichannel(ii)
          if (llairs) levels(nlevs)=mairschannel(ii)
          if (llcris) levels(nlevs)=mcrischannel(ii)
        endif
      endif
     enddo 
    else
      do ii=1, sta(idx)%nbbin
       lldata=.false.
       if (sta(idx)%lowresgrib == 'y') then
        do it=1, sta(idx)%nbr_tslot
         do isc=1, nscans
          do is=1, sta(idx)%nbsurf
           do if=1, sta(idx)%nbflag
            lldata=(lldata .or. sum(statgridH(idx)%statH(it,ii,isc,2*nparams+1,if,is)%stat2D(:,:))>0)
           enddo
          enddo
         enddo
        enddo
       elseif (sta(idx)%highresgrib == 'y') then
        do it=1, sta(idx)%nbr_tslot
         do isc=1, nscans
          do if=1, sta(idx)%nbflag
            lldata=(lldata .or. sum(statgridG(idx)%statG(it,ii,isc,2*nparams+1,if)%stat2D(:,:))>0)
          enddo
         enddo
        enddo
      endif
      if (lldata) then
       if (sta(idx)%nbchannels .gt. 0 ) then
         nlevs=nlevs+1
         levels(nlevs)=sta(idx)%channels(ii)
       else
         nlevs=nlevs+1
         levels(nlevs)=ii
       endif
      endif
     enddo 
    endif
   endif

    write(optfile,'(4(A,A1),I3.3,A1,I3.3,A)') cexpver,'_',TRIM(cstream),'_',trim(sta(idx)%typnam),'_',&
              trim(mode),'_',IGsat,'_',IGsensor,'.opt'
    open(unit=30,file=optfile,form='formatted')

    write(30,*)   "#"
    write(30,*)   "# Generic Plotting options file"
    write(30,*)   "#"
    write(30,*)   "#===================================================================="
    write(30,*)   ""
    write(30,*)   "#===================================================================="
    write(30,*)   "#   Define mode, satellites and sensors"
    write(30,*)   "#   to monitor."
    write(30,*)   "#===================================================================="    

    write(30,*)   "MODE=",trim(mode)  
    write(30,*)   "CODETYPE=",trim(sta(idx)%typnam)  
    if (ityp==250) then
      write(cdummy,*) gpsvertbin
      write(30,*)   "GPSVERTBIN=",trim(ADJUSTL(cdummy))  
    endif
    write(30,*)   "set -A SATIDS ",IGsat
    write(30,*)   "set -A SENSORS ",IGsensor
    if (ireporttype /= nindef) then
      write(cdummy,*) sta(idx)%reportype(1)
      write(30,*)   "REPORTYPE=",trim(ADJUSTL(cdummy))  
    endif

    write(30,*)   "#--------------------------------------------------------------------"
    write(30,*)   "#  Define channels/levels to monitor"
    write(30,*)   "#  (namelist sel_lev)"
    write(30,*)   "#  only activate the DATASTREAM when it's available"
    write(30,*)   "#--------------------------------------------------------------------"    


    write(cdummy,*) nlevs
    write(30,*)   "NSELECT=",trim(ADJUSTL(cdummy))
    write(cdummy,'(500(I4,1X))') (levels(il), il=1,nlevs)
    write(30,'('' ISEL_CHAN='',3A)') "'",trim(ADJUSTL(cdummy)),"'"
    if (trim(cpress)=="yes") then
      write(cdummy,'(500(I6,1X))') (int(pres_top(il)),il=1,sta(idx)%nbbin)
      write(30,'('' set -A PRES_T '',A)') trim(ADJUSTL(cdummy))
      write(cdummy,'(500(I6,1X))') (int(pres_bot(il)),il=1,sta(idx)%nbbin)
      write(30,'('' set -A PRES_B '',A)') trim(ADJUSTL(cdummy))
    endif


    if ( sta(idx)%nbbin2 .ne. 0 .and. sta(idx)%coorditem2 == ifov_item ) then
      write(30,*)   "#"
      write(30,*)   "#"
      write(cdummy,*) sta(idx)%sizebin2
      write(30,*)   "FOVSIZE=",trim(ADJUSTL(cdummy))
      write(cdummy,'(90(I4,1X))') (il, il=1,sta(idx)%nbbin2)
      write(30,'('' ISEL_FOV='',3A)') "'",trim(ADJUSTL(cdummy)),"'"
    endif

    if (sta(idx)%orbitstat == 'y') then
      write(30,*)   "#"
      write(30,*)   "#"
      write(30,*)   "ORBITSTAT=true"
      write(30,*)   "#"
      write(30,*)   "#"
    endif

    write(30,*)   ""
    if (sta(idx)%nbstreams .gt. 0 ) then
       write(cdummy,*) sta(idx)%streams(1)
       write(30,*)   "DATASTREAM=",trim(ADJUSTL(cdummy))
    endif
    write(30,*)   ""
    write(30,*)   "#--------------------------------------------------------------------"
    write(30,*)   "#  Define time averaging parameters"
    write(30,*)   "#  (namelist time_average)"
    write(30,*)   "#  TSLOT_H should be equal to statistics time step (in the GRIB file)"
    write(30,*)   "#--------------------------------------------------------------------"
    write(cdummy,*) sta(idx)%tslot
    write(30,*)   "TSLOT_H=",trim(ADJUSTL(cdummy))
    write(30,*)   ""
    write(30,*)   "#--------------------------------------------------------------------"
    write(30,*)   "#  Define monitoring files to output"
    write(30,*)   "#--------------------------------------------------------------------"

    if (sta(idx)%lowresgrib == 'y') write(30,*)   "L_HIST=",'true'
    if (sta(idx)%lowresgrib == 'y') write(30,*)   "L_HOV=",'true'
    if (sta(idx)%highresgrib == 'y') write(30,*)  "L_GEO=",'true'
    if (sta(idx)%scatwrite == 'y') write(30,*)    "L_SCAT=",'true'
    if (sta(idx)%locgrib == 'y' .and. sta(idx)%lloc) write(30,*)    "L_LOC=",'true'

    write(30,*)   ""
    write(30,*)   "#--------------------------------------------------------------------"
    write(30,*)   "#  Define output for history files"
    write(30,*)   "#  variables HIST_CHOICE to customize the output"
    write(30,*)   "#  select HIST_CHOICE from obs_fg/obs_fg_an/obs_fg_bcor/obs_fg_an_bcor"
    write(30,*)   "#  or customize a new one in $SCRIPTDIR/hist_templates.sh"
    write(30,*)   "#  Default is obs_fg_an_bcor (see $SCRIPTDIR/hist_templates.sh)"
    write(30,*)   "#--------------------------------------------------------------------"
    if (any(sta(idx)%itm(:)==51)) then
      write(30,*)   "HIST_CHOICE='anso'"
    elseif (any(sta(idx)%itm(:)==52)) then
      write(30,*)   "HIST_CHOICE='fso'"
    elseif (any(sta(idx)%itm(:)==86)) then
      write(30,*)   "HIST_CHOICE='far_rate'"
    elseif (any(sta(idx)%itm(:)==87)) then
      write(30,*)   "HIST_CHOICE='miss_rate'"
    elseif (any(sta(idx)%itm(:)==88)) then
      write(30,*)   "HIST_CHOICE='hit_rate'"
    elseif (any(sta(idx)%itm(:)==89)) then
      write(30,*)   "HIST_CHOICE='corr_nul'"
    else
      write(30,*)   "HIST_CHOICE='obs_fg_an_bcor'"
    endif


    write(30,*)   ""
    write(30,*)   "#--------------------------------------------------------------------"
    write(30,*)   "#  areas (namelist history_area)"
    write(30,*)   "#--------------------------------------------------------------------"
    if (sta(idx)%locgrib == 'y' .and. sta(idx)%lloc) then
      write(cdummy,*) sta(idx)%nbrlocareas+1
      write(30,*)   "NAREA=",trim(ADJUSTL(cdummy))
      write(cdummy,'(30('','',f6.1))') (sta(idx)%locareaswest(il),il=1,sta(idx)%nbrlocareas)
      write(30,*)   "LON_WEST='0.",trim(ADJUSTL(cdummy)),"'"
      write(cdummy,'(30('','',f6.1))') (sta(idx)%locareaseast(il),il=1,sta(idx)%nbrlocareas)
      write(30,*)   "LON_EAST='360.",trim(ADJUSTL(cdummy)),"'"
      write(cdummy,'(30('','',f6.1))') (sta(idx)%locareasnorth(il),il=1,sta(idx)%nbrlocareas)
      write(30,*)   "LAT_NORTH='90.",trim(ADJUSTL(cdummy)),"'"
      write(cdummy,'(30('','',f6.1))') (sta(idx)%locareassouth(il),il=1,sta(idx)%nbrlocareas)
      write(30,*)   "LAT_SOUTH='-90.",trim(ADJUSTL(cdummy)),"'"
      write(30,*)   "ISEL_AREA='1'"
      write(cdummy,'(30('','',a9))') (sta(idx)%locareas(il),il=1,sta(idx)%nbrlocareas)
      write(30,*)   "AREANAMES='GLOBE",trim(ADJUSTL(cdummy)),"'"
      write(cdummy,'(30(1x,I2))') ((il+1),il=1,sta(idx)%nbrlocareas)
      write(30,*)   "LOC_AREA='",trim(ADJUSTL(cdummy)),"'"
      write(30,*)   "LOCAREAS='all_areas'"
    else
      write(30,*)   "NAREA=1"
      write(30,*)   "LON_WEST='0.'"
      write(30,*)   "LON_EAST='360.'"
      write(30,*)   "LAT_NORTH='90.'"
      write(30,*)   "LAT_SOUTH='-90.'"
      write(30,*)   "ISEL_AREA='1'"
    endif

    write(30,*)   ""
    write(30,*)   "#--------------------------------------------------------------------"
    write(30,*)   "#  surface types (namelist surface_type)"
    write(30,*)   "#  1=land, 2=sea, 3=sea-ice, 4=all"
    write(30,*)   "#--------------------------------------------------------------------"
    write(cdummy,*) sta(idx)%nbsurf
    write(30,*)   "NSURF=",trim(ADJUSTL(cdummy))
    write(cdummy,'(4(I4,1X))') (sta(idx)%surfs(il),il=1,sta(idx)%nbsurf)
    write(30,'('' ISEL_SURF='',3A)') "'",trim(ADJUSTL(cdummy)),"'"

    write(30,*)   ""
    write(30,*)   "#--------------------------------------------------------------------"
    write(30,*)   "#  usage flags (namelist sel_flag)"
    write(30,*)   "#--------------------------------------------------------------------"
    write(cdummy,*)  sta(idx)%nbflag
    write(30,*)   "NFLAGHIST=",trim(ADJUSTL(cdummy))

    write(cdummy,'(10(I4,1X))') (sta(idx)%flagsel(il),il=1,sta(idx)%nbflag)
    write(30,'('' ISEL_FLAGHIST='', 3A)') "'",trim(ADJUSTL(cdummy)),"'"

    write(30,*)   ""
    write(30,*)   "#--------------------------------------------------------------------"
    write(30,*)   "#  Define output for geo mean files"
    write(30,*)   "#--------------------------------------------------------------------"
    ik=1
    do iitm=1, sta(idx)%nbitm
      if (sta(idx)%itm(iitm)==8) then
          write(30,*)   "LGEO_OBS=true"
          write(30,*)   "LGEO_OBS_RMS=true"
      elseif (sta(idx)%itm(iitm)==56) then
          write(30,*)   "LGEO_OBS=true"
          write(30,*)   "LGEO_OBS_RMS=true"
      elseif (sta(idx)%itm(iitm)==9) then
          write(30,*)   "LGEO_FG_DEP=true"
          write(30,*)   "LGEO_FG_RMS=true"
      elseif (sta(idx)%itm(iitm)==35) then
          write(30,*)   "LGEO_FG_DEP=true"
          write(30,*)   "LGEO_FG_RMS=true"
      elseif (sta(idx)%itm(iitm)==10) then
          write(30,*)   "LGEO_AN_DEP=true"
          write(30,*)   "LGEO_AN_RMS=true"
      elseif (sta(idx)%itm(iitm)==32) then
          write(30,*)   "LGEO_AN_DEP=true"
          write(30,*)   "LGEO_AN_RMS=true"
      elseif (sta(idx)%itm(iitm)==18) then
          write(30,*)   "LGEO_BCOR=true"
          write(30,*)   "LGEO_BCOR_RMS=true"
      elseif (sta(idx)%itm(iitm)==51) then
          write(30,*)   "LGEO_ANSO=true"
          write(30,*)   "LGEO_ANSO_RMS=true"
      elseif (sta(idx)%itm(iitm)==52) then
          write(30,*)   "LGEO_FSO=true"
          write(30,*)   "LGEO_FSO_RMS=true"
      elseif (sta(idx)%itm(iitm)== 86) then
          write(30,*)   "LGEO_FAR=true"
      elseif (sta(idx)%itm(iitm)== 87) then
          write(30,*)   "LGEO_MISS=true"
      elseif (sta(idx)%itm(iitm)== 88) then
          write(30,*)   "LGEO_HITS=true"
      elseif (sta(idx)%itm(iitm)== 89) then
          write(30,*)   "LGEO_CORN=true"
      elseif ( sta(idx)%itm(iitm) .ge. 100 ) then
          write(citm, '(I3)') ik
          write(30,*)   "LGEO_USER["//trim(ADJUSTL(citm))//"]=true" 
          write(30,*)   "LGEO_USER_RMS["//trim(ADJUSTL(citm))//"]=true" 
          ik=ik+1
      endif
    enddo

    write(30,*)   "GEO_HOURS='all'"
    write(30,*)   "GEO_FIELDS='all_fields'"
    write(cdummy,*)  sta(idx)%nbflag
    write(30,*)   "NFLAGGEO=",trim(ADJUSTL(cdummy))

    write(cdummy,'(10(I4,1X))') (sta(idx)%flagsel(il),il=1,sta(idx)%nbflag)
    write(30,'('' ISEL_FLAGGEO='', 3A)') "'",trim(ADJUSTL(cdummy)),"'"

    write(30,*)   ""
    write(30,*)   "#--------------------------------------------------------------------"
    write(30,*)   "#  Define output for hovmoeller files"
    write(30,*)   "#--------------------------------------------------------------------"

    ik=1
    do iitm=1, sta(idx)%nbitm
      if (sta(idx)%itm(iitm)==8) then
          write(30,*)   "LHOV_OBS=true"
          write(30,*)   "LHOV_OBS_RMS=true"
      elseif (sta(idx)%itm(iitm)==56) then
          write(30,*)   "LHOV_OBS=true"
          write(30,*)   "LHOV_OBS_RMS=true"
      elseif (sta(idx)%itm(iitm)==9) then
          write(30,*)   "LHOV_FG_DEP=true"
          write(30,*)   "LHOV_FG_RMS=true"
      elseif (sta(idx)%itm(iitm)==35) then
          write(30,*)   "LHOV_FG_DEP=true"
          write(30,*)   "LHOV_FG_RMS=true"
      elseif (sta(idx)%itm(iitm)==10) then
          write(30,*)   "LHOV_AN_DEP=true"
          write(30,*)   "LHOV_AN_RMS=true"
      elseif (sta(idx)%itm(iitm)==32) then
          write(30,*)   "LHOV_AN_DEP=true"
          write(30,*)   "LHOV_AN_RMS=true"
      elseif (sta(idx)%itm(iitm)==18) then
          write(30,*)   "LHOV_BCOR=true"
          write(30,*)   "LHOV_BCOR_RMS=true"
      elseif (sta(idx)%itm(iitm)==51) then
          write(30,*)   "LHOV_ANSO=true"
          write(30,*)   "LHOV_ANSO_RMS=true"
      elseif (sta(idx)%itm(iitm)==52) then
          write(30,*)   "LHOV_FSO=true"
          write(30,*)   "LHOV_FSO_RMS=true"
      elseif (sta(idx)%itm(iitm)== 86) then
          write(30,*)   "LHOV_FAR=true"
      elseif (sta(idx)%itm(iitm)== 87) then
          write(30,*)   "LHOV_MISS=true"
      elseif (sta(idx)%itm(iitm)== 88) then
          write(30,*)   "LHOV_HITS=true"
      elseif (sta(idx)%itm(iitm)== 89) then
          write(30,*)   "LHOV_CORN=true"
      elseif ( sta(idx)%itm(iitm) .ge. 100 ) then
          write(citm, '(I3)') ik
          write(30,*)   "LHOV_USER["//trim(ADJUSTL(citm))//"]=true" 
          write(30,*)   "LHOV_USER_RMS["//trim(ADJUSTL(citm))//"]=true"
          ik=ik+1
      endif
    enddo

    write(30,*)   "HOV_FIELDS='all_fields'"
    write(cdummy,*)  sta(idx)%nbflag
    write(30,*)   "NFLAGHOV=",trim(ADJUSTL(cdummy))

    write(cdummy,'(10(I4,1X))') (sta(idx)%flagsel(il),il=1,sta(idx)%nbflag)
    write(30,'('' ISEL_FLAGHOV='', 3A)') "'",trim(ADJUSTL(cdummy)),"'"
    write(30,*)   "HOVMODE=lat_time"

    if (sta(idx)%scatwrite == 'y') then
      write(30,*)   ""
      write(30,*)   "#--------------------------------------------------------------------"
      write(30,*)   "#  Define output for scatter files"
      write(30,*)   "#--------------------------------------------------------------------"
      write(cdummy,*)  sta(idx)%nbscateritems
      write(30,*)   "NSCATITEMS=",trim(ADJUSTL(cdummy))
      write(cdummy,'(20(I4,1X))') (sta(idx)%scatitemx(il),il=1,sta(idx)%nbscateritems)
      write(30,'('' ISEL_SCATITEMS_X='', 3A)') "'",trim(ADJUSTL(cdummy)),"'"
      write(cdummy,'(20(I4,1X))') (sta(idx)%scatitemy(il),il=1,sta(idx)%nbscateritems)
      write(30,'('' ISEL_SCATITEMS_Y='', 3A)') "'",trim(ADJUSTL(cdummy)),"'"

      write(cdummy,*)  sta(idx)%nbflag
      write(30,*)   "NFLAGSCAT=",trim(ADJUSTL(cdummy))

      write(cdummy,'(10(I4,1X))') (sta(idx)%flagsel(il),il=1,sta(idx)%nbflag)
      write(30,'('' ISEL_FLAGSCAT='', 3A)') "'",trim(ADJUSTL(cdummy)),"'"

      write(cdummy,*)  sta(idx)%nbscatareas
      write(30,*)   "NSCATAREA=",trim(ADJUSTL(cdummy))
  
      write(cdummy,'(10(A,1X))') (sta(idx)%scatareas(il),il=1,sta(idx)%nbscatareas)
      write(30,'('' ISEL_SCATAREA='', 3A)') "'",trim(ADJUSTL(cdummy)),"'"
    endif

    write(30,*)   "AUTOSCALE=true"
    write(30,*)   ""
    write(30,*)   ""
    if (any(sta(idx)%itm(:)==51) .or. any(sta(idx)%itm(:)==52)) then 
      write(30,*)   "SMOOTH=true"
    else
      write(30,*)   "SMOOTH=false"
    endif

    write(30,*)   "# -----------------------------------------------------------------------"
    write(30,*)   "# User defined parameters"
    write(30,*)   "# -----------------------------------------------------------------------"
    ik=1
    do iitm=1, sta(idx)%nbitm
      if ( sta(idx)%itm(iitm) .ge. 100 ) then
       write(ciitm, '(I3)') statgribParams(sta(idx)%itm(iitm)) 
       write(citm, '(I3)') ik
       write(30,*)  "USER_ITEM["//trim(ADJUSTL(citm))//"]='"//trim(ciitm)//"'"
       write(30,*)  "USER_ITEM_ATT["//trim(ADJUSTL(citm))//"]='"//trim(cobit(sta(idx)%itm(iitm)))//"'"
       ik=ik+1
      endif
    enddo
    if (ik .ge. 2) write(30,*)  "NUSER_ITEMS="//trim(ADJUSTL(citm))

    write(30,*)   "# -----------------------------------------------------------------------"
    write(30,*)   "# User defined flags"
    write(30,*)   "# -----------------------------------------------------------------------"
    ik=1
    do iflag=1, sta(idx)%nbflag
      if ( sta(idx)%flagsel(iflag) .ge. 200 ) then
       if (ik==1) then
         open(unit=iunitflags,FILE="flags",form='formatted')
         ij=1
         do while (ij < 6)
           read(iunitflags,fmt=*,end=100) cuser_flags(ij), iuser_flags(ij), ckey
100        continue
           ij=ij+1
         enddo
         close(iunitflags)
       endif
       do ii=1, ij-1
         if ( iuser_flags(ii) == sta(idx)%flagsel(iflag) ) then
           write(ciitm, '(I3)') sta(idx)%flagsel(iflag)
           write(citm, '(I3)') ik
           write(30,*)  "USER_FLAG["//trim(ADJUSTL(citm))//"]='"//trim(ciitm)//"'"
           write(30,*)  "USER_FLAG_ATT["//trim(ADJUSTL(citm))//"]='"//trim(ADJUSTL(cuser_flags(ii)))//"'"
         endif
       enddo
       ik=ik+1
      endif
    enddo
    if (ik .ge. 2) write(30,*)  "NUSER_FLAGS="//trim(ADJUSTL(citm))

    if (any(ityp==(/206,140,141,142,143,144,145,101,102,106,35,36,37,250/))) then
      write(30,*)  "LGRIDSHADING=true"
    elseif ( sta(idx)%nbbin2 .ne. 0 .and. sta(idx)%coorditem2 == ifov_item ) then
      write(30,*)  "LGRIDSHADING=true"
    endif

    if (lgrib_chan_split) then
      write(30,*)  "LGRIB_CHAN_SPLIT=true"
    else
      write(30,*)  "LGRIB_CHAN_SPLIT=false"
    endif

    close(30)
    if (allocated(pres_top)) deallocate(pres_top,pres_bot)
    if (allocated(levels)) deallocate(levels)
end 
