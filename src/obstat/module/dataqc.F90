! Module for QC and data selection for non standard criteria
! This module should contain the code allowing the computation 
! of non standard data selection criteria envolving more than one channel/level
! For data selection criteria envolving only one channel, the external definition 
! using flag.txt file should be used.
! Before writing the code, ensure that the flag is not already available from the ODB
!------------------------------------------------------------------------------------
! Initial : 200909  Mohamed DAHOUI
!           201111  D. PUECH : Improved ATOVS cloud detection

module  dataqc

use globvar
use obsdata
use statsoft
use bufrcodes
use general

implicit none 

contains

subroutine dataqc_hirs(jd,nbchan,iobs_qi)

! Cloud detection for HIRS
! based on the IFS code

integer, intent(in) :: jd, nbchan
integer, intent(inout) :: iobs_qi(:,:)

integer :: ich    ,&
   kchc           ,& ! level index for: cloud begins in this channel
   kchl(nbchan)      ! array of hirs cloud flags

real :: zlat, zlon, zlat1, zlon1

real         ::   &
    pbt_fg(nbchan)  ,& ! bias corrected FG departures
    pbt_cd(nbchan)  ,& !
    zzsig(nbchan)   ,& !
    zsig(nbchan)    ,& !
    zsigLIM

real         ::   &
    zsigX(15)= (/   1.39,  0.25,  0.26,  0.26,  0.29,  0.38,       &
              0.50,  0.84, 1.13,   0.79,   1.18,   1.52 , 0.60,   0.33,   0.34 /)


logical :: lfov

! verify that all channels belong to the same FOV
zlat=rfbk(jd,irlat)
zlon=rfbk(jd,irlon)
lfov=.true.
if ( nbchan .lt. 15 ) then
  call abor1('error in dataqc_hirs:Less than 15 channels in HIRS data, some error...')
endif
if ( nbchan .gt. 1 ) then
  loopposcheck: do ich=0, nbchan-1
    zlat1=rfbk(jd+ich,irlat)
    zlon1=rfbk(jd+ich,irlon)
    if ( zlat1 .ne. zlat .or. zlon1 .ne. zlon ) then
       lfov=.false.
       cycle loopposcheck
    endif
  enddo loopposcheck
endif

if (.not.lfov) then
  iobs_qi(:,:)=0   !this fov will not be considered in the data selection
  if(iverb > 0) write(*,*)  "hirs jd=",jd,"fov not in selection"  
else
!-------------------------------------------------------------------------------
! 1. Cloud detection (routine ifs : hirs_cloud.F90)
!-------------------------------------------------------------------------------
! get bias corrected departures
  do ich=1, nbchan
    pbt_fg(ich) = rfbk(jd+ich,ifgdp)
  enddo

! set up used limits and scaling factors
  zsigLIM=3
  zsig=2.
  do ich=1,15
    zsig(ich) = zsigLIM*zsigX(ich)
  enddo

  zzsig=-zsig

  do ich=1,15
     if (ich > 1 .and. ich <= 15) &
       pbt_cd(ich)=pbt_fg(ich)/(zsig(ich)/zsigLIM)-pbt_fg(ich-1)/(zsig(ich-1)/zsigLIM)
  enddo

! determine cloud channel clear

  kchl = 0
  kchc = 3

  if(pbt_fg(2) > zzsig(2)    .and. pbt_fg(2) < zsig(2) .and. &
     pbt_cd(3) > -1.5       .and. pbt_cd(3) < 1.5    .and. &
     pbt_fg(3) > zzsig(3)    .and. pbt_fg(3) < zsig(3)  ) kchc = 4

  if(pbt_fg(2) > zzsig(2) .and. pbt_fg(2) < zsig(2) .and. &
     pbt_fg(3) > zzsig(3) .and. pbt_fg(3) < zsig(3) .and. &
     pbt_cd(4) > -1.5    .and. pbt_cd(4) < 1.5    .and. &
     pbt_fg(4) > zzsig(4) .and. pbt_fg(4) < zsig(4)  ) kchc  = 5

  if(pbt_fg(3) > zzsig(3) .and. pbt_fg(3) < zsig(3) .and. &
     pbt_fg(4) > zzsig(4) .and. pbt_fg(4) < zsig(4) .and. &
     pbt_cd(5) > -1.5    .and. pbt_cd(5) < 1.5    .and. &
     pbt_fg(5) > zzsig(5) .and. pbt_fg(5) < zsig(5)  ) kchc  = 6

  if(pbt_fg(4) > zzsig(4) .and. pbt_fg(4) < zsig(4) .and. &
     pbt_fg(5) > zzsig(5) .and. pbt_fg(5) < zsig(5) .and. &
     pbt_cd(6) > -1.5    .and. pbt_cd(6) < 1.5    .and. &
     pbt_fg(6) > zzsig(6) .and. pbt_fg(6) < zsig(6)  ) kchc  = 7

  if(pbt_fg(5) > zzsig(5) .and. pbt_fg(5) < zsig(5) .and. &
     pbt_fg(6) > zzsig(6) .and. pbt_fg(6) < zsig(6) .and. &
     pbt_cd(7) > -1.5    .and. pbt_cd(7) < 1.5    .and. &
     pbt_fg(7) > zzsig(7) .and. pbt_fg(7) < zsig(7)  ) kchc  = 8

  if(pbt_fg(6) > zzsig(6) .and. pbt_fg(6) < zsig(6) .and. &
     pbt_fg(7) > zzsig(7) .and. pbt_fg(7) < zsig(7) .and. &
     pbt_cd(8) > -1.5    .and. pbt_cd(8) < 1.5    .and. &
     pbt_fg(8) > zzsig(8) .and. pbt_fg(8) < zsig(8)  ) kchc  = 9


  do ich=1,8
    if( ich >= kchc ) kchl(ich)=1
  enddo

! cloud settings for non 15 micron channels other than surface channel
  kchl( 9)=kchl(8)
  kchl(10)=kchl(8)
  kchl(11)=kchl(7)
  kchl(12)=kchl(5)
  kchl(13)=kchl(8)
  kchl(14)=kchl(7)
  kchl(15)=kchl(6)

!-------------------------------------------------------------------------------
! 2. Set cloud detection flags
!-------------------------------------------------------------------------------

  kchl(16)=kchl(4)
  kchl(17)=0
  kchl(18)=kchl(8)
  kchl(19)=kchl(8)

  do ich=1, nbchan
    if ( kchl(ich) == 0 ) then
     iobs_qi(ich,1)=1
    endif
  enddo
endif
end subroutine dataqc_hirs

subroutine dataqc_amsu(jd,sensor,iobs_qi)  

! Cloud detection for AMSU-A, AMSU-B and MHS

integer, intent(in) :: jd, sensor
integer, intent(inout) :: iobs_qi(:,:)

integer :: ich    ,&
   kch_window
integer :: ipre, ichsel, ichma  

real :: zlat, zlon, zlat1, zlon1

real         ::   &
    pbt_fg  ,& ! bias corrected FG departures
    zlimit

logical :: lfov

! verify that all channels belong to the same FOV
zlat=rfbk(jd,irlat)
zlon=rfbk(jd,irlon)
if ( sensor .eq. 3) then
  kch_window=3
  zlimit=3.
elseif (sensor .eq. 4 .or. sensor .eq. 15) then
  kch_window=2
  zlimit=5.
elseif (sensor .eq. 40) then
  kch_window=1
  zlimit=2.2
elseif (sensor .eq. 41) then
  kch_window=1
  zlimit=5.
endif
lfov=.true.
  ich=0  
  ichsel=-1  
  loopposcheck: do 
    zlat1=rfbk(jd+ich,irlat)
    zlon1=rfbk(jd+ich,irlon)
    ipre=int(rfbk(jd+ich,idpre))  
    if ( zlat1 .ne. zlat .or. zlon1 .ne. zlon ) then   ! changement d'obs 
     if (ichsel == -1) lfov=.false. 
     ichma=ich-1  
     exit loopposcheck  
    endif
    if (ipre == kch_window) ichsel=ich  
    ich=ich+1  
    if (jd+ich >= ubound(rfbk,1))  exit loopposcheck  
  enddo loopposcheck

if (.not.lfov) then
  iobs_qi(:,:)=0   !this fov will not be considered in the data selection
  if (iverb > 0) write(*,*)  "amsua jd=",jd,"canal 3 not in selection" ; call flush(6)
else
!-------------------------------------------------------------------------------
! 1. Cloud detection (simple cloud check based on a window channel FG departure)
!-------------------------------------------------------------------------------
! get bias corrected departures
  pbt_fg = rfbk(jd+ichsel,ifgdp)

  if (abs(pbt_fg) .lt. zlimit) then
    iobs_qi(:,1)=1  ! clair pour tous
  else
    if (sensor .eq. 3) then
      do ich= 0, ichma 
        ipre=int(rfbk(jd+ich,idpre))  
        if ((ipre >= 9).and.(ipre <=14)) iobs_qi(ich,1)=1  
      enddo
    endif
  endif
endif

end subroutine dataqc_amsu

subroutine dataqc_csr(sensor,jd,nbchan,iobs_qi)

! Cloud detection for geostationnary CSR data

integer, intent(in) :: sensor, jd, nbchan
integer, intent(inout) :: iobs_qi(:,:)

integer :: ich
real :: zlat, zlon, zlat1, zlon1

logical :: lfov


! verify that all channels belong to the same FOV
zlat=rfbk(jd,irlat)
zlon=rfbk(jd,irlon)
lfov=.true.
if ( nbchan .gt. 1 ) then
  loopposcheck: do ich=0, nbchan-1
    zlat1=rfbk(jd+ich,irlat)
    zlon1=rfbk(jd+ich,irlon)
    if ( zlat1 .ne. zlat .or. zlon1 .ne. zlon ) then
       lfov=.false.
       cycle loopposcheck
    endif
  enddo loopposcheck
endif

if (.not.lfov) then
    iobs_qi(:,:)=0   !this fov will not be considered in the data selection
    WRITE(*,*)  "this fov will not be considered in the data selection"
else
    select case (sensor) 
    case (253,254,255,256,257)  !GOES
  ! check on channel two (WV), since all have same %clear
  ! (other channels may be not all present)
     if ( int(rfbk(jd+1,idpre)) .eq. 2 ) then
        if ( rfbk(jd+1,ifbkloc(ipclear_item)) >= 40. ) then
          do ich=1, nbchan
             iobs_qi(ich,1)=1
          enddo
        endif
        if ( rfbk(jd+1,ifbkloc(ipclear_item)) >= 70. ) then
          do ich=1, nbchan
             iobs_qi(ich,2)=1
          enddo
        endif
        if ( rfbk(jd+1,ifbkloc(ipclear_item)) >= 100. ) then
          do ich=1, nbchan
             iobs_qi(ich,3)=1
          enddo
        endif
     else
        write (*,*) "channels numbers unconsistencies" 
     endif
    case(171,172)  ! MTSAT
  ! check on channel two (WV), since all have same %clear
  ! (other channels may be not all present)
     if ( int(rfbk(jd+2,idpre)) .eq. 3 ) then
        if ( rfbk(jd+2,ifbkloc(ipclear_item)) >= 40. ) then
          do ich=1, nbchan
             iobs_qi(ich,1)=1
          enddo
        endif
        if ( rfbk(jd+2,ifbkloc(ipclear_item)) >= 70. ) then
          do ich=1, nbchan
             iobs_qi(ich,2)=1
          enddo
        endif
        if ( rfbk(jd+2,ifbkloc(ipclear_item)) >= 100. ) then
          do ich=1, nbchan
             iobs_qi(ich,3)=1
          enddo
        endif
     else
        write (*,*) "channels numbers unconsistencies"
     endif
    case(50,51,52,53,54)  !MET-7
      ! WV channel
      if ( int(rfbk(jd,idpre)) .eq. 1 ) then
        if ( rfbk(jd,ifbkloc(ipclear_item)) < 70. ) then
           iobs_qi(1,1)=1
        endif
        if ( rfbk(jd,ifbkloc(ipclear_item)) >= 70. ) then
           iobs_qi(1,2)=1
        endif
        if ( rfbk(jd,ifbkloc(ipclear_item)) >= 100. ) then
           iobs_qi(1,3)=1
        endif
      endif
      if ( int(rfbk(jd+1,idpre)) .eq. 2 ) then
       ! IR channel
        if ( rfbk(jd+1,ifbkloc(ipclear_item)) < 80. ) then
           iobs_qi(2,1)=1
        endif
        if ( rfbk(jd,ifbkloc(ipclear_item)) >= 80. ) then
           iobs_qi(2,2)=1
        endif
        if ( rfbk(jd,ifbkloc(ipclear_item)) >= 100. ) then
           iobs_qi(2,3)=1
        endif
      endif
    case(55,56)   ! MSG
      ! WV channels
      do ich=2, 3
       if ( int(rfbk(jd+ich-1,idpre)) .eq. ich ) then
         if ( rfbk(jd+ich-1,ifbkloc(ipclear_item)) < 70. ) then
           iobs_qi(ich,1)=1
         endif
         if ( rfbk(jd+ich-1,ifbkloc(ipclear_item)) >= 70. ) then
           iobs_qi(ich,2)=1
         endif
         if ( rfbk(jd+ich-1,ifbkloc(ipclear_item)) >= 100. ) then
           iobs_qi(ich,3)=1
         endif
       endif
      enddo
      ! IR channel
      if ( int(rfbk(jd,idpre)) .eq. 1 ) then
         if ( rfbk(jd+ich-1,ifbkloc(ipclear_item)) < 80. ) then
           iobs_qi(1,1)=1
         endif
         if ( rfbk(jd+ich-1,ifbkloc(ipclear_item)) >= 80. ) then
           iobs_qi(1,2)=1
         endif
         if ( rfbk(jd+ich-1,ifbkloc(ipclear_item)) >= 100. ) then
           iobs_qi(1,3)=1
         endif
      endif
      do ich=4, 8
       if ( int(rfbk(jd+ich-1,idpre)) .eq. ich ) then
         if ( rfbk(jd+ich-1,ifbkloc(ipclear_item)) < 80. ) then
           iobs_qi(ich,1)=1
         endif
         if ( rfbk(jd+ich-1,ifbkloc(ipclear_item)) >= 80. ) then
           iobs_qi(ich,2)=1
         endif
         if ( rfbk(jd+ich-1,ifbkloc(ipclear_item)) >= 100. ) then
           iobs_qi(ich,3)=1
         endif
       endif
      enddo
    end select
endif

end subroutine dataqc_csr

subroutine dataqc_amv(sensor,jd,iobs_qi)

integer, intent(in) :: sensor, jd
integer, intent(inout) :: iobs_qi(:)

   if ( rfbk(jd,ifbkloc(iqi1_item)) <= 20. ) then
      iobs_qi(1)=1
   endif
   if ( rfbk(jd,ifbkloc(iqi1_item)) >= 20. ) then
      iobs_qi(2)=1
   endif
   if ( rfbk(jd,ifbkloc(iqi1_item)) >= 65. ) then
      iobs_qi(3)=1
   endif
   if ( rfbk(jd,ifbkloc(iqi1_item)) >= 80. ) then
      iobs_qi(4)=1
   endif
   if ( rfbk(jd,ifbkloc(iqi1_item)) >= 90. ) then
      iobs_qi(5)=1
   endif
end subroutine dataqc_amv

subroutine dataqc_mwimg(sensor,jd,lundef,lactive,lpassive,lrejected,lbklisted,iobs_qi)

! Flags associated to Microwave imager data

integer, intent(in) :: sensor, jd
logical, intent(in) :: lundef,lactive,lpassive,lrejected,lbklisted
integer, intent(inout) :: iobs_qi(:)
integer :: icld_fg, icld_obs,icldflg
logical :: lcld, lused

!     Usage status
      lused=.false. 
      if (.not.lundef .and. .not.lpassive .and. (lactive.and..not.lrejected)) lused=.true.

      icldflg=mfbk(jd,itbcloud)
!     Obs cloud status
      lcld=btest(icldflg,0)
      icld_obs=0
      if (lcld) icld_obs=1

!     FG cloud status
      lcld=btest(icldflg,1)
      icld_fg=0
      if (lcld) icld_fg=1

      if ( icld_fg == 0 .and. icld_obs == 0 ) then
        iobs_qi(1)=1
      else
        iobs_qi(4)=1
      endif

!     Cloud status for used data
      if (lused) then
        if ( icld_fg == 0 .and. icld_obs == 0 ) then
          iobs_qi(2)=1
        elseif (icld_fg == 0 .and. icld_obs == 1) then
          iobs_qi(5)=1
        elseif (icld_fg == 1 .and. icld_obs == 0 ) then
          iobs_qi(6)=1
        else
          iobs_qi(3)=1
        endif
      endif
end subroutine dataqc_mwimg

subroutine dataqc_o3(jd,nbchan,iobs_qi)
! Flags associated to ozone

integer, intent(in) :: jd, nbchan
integer, intent(inout) :: iobs_qi(:,:)

integer :: ich
real :: zlat, zlon, zlat1, zlon1

logical :: lfov


! verify that all channels belong to the same FOV
lfov=.true.

if (.not.lfov) then
  iobs_qi(:,:)=0   !this fov will not be considered in the data selection
  WRITE(*,*)  "this fov will not be considered in the data selection"
else
  if ( rfbk(jd,isoe) /= rindef) then
    if (rfbk(jd,isoe) > 0.) then 
       iobs_qi(:,1)=1  ! only day time reo3 data
    endif
    if (rfbk(jd,isoe) <= 0.) then
       iobs_qi(:,2)=1 ! only night time reo3 data
    endif
    if ( rfbk(jd,isoe) < 10. ) then
       iobs_qi(:,3)=1   
    endif
  endif
  if (rfbk(jd,ireo3qc) == 0.) iobs_qi(:,4)=1    ! good reo3 data
endif

end subroutine dataqc_o3

end module dataqc
