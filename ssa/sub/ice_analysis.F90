SUBROUTINE ice_analysis

#include "tsmbkind.h"

USE COMRES   , ONLY : NDGL     ,NLOEN    ,NLAT_PTR
USE YOMSSA   , ONLY : NMAXSCAN
USE YOMARRAYS, ONLY : INDEXV    ,RINCR    ,ALAT,SST_NMC,&
            &TOTALINCR,SAVEINC,SICE,SICE_CLIMATE,FG_CI,FG_SST,LSMASK,&
            &LANAL_NMC,LAKEMASK,SST_CLIMATE,OROGRAPHY,SICE_NMC
USE YOMFIELDS, ONLY : NLEN_ONE_SUPERFIELD
use yomssmi_ice   ,only : nssmiobs,ssmiobs,jpslat,jpslon,jpsobs,jpsdep,jpsfg
use yomiod, only : nout, nstderr
use yomsst   , only : tmpcon,lssmidata,tmpice,rsmice,lsstnmc,lfgcheck1,&
                     &rsmissing,rcimin,licenmc
use comphy   , only : rlapse
implicit none
! === END OF INTERFACE BLOCK ===

INTERFACE
#include "statsr.h"
#include "polar_mirror.h"
#include "lon_wraps.h"
#include "alloc_mem.h"
#include "fg2obs.h"
END INTERFACE
REAL_B, parameter :: zeps = 0.001_JPRB

character clscan*1, clname*4
INTEGER_M jscan,ilandsea,irejected,jlat,jlon,i_grid_curlat,i_grid_ptr
INTEGER_M imaxscan
INTEGER_M inotlandpts,iptsi_anal,iptsi_fg,iptsi_clim,ipt_newice,ipt_melt
logical LL_ignore_lsmask
REAL_B zscan_rad_ice(nmaxscan)
REAL_B zlat,zpice_anal,zpice_fg,zpice_clim,zfgchlim_new,zfgchlim_melt,&
 & zp_newice,zp_melt,zclimtemp,zminice
!------------------------------------------------------------------------------

!       1.  Input of SSMI data
!           -------------------

if (lssmidata) then
  call getsatbuff
endif

!------------------------------------------------------------------------------

!       2.  Cressman analysis
!           -------------------
write(nout,*) ' Start of ICE analysis'
if(lssmidata .and. licenmc) then
  write(nstderr,*)'lssmidata and licenmc both true, not allowed'
  call endrun
endif

call ALLOC_MEM('SAVEINC') ! Amount of space allocated depends on nmaxscan value
TOTALINCR(:) = 0
ll_ignore_lsmask = .false.

!zscan_rad_ice(1) = 80000.
zscan_rad_ice(1) = 120000._JPRB
zminice=20._JPRB
do jlat=1,NDGL
  ZLAT = ALAT(JLAT)
  i_grid_curlat = NLAT_PTR(JLAT)
  do jlon=1,nloen(jlat)
    i_grid_ptr = i_grid_curlat + JLON
    if (FG_CI(i_grid_ptr) /= rsmissing) then
      SICE(i_grid_ptr)=100._JPRB*FG_CI(i_grid_ptr)
      ! Set first guess to just under ice-limit to avoid holes in the ice
      SICE(i_grid_ptr)= max(SICE(i_grid_ptr),zminice-_ONE_)
    else
      SICE(i_grid_ptr)=_ZERO_
    endif
  enddo
enddo
call POLAR_MIRROR(SICE)
call LON_WRAPS(SICE, 1)

clname='ICE'

if (lssmidata) then
  imaxscan = 1

  do jscan=1,imaxscan

    write(clscan,'(i1)') jscan

!--   Statistics about first guess field at scan no. <jscan>

    CALL STATSR(clname//' FIRST GUESS of SCAN#'//clscan, SICE)


!--   Initialize
    RINCR(:) = 0
    INDEXV(:) = 0
    ilandsea=2
    call fg2obs(irejected,ilandsea,jpsdep,jpslat,jpslon,jpsobs,jpsfg,&
     & .false.,.false.,ssmiobs,nssmiobs,SICE)
    call ice_cressman(zscan_rad_ice(jscan),nssmiobs,ll_ignore_lsmask)
    WHERE (INDEXV(:) == 1)
      SICE(:) = SICE(:) + RINCR(:)
    END WHERE
    call POLAR_MIRROR(SICE)
    call LON_WRAPS(SICE, 1)
    CALL STATSR(clname//' INCREMENT of SCAN#'//clscan, RINCR, zeps)
    !--   Save increment RINCR for diagnostic plotting & summary print purposes
    SAVEINC(:,jscan) = RINCR(:)
    !--   If last scan, save total increment
    !     Note, that the R/H-side of TOTALINCR(:) contains 
    !     (input) backround field; i.e. SICE(:) before scans
    if (jscan == nmaxscan) then
      TOTALINCR(:) = SICE(:) - TOTALINCR(:)
    endif
  enddo
elseif(licenmc) then
  do jlat=1,NDGL
    ZLAT = ALAT(JLAT)
    i_grid_curlat = NLAT_PTR(JLAT)
    do jlon=1,nloen(jlat)
      i_grid_ptr = i_grid_curlat + JLON
      if (SICE_NMC(i_grid_ptr) /= rsmissing) then
        SICE(i_grid_ptr)=100._JPRB*SICE_NMC(i_grid_ptr)
      else
        SICE(i_grid_ptr)=_ZERO_
      endif
    enddo
  enddo
  call POLAR_MIRROR(SICE)
  call LON_WRAPS(SICE, 1)
endif  
CALL STATSR(clname//' ANALYZED FIELD', SICE)

!------------------------------------------------------------------------------

!       3.  Corrections
!           -----------


SICE(:) = SICE(:)/100. !convert from percent to icefraction
SICE_CLIMATE(:) = SICE_CLIMATE(:)/100. !convert from percent to icefraction
ZMINICE = ZMINICE/100.

inotlandpts = 0
iptsi_anal = 0
iptsi_fg = 0
iptsi_clim = 0
ipt_newice = 0
ipt_melt = 0

do jlat=1,NDGL
  ZLAT = ALAT(JLAT)
  i_grid_curlat = NLAT_PTR(JLAT)
  do jlon=1,nloen(jlat)
    i_grid_ptr = i_grid_curlat + JLON
    notland:if(.not.lsmask(i_grid_ptr)) then
      lake_mask:if ( LAKEMASK(i_grid_ptr) .and. .not. LANAL_NMC(i_grid_ptr) ) then
        zclimtemp = SST_CLIMATE(i_grid_ptr)-rlapse*orography(i_grid_ptr)
        if (zclimtemp < tmpice) then
          SICE(i_grid_ptr)=_ONE_
        else
          SICE(i_grid_ptr)=_ZERO_
        endif
      else
! Set small icefraction to 0
        if(SICE(i_grid_ptr)<ZMINICE) SICE(i_grid_ptr) = _ZERO_
! Limit to 1.0
        SICE(i_grid_ptr)=min(SICE(i_grid_ptr),_ONE_)
! Check against temperature (of NMC analysis where available)
        if(lsstnmc .and. LANAL_NMC(i_grid_ptr)) then
          if(SST_NMC(i_grid_ptr)>=tmpcon) SICE(i_grid_ptr) = _ZERO_
        else
          if(FG_SST(i_grid_ptr)>=tmpcon) SICE(i_grid_ptr) = _ZERO_
        endif
! force North pole to ice (N of 82.5N)
        if(zlat > 82.5 ) SICE(i_grid_ptr)=1.
      endif lake_mask
! force an interval ]rcimin-zeps,rcimin+zeps[ where there are no values
      if (SICE(i_grid_ptr) <= rcimin) &
       &SICE(i_grid_ptr)=min(SICE(i_grid_ptr),rcimin-zeps)
      if (SICE(i_grid_ptr) > rcimin) &
       &SICE(i_grid_ptr)=max(SICE(i_grid_ptr),rcimin+zeps)
! Statistics gathering
      inotlandpts = inotlandpts+1
      if(SICE(i_grid_ptr) > rsmice) iptsi_anal=iptsi_anal+1
      if(SICE(i_grid_ptr) > rsmice .and.&
       & FG_CI(i_grid_ptr) <= rsmice) ipt_newice = ipt_newice+1
      if(SICE(i_grid_ptr) <= rsmice .and.&
       & FG_CI(i_grid_ptr) > rsmice) ipt_melt = ipt_melt+1
      if(FG_CI(i_grid_ptr) > rsmice) iptsi_fg=iptsi_fg+1
      if(SICE_CLIMATE(i_grid_ptr) > rsmice) iptsi_clim=iptsi_clim+1
    endif notland
  enddo
enddo

call POLAR_MIRROR(SICE)
call LON_WRAPS(SICE, 1)

CALL STATSR(clname//' CORRECTED FIELD', SICE)
RINCR(:) = SICE(:)-SICE_CLIMATE(:)
CALL STATSR(clname//' DIFFERENCE FROM ICE CLIMATE', RINCR)

zpice_anal = (100.*iptsi_anal)/real(inotlandpts,JPRB)
zpice_fg   = (100.*iptsi_fg  )/real(inotlandpts,JPRB)
zpice_clim = (100.*iptsi_clim)/real(inotlandpts,JPRB)
zp_newice = (100.*ipt_newice)/real(inotlandpts,JPRB)
zp_melt = (100.*ipt_melt)/real(inotlandpts,JPRB)

zfgchlim_new = 0.2_JPRB
zfgchlim_melt = 0.2_JPRB

write(nout,*)'Percentage of sea covered in ice (analysis) ',zpice_anal
write(nout,*)'Percentage of sea covered in ice (f.guess ) ',zpice_fg
write(nout,*)'Percentage of sea covered in ice (climate ) ',zpice_clim
write(nout,*)'Percentage of new ice ',zp_newice
write(nout,*)'Percentage of ice melted',zp_melt
write(nout,*)'First guess check limit(new ice)',zfgchlim_new
write(nout,*)'First guess check limit(melting)',zfgchlim_melt

! Global first guess check

if (lfgcheck1) then
  if(zp_newice > zfgchlim_new .or. zp_melt > zfgchlim_melt) then
    write(nstderr,*)'ERROR ERROR ERROR ERROR ERROR ERROR'
    write(nstderr,*)'ICE ANALYSYS FAILED FIRST GUESS CHECK'
    write(nstderr,*)'LIKELY PROBLEM WITH SSMI ICE DATA'
    write(nstderr,*)'Percentage of sea covered in ice (analysis) ',zpice_anal
    write(nstderr,*)'Percentage of sea covered in ice (f.guess ) ',zpice_fg
    write(nstderr,*)'Percentage of sea covered in ice (climate ) ',zpice_clim
    write(nstderr,*)'Percentage of new ice ',zp_newice
    write(nstderr,*)'Percentage of ice melted',zp_melt
    write(nstderr,*)'First guess check limit(new ice)',zfgchlim_new
    write(nstderr,*)'First guess check limit(melting)',zfgchlim_melt
    write(nstderr,*)'TO BYPASS PROBLEM FOR THIS CYCLE EITHER'
    write(nstderr,*)'RERUN JOB WITH  lfgcheck=".false." if you trust SSMI,or'
    write(nstderr,*)'RERUN JOB WITH  lssmidata=".false." '
    write(nstderr,*)'NOW ABORTING FROM ROUTINE ICE_ANALYSIS'
    write(nstderr,*)'ERROR ERROR ERROR ERROR ERROR ERROR'
    call endrun
  endif
endif

!  Set "bitmap"

where (lsmask(:)) SICE(:)=rsmissing

write(nout,*) ' End of ICE analysis'

return
end
