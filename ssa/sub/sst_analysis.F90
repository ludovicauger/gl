SUBROUTINE sst_analysis

#include "tsmbkind.h"

USE YOMARRAYS, ONLY : FG_CI, FG_SST, TSURF,SST_NMC,SICE,LSMASK,SST_CLIMATE,&
 & ALAT,RLATLON,OROGRAPHY,LAKEMASK,LANAL_NMC,RINCR
USE COMRES   , ONLY : NDGL,  NLOEN    ,NLAT_PTR
use yomsst   , only : tmpice,tmpeps,lsstnmc,rsmissing,rcimin
use comphy   , only : rlapse,r_RKELVN
use yomiod, only : nout
implicit none
INTEGER_M i_grid_curlat,i,jlat,jlon,istats(8)
REAL_B zlat,zlon,zclimtemp

! === END OF INTERFACE BLOCK ===

INTERFACE
#include "statsr.h"
#include "polar_mirror.h"
#include "lon_wraps.h"
END INTERFACE

write(nout,*) 'START OF SST "ANALYSIS"'

!  Set "bitmap"
where (lsmask(:)) 
  tsurf(:) = rsmissing
endwhere

istats(:) = 0
latitudes:do jlat=1,NDGL
  zlat = ALAT(JLAT)
  i_grid_curlat = NLAT_PTR(JLAT)
  longitudes:do jlon=1,nloen(jlat)
    i = i_grid_curlat + JLON
    zlon = RLATLON(2,i)
    notland:if ( .not. LSMASK(i) ) then
      istats(1) = istats(1)+1
      lake_mask:if ( LAKEMASK(i) .and. .not. LANAL_NMC(i) ) then
        istats(2) = istats(2)+1
        zclimtemp = SST_CLIMATE(i)-rlapse*orography(i)
        if (SICE(i) > rcimin) then
          if(FG_CI(i) <= rcimin) then
            TSURF(i) = r_RKELVN     !   new  ice
            istats(3) = istats(3)+1
          else
            TSURF(i) = r_RKELVN     !   old  ice
            istats(4) = istats(4)+1
          endif
        else
          TSURF(i) = zclimtemp
          if(FG_CI(i) > rcimin) istats(5) = istats(5)+1
        endif
      else
        !Sea+analyzed lakes
        ice_mask:if (sice(i) > rcimin) then
          if(FG_CI(i) <= rcimin) then
            TSURF(i) = tmpice     !   new sea ice
            istats(6) = istats(6)+1
          else
            TSURF(i) = tmpice     !   old sea ice
            istats(7) = istats(7)+1
          endif
        else
          if (lsstnmc) then
            TSURF(i)=SST_NMC(i)-rlapse*orography(i)
          else
            TSURF(i)=FG_SST(i)
          endif
          if(FG_CI(i) > rcimin) istats(8) = istats(8)+1
        endif ice_mask
      endif lake_mask
    endif notland
  enddo longitudes
enddo latitudes

call POLAR_MIRROR(TSURF)
call LON_WRAPS(TSURF, 1)


write(nout,'(2(a,i8))') 'Number of non-land points ',istats(1),&
 & ' of which lake points ',istats(2)
write(nout,'(a)') 'Stats for lakes'
write(nout,'(3(a,i8))') 'New ice points ',istats(3),' Old ice points ',&
 & istats(4),' melted points ',istats(5)
write(nout,'(a)') 'Stats for sea'
write(nout,'(3(a,i8))') 'New ice points ',istats(6),' Old ice points ',&
 & istats(7),' melted points ',istats(8)

RINCR(:) = TSURF(:)-FG_SST(:)

CALL STATSR('SST INCREMENT',RINCR)
where(lakemask(:) .and. .not.LANAL_NMC(:))
  RINCR(:) = TSURF(:)-FG_SST(:)
elsewhere
  RINCR(:) = _ZERO_
endwhere
CALL STATSR('SST INCREMENT(LAKES)',RINCR)
CALL STATSR('ANALYZED SST',TSURF)

write(nout,*) 'END OF SST "ANALYSIS"'

return
end
