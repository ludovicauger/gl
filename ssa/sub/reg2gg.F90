subroutine reg2gg(pregin,klon,klat,plat1,plon1,pdlat,pdlon,&
 & pggout,kpts,kgl,kloen,pgl)

#include "tsmbkind.h"

! Interpolation of scalar field from regular lat-lon grid to gaussian grid

! Arguments:
! pregin - input field on regular grid
! klon   - number of points along a parallel for input field
! klat   - number of points along a meridian for input field
! plat1  - Latitude of first grid point [degrees]
! plon1  - Longitude of first grid point [degrees]
! pdlat  - (North-South) increment [degrees]
! pdlon  - (East-West) increment [degrees]
! pggout - output field on gaussian grid
! kpts   - number of points on gaussian grid
! kgl    - number of gaussian latitudes
! kloen  - number of points for each gaussian latitude
! pgl    - gaussian latitudes [ degrees]

implicit none
INTEGER_M,intent(in) :: klon,klat,kpts,kgl
REAL_B,intent(in):: pregin(klon,klat)
REAL_B,intent(in):: plat1,plon1,pdlat,pdlon
REAL_B,intent(out):: pggout(kpts)
REAL_B,intent(in) :: pgl(kgl)
INTEGER_M,intent(in) :: kloen(kgl)

REAL_B zregext(0:klon+1,0:klat+1)
INTEGER_M iptlat(kpts),iptlon(kpts)
INTEGER_M jj,jgl,jl,jlat,ix,iy,iptlatx
REAL_B zdx,zdy,zpi,zrlat(0:klat+1),zdgglon,zpole,zrlon(0:klon),zeps

zpole = 90.0_JPRB
zeps = tiny(zeps)
do jlat=1,klat
  zrlat(jlat) = plat1-(jlat-1)*pdlat
enddo
zrlat(0) = zpole+(zpole-zrlat(1)) 
zrlat(klat+1) = -zpole-(zpole+zrlat(klat))

do jl=1,klon
  zrlon(jl) = plon1+(jl-1)*pdlon
enddo
zrlon(0) = zrlon(klon)-360.0_JPRB

zregext(1:klon,1:klat) = pregin(:,:)

! Polar and meridinal extensions

zregext(1:klon/2,0)           = zregext(klon/2+1:klon,1)
zregext(klon/2+1:klon,0)      = zregext(1:klon/2,1)
zregext(1:klon/2,klat+1)      = zregext(klon/2+1:klon,klat)
zregext(klon/2+1:klon,klat+1) = zregext(1:klon/2,klat)

zregext(0,:)      = zregext(klon,:)
zregext(klon+1,:) = zregext(1,:)

!Find closest point in South-West direction on regular grid

jj = 0
do jgl=1,kgl
  do jlat=1,klat+1
    if(zrlat(jlat) <= pgl(jgl)) then
      iptlatx = jlat
      exit
    endif
  enddo
  zdgglon = 360.0_JPRB/kloen(jgl)
  do jl=1,kloen(jgl)
    jj = jj+1
    iptlat(jj) = iptlatx
!    iptlon(jj) = int((jl-1)*zdgglon/pdlon)+int(1.0+zeps-plon1/pdlat)
    iptlon(jj) = int(((jl-1)*zdgglon-plon1+zeps)/pdlon+_ONE_)
  enddo
enddo

! Bilinear interpolation

jj = 0
do jgl=1,kgl
  zdgglon = 360.0_JPRB/kloen(jgl)
  do jl=1,kloen(jgl)
    jj = jj+1
    iy = iptlat(jj)
    ix = iptlon(jj)
    zdx = ((jl-1)*zdgglon-zrlon(ix))/pdlon
    zdy = (pgl(jgl)-zrlat(iy))/(zrlat(iy-1)-zrlat(iy))
    pggout(jj) =&
     & (1.-zdx)*(1.-zdy)*zregext(ix,iy)+&
     & zdx*(1.-zdy)     *zregext(ix+1,iy)+&
     & (1.-zdx)*zdy     *zregext(ix,iy-1)+&
     & zdx*zdy          *zregext(ix+1,iy-1)
  enddo
enddo
return
end subroutine reg2gg
  
