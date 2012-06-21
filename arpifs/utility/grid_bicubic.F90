SUBROUTINE GRID_BICUBIC(KLAT_OUT,KLON_OUT,PLAT_OUT, &
                      & PFLD_IN,KOUT,PFLD_OUT)

!    Purpose.
!    --------
!      Bicubic interpolation of grid field from model resolution
!      to grid defined by input parameter. Assumes the whole
!      field is in memory.

!    Explicit arguments:
!    -------------------

!    Input:
!      KLAT_OUT - numer of latitude rows of the output grid
!      KLON_OUT - number of longitudes for each row of the output grid
!      PLAT_OUT - latitude (radians) of each row of the output grid
!      PFLD_IN  - array of grid values at input resolution
!      KOUT     - size of output array

!    Output:
!      PFLD_OUT - array of interpolated values

!    Author.
!    -------
!      Y.Tremolet

!    Modifications.
!    --------------
!      Original: 24/04/01

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM, ONLY : NDGLG
USE YOMGEM, ONLY : NGPTOTG, NLOENG
USE YOMLEG, ONLY : RLATIG
USE YOMCST, ONLY : RPI
USE YOMLUN, ONLY : nulout

IMPLICIT NONE

INTEGER_M :: klat_out
INTEGER_M :: klon_out(klat_out)
REAL_B :: plat_out(klat_out)

INTEGER_M :: kout
REAL_B :: PFLD_IN(NGPTOTG),PFLD_OUT(kout)

INTEGER_M :: ilat_in
INTEGER_M :: ilon_in(NDGLG)
REAL_B :: xlat_in(NDGLG)

INTEGER_M :: jlat, jlon, ilats(4), ilat, ii, jj, jin, j1, j2, j3, j4
REAL_B :: zlat, zout, zdlonout, zdlonin, zxi, zp0, zp1, zm1, zm2, &
        & z1,z2,z3,z4,zx1,zx2,zx3,zx4,zd1,zd2,zd3,zd4,zz1,zz2,zz3,zz4
REAL_B, ALLOCATABLE :: ztmp(:,:)
INTEGER_M :: ind(NDGLG)
REAL_B :: zz, zminh, zmaxh, zavgh, zminl, zmaxl, zavgl

!     ------------------------------------------------------------------

!!! NLOENG and RLATIG can contain extra values !!!
ilat_in=NDGLG
DO ii=1,ilat_in
  ilon_in(ii)=nloeng(ii)
  xlat_in(ii)=rlatig(ii)
ENDDO

ii=1
DO jlat=1,ilat_in
  ind(jlat)=ii
  ii=ii+ilon_in(jlat)
ENDDO

ii=klon_out(1)
DO jlat=2,klat_out
  ii=MAX(ii,klon_out(jlat))
ENDDO
ALLOCATE(ztmp(ii,4))

ii=0
DO jlat=1,klat_out
  zlat=plat_out(jlat)
  ilat=1
  DO WHILE (ilat<ilat_in .AND. zlat<xlat_in(ilat))
    ilat=ilat+1
  ENDDO

! Check the bounds
! ... assuming nobody runs the IFS with less than 4 latitude rows !!!
  ilat=MIN(ilat,ilat_in-1)
  ilat=MAX(ilat,3)

  ilats(1)=ilat-2
  ilats(2)=ilat-1
  ilats(3)=ilat
  ilats(4)=ilat+1

  zdlonout=2.0*RPI/klon_out(jlat)
  DO jj=1,4
    zdlonin=2.0*RPI/ilon_in(ilats(jj))
    DO jlon=1,klon_out(jlat)
      zout=(jlon-1)*zdlonout
      jin=INT(zout/zdlonin)
      j1=MOD(jin-1,ilon_in(ilats(jj)))
      j2=MOD(jin  ,ilon_in(ilats(jj)))
      j3=MOD(jin+1,ilon_in(ilats(jj)))
      j4=MOD(jin+2,ilon_in(ilats(jj)))
      zxi=(j2-1)*zdlonin
      zp0=(zout-zxi)/zdlonin
      zp1=zp0+1.0
      zm1=zp0-1.0
      zm2=zp0-2.0
      ztmp(jlon,jj)=-zp0*zm1*zm2*PFLD_IN(ind(ilats(jj))+j1)/6. &
                  & +zp1*zm1*zm2*PFLD_IN(ind(ilats(jj))+j2)/2. &
                  & -zp1*zp0*zm2*PFLD_IN(ind(ilats(jj))+j3)/2. &
                  & +zp1*zp0*zm1*PFLD_IN(ind(ilats(jj))+j4)/6.
    ENDDO
  ENDDO

! zi is x_i, zxi is (x-x_i)

  z1=xlat_in(ilats(1))
  z2=xlat_in(ilats(2))
  z3=xlat_in(ilats(3))
  z4=xlat_in(ilats(4))

  zx1=zlat-z1
  zx2=zlat-z2
  zx3=zlat-z3
  zx4=zlat-z4

  zd1=(z1-z2)*(z1-z3)*(z1-z4)
  zd2=(z2-z1)*(z2-z3)*(z2-z4)
  zd3=(z3-z1)*(z3-z2)*(z3-z4)
  zd4=(z4-z1)*(z4-z2)*(z4-z3)

  zz1=zx2*zx3*zx4/zd1
  zz2=zx1*zx3*zx4/zd2
  zz3=zx1*zx2*zx4/zd3
  zz4=zx1*zx2*zx3/zd4

  DO jlon=1,klon_out(jlat)
    ii=ii+1
    PFLD_OUT(ii)=zz1 * ztmp(jlon,1) &
             & + zz2 * ztmp(jlon,2) &
             & + zz3 * ztmp(jlon,3) &
             & + zz4 * ztmp(jlon,4)
  ENDDO
ENDDO

IF (ALLOCATED(ZTMP)) DEALLOCATE(ZTMP)

! This check is too slow. Should be done only for
! fields which actually require it.

zminh=PFLD_IN(1)
zmaxh=PFLD_IN(1)
zavgh=PFLD_IN(1)
DO ii=2,NGPTOTG
  zz=PFLD_IN(ii)
  zminh=MIN(zz,zminh)
  zmaxh=MAX(zz,zmaxh)
  zavgh=zavgh+zz
ENDDO
zavgh=zavgh/ii

zminl=PFLD_OUT(1)
zmaxl=PFLD_OUT(1)
zavgl=PFLD_OUT(1)
DO ii=2,kout
  zz=PFLD_OUT(ii)
  zminl=MIN(zz,zminl)
  zmaxl=MAX(zz,zmaxl)
  zavgl=zavgl+zz
ENDDO
zavgl=zavgl/ii

IF (zminh>=0. .AND. zminl<=0.) THEN
  write(nulout,999)'IN =',zminh,zmaxh,zavgh
  write(nulout,999)'OUT=',zminl,zmaxl,zavgl

  DO ii=1,kout
    PFLD_OUT(ii)=MAX(PFLD_OUT(ii),zminh)
  ENDDO
ENDIF

999 FORMAT('GREPTRAJ MIN,MAX,AVG ',A4,3(2X,ES11.4))

RETURN
END SUBROUTINE GRID_BICUBIC
