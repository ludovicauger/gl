SUBROUTINE GRID_BILINEAR(KLAT_OUT,KLON_OUT,PLAT_OUT, &
                       & PFLD_IN,KOUT,PFLD_OUT)

!    Purpose.
!    --------
!      Bilinear interpolation of grid field from model resolution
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
!      Original: 18/01/01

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

INTEGER_M :: jlat, jlon, ilats, ilatn, isw, inw, ise, ine, ii
REAL_B :: zlat, zlon, zdlon, zdlonn, zdlons, zwgtlat, zwgtnw, zwgtsw, &
        & zlonnw, zlonsw
INTEGER_M :: ind(NDGLG)

!     ------------------------------------------------------------------

!!! NLOENG and RLATIG can contain extra values !!!
ilat_in=NDGLG
DO ii=1,ilat_in
  ilon_in(ii)=nloeng(ii)
  xlat_in(ii)=rlatig(ii)
ENDDO

ii=0
DO jlat=1,ilat_in
  ind(jlat)=ii
  ii=ii+ilon_in(jlat)
ENDDO

ii=0
DO jlat=1,klat_out
  zlat = plat_out(jlat)
  IF (zlat <= xlat_in(ilat_in)) THEN
    ilats = ilat_in
    ilatn = ilat_in
  ELSE
    ilats = 1
    DO WHILE (zlat < xlat_in(ilats))
      ilats = ilats+1
    ENDDO
    ilatn = MAX(1,ilats-1)
  ENDIF

  IF (ilatn == ilats) THEN
    zwgtlat = 0.
  ELSE
    zwgtlat = (zlat-xlat_in(ilatn))/(xlat_in(ilats)-xlat_in(ilatn))
  ENDIF

  zdlon  = 2.0*RPI/klon_out(jlat)
  zdlons = 2.0*RPI/ilon_in(ilats)
  zdlonn = 2.0*RPI/ilon_in(ilatn)

  DO jlon=1,klon_out(jlat)
    zlon=(jlon-1)*zdlon

    isw = 1+MOD(INT(zlon/zdlons), ilon_in(ilats))
    inw = 1+MOD(INT(zlon/zdlonn), ilon_in(ilatn))
    ise = 1+MOD(isw, ilon_in(ilats) )
    ine = 1+MOD(inw, ilon_in(ilatn) )

    zlonsw = zdlons*(isw-1)
    zlonnw = zdlonn*(inw-1)
    zwgtsw = (zlon-zlonsw)/zdlons
    zwgtnw = (zlon-zlonnw)/zdlonn

    ii=ii+1
    PFLD_OUT(ii) = &
   &        zwgtlat *(      zwgtsw *PFLD_IN(ind(ilats)+ise)   &
   &                  +(1.0-zwgtsw)*PFLD_IN(ind(ilats)+isw) ) &
   & + (1.0-zwgtlat)*(      zwgtnw *PFLD_IN(ind(ilatn)+ine)   &
   &                  +(1.0-zwgtnw)*PFLD_IN(ind(ilatn)+inw) )
  ENDDO
ENDDO

RETURN
END SUBROUTINE GRID_BILINEAR
