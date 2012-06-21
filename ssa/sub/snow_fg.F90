SUBROUTINE SNOW_FG(cdname)

#include "tsmbkind.h"

USE YOMARRAYS, ONLY : LSMASK   ,INDEXV   ,SD_FIELD_PERS,&
            &SD_FIELD_CLIM,SD_FIELD ,SF_FIELD ,RMELTING ,RGROWTH  ,&
            &RINCR, SNOW_DENSITY
USE YOMFIELDS, ONLY : NLEN_ONE_SUPERFIELD,NLEN_ONE_SUPERFIELD
USE YOMSSA   , ONLY : L_SNOW_DEPTH_ANA, L_USE_SNOW_CLIMATE
USE COMPHY   , ONLY : G
USE NMBRING  , ONLY : NVNUMB
use yomiod, only : nout, nstderr


IMPLICIT NONE

character*(*), intent(in) :: cdname

! === END OF INTERFACE BLOCK ===
INTERFACE
#include "polar_mirror.h"
#include "lon_wraps.h"
END INTERFACE


INTEGER_M :: j, jvarno, ivarno, i_nb_growth
REAL_B :: ZA, Z1mA, ZINC, ZTOTAL
REAL_B :: ZSFALL, ZPERS, ZMELT, ZCLIM, ZGROWTH
REAL_B :: ZAUX, ZMAX, ZMIN

if (cdname == 'SNOW DEPTH F.G.') then

!**   Construction of the initial snow depth f.g. field
!     from snowfall, persistence S.D., snow melting and
!     S.D. climate


!      Za = 0.02
!      SD_FIELD(:) = 
!     $     (1-ZA)*(SF_FIELD(:) + SD_FIELD_PERS(:))
!     $     +  ZA * SD_FIELD_CLIM(:)
!     $     -  RMELTING(:)

  ZA   = 0.02_JPRB
  Z1mA = 0.98_JPRB


!**   Sweep over all fields; even polar caps and longitudinal wrap arounds

!     Note: SF_FIELD contains now the increment


  ivarno = NVNUMB(46)

  do j=1,nlen_one_superfield
    ZPERS = SD_FIELD_PERS(j)
    ZINC  = 0

    if (LSMASK(j)) then
      jvarno = INDEXV(j)

      ZMELT = RMELTING(j)
      ZAUX = ZPERS

      if (jvarno == ivarno) then
        ZSFALL = SF_FIELD(j)
        ZAUX = ZAUX + ZSFALL
      endif

      ZAUX = ZAUX - ZMELT

      if (ZAUX <= 0.1_JPRB) ZAUX = 0

      ZINC = ZAUX - ZPERS

      if (jvarno == ivarno) then
        ZGROWTH = RGROWTH(j)
        if (ZINC > ZGROWTH) ZAUX = ZPERS
      endif

      ZCLIM = SD_FIELD_CLIM(j) * 0.250_JPRB  ! snow depth climatology
      ZINC = Z1mA * ZAUX + ZA * ZCLIM
    endif

    SD_FIELD(j) = ZINC
  enddo

elseif (cdname == 'SNOW DEPTH ANALYSIS') then

!**   Construction of the final snow depth f.g. field


  ZA   = 0.02_JPRB
  Z1mA = 0.98_JPRB

  ivarno = NVNUMB(25)

  do j=1,nlen_one_superfield
    ZTOTAL = 0
    i_nb_growth = 0

    if (LSMASK(j)) then
      jvarno = INDEXV(j)

      ZTOTAL = SD_FIELD(j)
      ZINC   = RINCR(j)

      if (jvarno == ivarno) then
        ZGROWTH = RGROWTH(j)
        if (L_SNOW_DEPTH_ANA) ZGROWTH = ZGROWTH * 4. ! in mm of snow depth
        if (ZINC <= ZGROWTH) then
          ZTOTAL = ZTOTAL + ZINC
        else
          i_nb_growth = i_nb_growth + 1
        endif
        zmax = 1.4_JPRB * 250.
        if (L_SNOW_DEPTH_ANA) zmax = 1.4_JPRB * 1000.
        ZTOTAL = min(ZTOTAL, zmax)
      endif

      zmin = 0.1_JPRB
      if (L_SNOW_DEPTH_ANA) zmin = 0.4_JPRB
      if (ZTOTAL <= zmin)   ZTOTAL = 0
    endif
   
    SD_FIELD(j) = ZTOTAL

!  Relaxation towards climatology with a time constant of 12.5 days

    if (L_USE_SNOW_CLIMATE.AND.L_SNOW_DEPTH_ANA) then
      SD_FIELD(j) = Z1mA * SD_FIELD(j) + ZA * SD_FIELD_CLIM(j)
    endif 

!  Conversion of snow depth in mm in snow water equivalent in mm

    if (L_SNOW_DEPTH_ANA) then
      SD_FIELD(j) = SD_FIELD(j)*SNOW_DENSITY(j)/1000._JPRB 
    endif

  enddo

  write (*,*) ' Number of analysed points rejected from RGROWTH criteria ',&
              &i_nb_growth

else
  write(nstderr,*)'SNOW_FG: Unsupported cdname "'//cdname//'"'
  call ENDRUN
endif


!**   Correct the polar cap regions


call POLAR_MIRROR(SD_FIELD)


!**   Correct the longitudinal wrap around boundaries


call LON_WRAPS(SD_FIELD, 1)

END SUBROUTINE SNOW_FG
