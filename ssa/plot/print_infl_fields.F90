SUBROUTINE print_infl_fields(KOUT, klandsea, plsmask,&
     &pfield, pval, pfg, pdepar, pmodor,&
     &PLAT, PLON, palt,&
     &knp, kgridp, pwt)

#include "tsmbkind.h"

USE YOMSSA   , ONLY : RDINCNLAT,RDINCSLAT,RDINCWLON,RDINCELON,RDINCTOL
USE YOMARRAYS, ONLY : RLSMASK_ADJ,LSMASK   ,RLATLON  ,OROGRAPHY
use yomnumc, only : RMDI


IMPLICIT NONE

INTEGER_M, intent(in) :: KOUT, knp, klandsea
INTEGER_M, intent(in) :: kgridp(:)
REAL_B,    intent(in) :: pwt(:), pfield(:)
REAL_B,    intent(in) :: pfg, pval, pdepar, pmodor
REAL_B,    intent(in) :: PLAT, PLON, palt, plsmask
! === END OF INTERFACE BLOCK ===
INTEGER_M :: inp, j
character*10 clname
REAL_B :: zlon


if (pdepar == RMDI .or. abs(pdepar) < RDINCTOL) return

inp = min(knp, size(kgridp), size(pwt))
if (inp <= 0) return

if (PLAT >= RDINCSLAT .and. PLAT <= RDINCNLAT) then
  zlon = PLON
  if (zlon > 180) zlon = zlon - 360

  if (zlon >= RDINCWLON .and. zlon <= RDINCELON) then
    write(KOUT,1000)&
     &plat, zlon, palt, plsmask, klandsea,&
     &pval, pfg, pdepar, inp, pmodor,&
     &'#','INDEX','LAT','LON','FIELD_VALUE','CONTRIBUTION',&
     &'OROGRAPHY','LANDSEAICE?',&
     &(j, kgridp(j), RLATLON(1:2,kgridp(j)),&
     &pfield(kgridp(j)), pwt(j), &
     &orography(kgridp(j)), rlsmask_adj(kgridp(j)), &
     &j=1,inp)

    1000 format(&
     &' PRINT_INFL_FIELDS: Obs. point (LAT,LON)=',2f8.2, &
     &', ALT=',f10.2,', LSMASK=',f5.2,', LSFLAG=',i2,/,&
     &'                    OBS. VALUE =',f15.3,&
     &', FIRST GUESS =',f15.3,', DEPARTURE =',f15.3,/,&
     &'                    # of INFL. GRID POINTS =',i3,&
     &', OROGRAPHY =',f15.3,/,&
     &1x,a2,1x,a10,2(1x,a8  ),3(1x,a15  ),1x,a11,/,&
     &(1x,i2,1x,i10,2(1x,f8.2),3(1x,f15.3),1x,f11.2))
  endif
endif


END SUBROUTINE print_infl_fields
