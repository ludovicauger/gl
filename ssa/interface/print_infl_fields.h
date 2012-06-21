SUBROUTINE print_infl_fields(KOUT, klandsea, plsmask,&
    &pfield, pval, pfg, pdepar, pmodor,&
    &PLAT, PLON, palt,&
    &knp, kgridp, pwt)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: KOUT, knp, klandsea
INTEGER_M, intent(in) :: kgridp(:)
REAL_B,    intent(in) :: pwt(:), pfield(:)
REAL_B,    intent(in) :: pfg, pval, pdepar, pmodor
REAL_B,    intent(in) :: PLAT, PLON, palt, plsmask
END SUBROUTINE print_infl_fields
