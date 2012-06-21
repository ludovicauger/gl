SUBROUTINE print_geo(KOUT,&
    &cd_geofile, cd_header, cd_target,&
    &praw_table, knominal,&
    &kvarno, kobstype, kcodetype,&
    &pa, pb)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M,          intent(in) :: KOUT, knominal
character(len=*), intent(in) :: &
    &cd_geofile, cd_header, cd_target
REAL_B,             intent(in) :: praw_table(:,:)
INTEGER_M,          intent(in) :: kvarno, kobstype, kcodetype
REAL_B, intent(in), optional   :: pa, pb
END SUBROUTINE print_geo
