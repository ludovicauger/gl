SUBROUTINE shuffle_rest(kpoolno, kandat, kantim, &
                        kddr, pddr, LDtransform, knumtsl, knmxupd)

#include "tsmbkind.h"

IMPLICIT NONE

INTEGER_M, intent(in) :: kpoolno, kandat, kantim, kddr, knumtsl, knmxupd
REAL_B   , intent(in) :: pddr(kddr)
logical  , intent(in) :: LDtransform

!-- Update (lat,lon) & statid : degrees -> radians & right shift of statid
!   Make ident@hdr

if (LDtransform) CALL dotransf(.TRUE., kpoolno)

!-- TIMESLOT_INDEX
CALL maketimeslot_index(KPOOLNO, KNUMTSL)

!-- DDRs --
CALL makeddrs(KPOOLNO, KDDR, PDDR)

!-- DESC --
CALL makedesc(KPOOLNO, KANDAT, KANTIM, KNMXUPD)

END SUBROUTINE shuffle_rest
