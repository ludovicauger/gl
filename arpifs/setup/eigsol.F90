SUBROUTINE EIGSOL(KFLEVG,KNFLEVG,PA,PFR,PFI,K,PMO,KWO,PWO,KER)

!**** EIGSOL - Routine to avoid calling a routine named RG( compiler problem)

!     ------------------------------------------------------------------

#include "tsmbkind.h"

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: K
INTEGER_M :: KER
INTEGER_M :: KFLEVG
INTEGER_M :: KNFLEVG

REAL_B :: PA(*),PFR(*),PFI(*),PMO(*),PWO(*)
INTEGER_M :: KWO(*)

CALL RG(KFLEVG,KNFLEVG,PA,PFR,PFI,K,PMO,KWO,PWO,KER)

RETURN
END SUBROUTINE EIGSOL
