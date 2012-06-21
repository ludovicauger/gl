SUBROUTINE LAITLI_INIT(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KL0 &
                 &,KMAP,PSIGN )

#ifdef DOC
!**** *LAITLI_INIT - semi-LAgrangian scheme:   (adjoint version)
!                 Initialise for TRI-linear 8 point interpolations.

!     Purpose.
!     --------
!       Performs initialisations for tri-linear 8 point interpolations.

!**   Interface.
!     ----------
!        *CALL* *LAITLI_INIT(KPROMA,KPROMB,KSTART,KPROF,KFLEV,KL0
!                      ,KMAP,PSIGN)

!        Explicit arguments :
!        --------------------

!        INPUT:
!          KPROMA  - horizontal dimension for grid-point quantities.
!          KPROMB  - horizontal dimension for interpolation point
!                    quantities.
!          KSTART  - first element of arrays where
!                    computations are performed.
!          KPROF   - depth of work.
!          KFLEV   - vertical dimension.
!          KL0     - indices of the four western points
!                    of the 16 points interpolation grid.
!        OUTPUT:
!          KMAP    - mapping array for bit reproducibility
!          PSIGN   - sign (+ or -) to be applied to point (symmetric/
!                    antisymmetric properties at polar latitudes)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        No external.
!        Called by LARCINAD.

!     Reference.
!     ----------

!     Author.
!     -------
!        G. Mozdzynski (ECMWF)

!     Modifications.
!     --------------
!      Original : 00/08/16
!     ------------------------------------------------------------------
#endif
!     INPUT:

#include "tsmbkind.h"

USE YOMSLREP , ONLY : NSLMAP, RSASIGN

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KPROMB
INTEGER_M :: KSTART

INTEGER_M :: KL0(KPROMB,KFLEV,0:3)

!     OUTPUT:
INTEGER_M :: KMAP(KPROMB,8,KFLEV)
REAL_B :: PSIGN(KPROMB,8,KFLEV,2)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IV1L1, IV1L2, IV2L1, IV2L2, &
             &ILEV, JJLEV, JLEV, JROF
INTEGER_M :: I1,I2,I3,I4,I5,I6,I7,I8

!     LOCAL REAL SCALARS

!     ------------------------------------------------------------------

!*       1.    INTERPOLATIONS.
!              ---------------


IV1L1=1+KPROMA
IV1L2=2+KPROMA
IV2L1=IV1L1+KPROMA
IV2L2=IV1L2+KPROMA

DO JLEV=1,KFLEV

!OCL NOVREC
  DO JROF=KSTART,KPROF

    I1=KL0(JROF,JLEV,1)+IV1L1
    I2=KL0(JROF,JLEV,1)+IV1L2
    I3=KL0(JROF,JLEV,1)+IV2L1
    I4=KL0(JROF,JLEV,1)+IV2L2
    I5=KL0(JROF,JLEV,2)+IV1L1
    I6=KL0(JROF,JLEV,2)+IV1L2
    I7=KL0(JROF,JLEV,2)+IV2L1
    I8=KL0(JROF,JLEV,2)+IV2L2

    KMAP(JROF,1,JLEV)=NSLMAP(I1)
    KMAP(JROF,2,JLEV)=NSLMAP(I2)
    KMAP(JROF,3,JLEV)=NSLMAP(I3)
    KMAP(JROF,4,JLEV)=NSLMAP(I4)
    KMAP(JROF,5,JLEV)=NSLMAP(I5)
    KMAP(JROF,6,JLEV)=NSLMAP(I6)
    KMAP(JROF,7,JLEV)=NSLMAP(I7)
    KMAP(JROF,8,JLEV)=NSLMAP(I8)

    PSIGN(JROF,1,JLEV,1)=RSASIGN(MOD(I1-1,KPROMA)+1,1)
    PSIGN(JROF,1,JLEV,2)=RSASIGN(MOD(I1-1,KPROMA)+1,2)
    PSIGN(JROF,2,JLEV,1)=RSASIGN(MOD(I2-1,KPROMA)+1,1)
    PSIGN(JROF,2,JLEV,2)=RSASIGN(MOD(I2-1,KPROMA)+1,2)
    PSIGN(JROF,3,JLEV,1)=RSASIGN(MOD(I3-1,KPROMA)+1,1)
    PSIGN(JROF,3,JLEV,2)=RSASIGN(MOD(I3-1,KPROMA)+1,2)
    PSIGN(JROF,4,JLEV,1)=RSASIGN(MOD(I4-1,KPROMA)+1,1)
    PSIGN(JROF,4,JLEV,2)=RSASIGN(MOD(I4-1,KPROMA)+1,2)
    PSIGN(JROF,5,JLEV,1)=RSASIGN(MOD(I5-1,KPROMA)+1,1)
    PSIGN(JROF,5,JLEV,2)=RSASIGN(MOD(I5-1,KPROMA)+1,2)
    PSIGN(JROF,6,JLEV,1)=RSASIGN(MOD(I6-1,KPROMA)+1,1)
    PSIGN(JROF,6,JLEV,2)=RSASIGN(MOD(I6-1,KPROMA)+1,2)
    PSIGN(JROF,7,JLEV,1)=RSASIGN(MOD(I7-1,KPROMA)+1,1)
    PSIGN(JROF,7,JLEV,2)=RSASIGN(MOD(I7-1,KPROMA)+1,2)
    PSIGN(JROF,8,JLEV,1)=RSASIGN(MOD(I8-1,KPROMA)+1,1)
    PSIGN(JROF,8,JLEV,2)=RSASIGN(MOD(I8-1,KPROMA)+1,2)

  ENDDO

ENDDO

RETURN
END SUBROUTINE LAITLI_INIT
