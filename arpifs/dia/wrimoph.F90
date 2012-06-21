#ifdef VPP
#endif
SUBROUTINE WRIMOPH(KNSTEP,PTSTEP,KLEV,CLCOMM,KBITS,KCOMPRESS,PRA,&
           &PRB,KSHORT,KNGPTOTG,KNPPPSH)

!**** *WRIMOPH* -

!     Purpose.
!     --------
!        Write Header of movies file in 32 bits

!**   Interface.
!     ----------
!        *CALL* *WRIMOPH
!     Author.
!     -------
!     Modifications.
!     --------------
!        Original : 98-03-13
!     ------------------------------------------------------------------



#include "tsmbkind.h"

IMPLICIT NONE
INTEGER_M :: KNSTEP,KLEV,KBITS,KCOMPRESS,KNGPTOTG
INTEGER_M :: KNPPPSH
INTEGER_S :: KSHORT(KNGPTOTG)
#ifdef CRAY
REAL_B :: ZRA,ZRB,ZTSTEP
REAL_B :: PRA,PRB,PTSTEP
#else
REAL_M :: ZRA,ZRB,ZTSTEP
REAL_B :: PRA,PRB,PTSTEP
#endif
CHARACTER CLCOMM*30

!     LOCAL INTEGER SCALARS
INTEGER_M :: JI


ZRA=PRA
ZRB=PRB
ZTSTEP=PTSTEP
WRITE (KNPPPSH) KNSTEP,ZTSTEP,KLEV,CLCOMM,KBITS,KCOMPRESS,ZRA,ZRB
WRITE (KNPPPSH) (KSHORT(JI),JI=1,KNGPTOTG)

RETURN
END SUBROUTINE WRIMOPH


