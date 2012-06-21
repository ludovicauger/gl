SUBROUTINE GPADDSLPHY(LDLFSTEP,KST,KEND,PTMST, &
 & PSAVTEND,PGFLSLP, &
 & PSLB1U0,PSLB1V0,PSLB1T0,PSLB1GFL0)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMSLPHY , ONLY : NVTEND
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YL    ,YI 

#ifdef DOC
!**** *GPADDSLPHY - add physics tendencies to RHS of semi-lagrangian buffers

!     Purpose. add physics tendencies to RHS 
!     -------- 

!**   Interface.
!     ----------
!        *CALL* *GPADDSLPHY(...)*

!        Explicit arguments : see CPG
!        -------------------- 

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        None

!     Author.
!     -------
!        Nils Wedi  *ECMWF*

!     Modifications.
!     --------------
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
LOGICAL,INTENT(IN)   :: LDLFSTEP
INTEGER_M,INTENT(IN) :: KST
INTEGER_M,INTENT(IN) :: KEND
REAL_B,INTENT(IN)    :: PTMST
REAL_B,INTENT(IN)  :: PSAVTEND(NPROMA,NFLEVG,NVTEND)
REAL_B,INTENT(IN)  :: PGFLSLP (NPROMA,NFLEVG,YGFL%NDIMSLP)

! * INPUT/OUTPUT:
REAL_B,INTENT(INOUT) :: PSLB1U0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PSLB1V0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PSLB1T0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) :: PSLB1GFL0(NPROMA,NFLEVG*YGFL%NUMFLDS)

!     ------------------------------------------------------------------

! * LOCAL:
INTEGER_M :: JLEV, JROF,  JGFL, IPT1

!     ------------------------------------------------------------------

IF(.NOT.LDLFSTEP) THEN
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PSLB1U0(JROF,JLEV)=PSLB1U0(JROF,JLEV)+PSAVTEND(JROF,JLEV,1)*PTMST
      PSLB1V0(JROF,JLEV)=PSLB1V0(JROF,JLEV)+PSAVTEND(JROF,JLEV,2)*PTMST
      PSLB1T0(JROF,JLEV)=PSLB1T0(JROF,JLEV)+PSAVTEND(JROF,JLEV,3)*PTMST
    ENDDO
  ENDDO

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LSLP) THEN
      IF(YGFLC(JGFL)%LADV) THEN
        ! PTENL and PTENI contain the total amount of liquid water and ice
        IF(YGFLC(JGFL)%MPSLP == YL%MPSLP .OR. YGFLC(JGFL)%MPSLP == YI%MPSLP) THEN
          DO JLEV=1,NFLEVG
            IPT1=JLEV+(JGFL-1)*(NFLEVG+2)
            DO JROF=KST,KEND
              PSLB1GFL0(JROF,IPT1)=PSLB1GFL0(JROF,IPT1)+ &
               &PGFLSLP(JROF,JLEV,YGFLC(JGFL)%MPSLP)
            ENDDO
          ENDDO
        ELSE
          DO JLEV=1,NFLEVG
            IPT1=JLEV+(JGFL-1)*(NFLEVG+2)
            DO JROF=KST,KEND
              PSLB1GFL0(JROF,IPT1)=PSLB1GFL0(JROF,IPT1)+ &
               &PGFLSLP(JROF,JLEV,YGFLC(JGFL)%MPSLP)*PTMST
            ENDDO
          ENDDO
        ENDIF
      ENDIF
    ENDIF
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPADDSLPHY
