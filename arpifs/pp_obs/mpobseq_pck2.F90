SUBROUTINE MPOBSEQ_PCK2(&
   &KPROMB,KBUFLENS,KSEND,KTS,KOFF,KOFFTS,&
   &PSL,LDS,LDO,KBP,ZBUFS)

!**** *PCK2* 
!     Purpose : copy of PSL in ZBUFS
!     -------

!     Interface : CALL PCK2(KPROMB,KBUFLENS,PSL,LDS,LDO,KBP,ZBUFS)
!     ---------

!       Explicit arguments : KPROMB = number of observations processed in SLINT
!       ------------------   KBUFLENS size of ZBUFS

!       Implicit arguments :
!       ------------------


!     Author : Mats Hamrud *ECMWF*
!     ------
!     Modifications :
!     -------------
!     02-10-17  JF Estrade

#include "tsmbkind.h"
USE YOMDIM   , ONLY : NFLEVG
USE YOMGLOBS , ONLY : NOBSSEND,NTYPSEND
USE YOMCOCTP , ONLY : NSCATT,NSATEM

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KPROMB,KBUFLENS,KSEND,KTS,KOFF,KOFFTS

REAL_B, INTENT(IN)    :: PSL(KPROMB,NFLEVG)
REAL_B, INTENT(OUT)   :: ZBUFS(KBUFLENS)
LOGICAL, INTENT(IN)   :: LDS,LDO
INTEGER_M, INTENT(INOUT) :: KBP
INTEGER_M :: JLEV,JOBS,IOBS,ITYP,INUM

IF(LDS.OR.LDO) THEN
  DO JLEV=1,NFLEVG
    DO JOBS = 1,NOBSSEND(KSEND,KTS)
      ITYP = MOD(NTYPSEND(KOFF+JOBS),100)
      IF(ITYP == NSCATT) CYCLE
      IOBS = KOFFTS+JOBS
      IF (ITYP == NSATEM) THEN
        IF(LDS) THEN
          KBP=KBP+1
          ZBUFS(KBP)=PSL  (IOBS,JLEV)
        ENDIF
      ELSEIF(LDO) THEN
        KBP=KBP+1
        ZBUFS(KBP)=PSL  (IOBS,JLEV)
      ENDIF
    ENDDO
  ENDDO
ENDIF

END SUBROUTINE MPOBSEQ_PCK2
