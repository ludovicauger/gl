SUBROUTINE CPG_PT ( KSTART, KPROF, LDLPC_FULL_C, &
!  Variables 2D In/Out
           &PTENDU, PTENDV, PTENDT, PTENDQ, PTENDL, PTENDI, PTENDSP, &
           &PGFLPT, PGFLT1, PGFL, PGMV, PGMVS,&
           &CDLOCK)

!     --------------------------------------------
!**** *CPG_PT*  physics tendencies written to or extracted from GFLPT
!     --------------------------------------------

!     Purpose.  Copy the physics tendencies calculated in predictor
!     --------  to GFLPT to be retrieved and used during corrector

!**   Interface.
!     ----------
!        CALL CPG_PT(...)

!     Input arguments
!     ------------------
!       KSTART  : start of horizontal loop
!       KPROF   : end of horizontal loop
!       PTENDX  : tendency of X variable from phy. (if not.LDLPC_FULL_C)
!       PGFLPT  : tendency of X variable from phy. (if LDLPC_FULL_C)
!       PGFL    : tendency of X variable from phy. (if LDLPC_FULL_C)
!       PGMV    : upper air GMV variables at time t (from predictor)
!       PGMVS   : surface GMV variables at time t (from predictor)

!     Implicit arguments
!     --------------------

!     Output arguments
!     --------------------
!       PTENDX  : tendency of X variable from phy. (if LDLPC_FULL_C)
!       PGFLPT  : tendency of X variable from phy. (if not.LDLPC_FULL_C)
!       PGFLT1  : tendency of X variable from phy. (if LDLPC_FULL_C)
!       PGMV    : upper air GMV variables at time t (if not.LDLPC_FULL_C)
!       PGMVS   : surface GMV variables at time t (if not.LDLPC_FULL_C)

!     Author.
!     -------
!        Martina Tudor

!     Modifications.
!     --------------
!        Original : 03-10-22

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOM_YGFL , ONLY : YGFL
USE YOM_YGFL , ONLY : YQ, YL, YI, YCPF, YSPF
USE YOMPHY   , ONLY : LCONDWT  ,LMPHYS
USE YOMCT0   , ONLY : LPC_FULL, LPC_NOTR
USE YOMDIM   , ONLY : NPROMA, NFLEVG
USE YOMGMV   , ONLY : YT0,YT9,YT1,NDIMGMV,NDIMGMVS

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL,INTENT(IN)     :: LDLPC_FULL_C
REAL(KIND=JPRB),INTENT(INOUT)      :: PGMV(NPROMA,NFLEVG,NDIMGMV)
REAL(KIND=JPRB),INTENT(INOUT)      :: PGMVS(NPROMA,NDIMGMVS)
CHARACTER*6,INTENT(IN) :: CDLOCK

!     DUMMY INTEGER SCALARS
INTEGER(KIND=JPIM) :: KPROF
INTEGER(KIND=JPIM) :: KSTART

!     DUMMY REAL SCALARS
REAL(KIND=JPRB) :: PDT
REAL(KIND=JPRB) :: PTENDT(NPROMA,NFLEVG), PTENDQ(NPROMA,NFLEVG),&
 &PTENDI(NPROMA,NFLEVG), PTENDL(NPROMA,NFLEVG),&
 &PTENDU(NPROMA,NFLEVG), PTENDV(NPROMA,NFLEVG), PTENDSP(NPROMA),&
 &PGFLPT(NPROMA,NFLEVG,YGFL%NDIMPT),PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1),&
 &PGFL(NPROMA,NFLEVG,YGFL%NDIM)

!     LOCAL INTEGER SCALARS
INTEGER(KIND=JPIM) :: JLEV, JROF

#include "abor1.intfb.h"


!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('CPG_PT',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'CPG_PT') CALL ABOR1('CPG_PT: BAD NUMBER OF ARGUMENTS!')

IF(.NOT.LDLPC_FULL_C) THEN
  DO JLEV = 1, NFLEVG
    DO JROF = KSTART, KPROF
      PGMV(JROF,JLEV,YT9%MCUPT) = PTENDU(JROF,JLEV)
      PGMV(JROF,JLEV,YT9%MCVPT) = PTENDV(JROF,JLEV)
      PGMV(JROF,JLEV,YT9%MCTPT) = PTENDT(JROF,JLEV)
    ENDDO
    IF (YQ%LPT) THEN
      DO JROF = KSTART, KPROF
        PGFLPT(JROF,JLEV,YQ%MPPT)=PTENDQ(JROF,JLEV)
      ENDDO
    ENDIF
    IF (YI%LPT) THEN
      DO JROF = KSTART, KPROF
        PGFLPT(JROF,JLEV,YI%MPPT) = PTENDI(JROF,JLEV)
      ENDDO
    ENDIF
    IF (YL%LPT) THEN
      DO JROF = KSTART, KPROF
        PGFLPT(JROF,JLEV,YL%MPPT) = PTENDL(JROF,JLEV)
      ENDDO
    ENDIF
!    IF (YCPF%LACTIVE) THEN
!      DO JROF = KSTART, KPROF
!        PGFL(JROF,JLEV,YCPF%MP)=PGFLT1(JROF,JLEV,YCPF%MP1)
!      ENDDO
!    ENDIF
  ENDDO
  DO JROF = KSTART, KPROF
    PGMVS(JROF,YT9%MCSPPT) = PTENDSP(JROF)
  ENDDO
ELSE
  DO JLEV = 1, NFLEVG
    DO JROF = KSTART, KPROF
      PTENDU(JROF,JLEV) = PGMV(JROF,JLEV,YT9%MCUPT)
      PTENDV(JROF,JLEV) = PGMV(JROF,JLEV,YT9%MCVPT)
      PTENDT(JROF,JLEV) = PGMV(JROF,JLEV,YT9%MCTPT)
    ENDDO
    IF (YQ%LPT) THEN
      DO JROF = KSTART, KPROF
        PTENDQ(JROF,JLEV) = PGFLPT(JROF,JLEV,YQ%MPPT)
      ENDDO
    ENDIF
    IF (YI%LPT) THEN
      DO JROF = KSTART, KPROF
        PTENDI(JROF,JLEV) = PGFLPT(JROF,JLEV,YI%MPPT)
      ENDDO
    ENDIF
    IF (YL%LPT) THEN
      DO JROF = KSTART, KPROF
        PTENDL(JROF,JLEV) = PGFLPT(JROF,JLEV,YL%MPPT)
      ENDDO
    ENDIF
    IF (YCPF%LACTIVE) THEN
      DO JROF = KSTART, KPROF
        PGFLT1(JROF,JLEV,YCPF%MP1) = PGFL(JROF,JLEV,YCPF%MP)
      ENDDO
    ENDIF
  ENDDO
  DO JROF = KSTART, KPROF
    PTENDSP(JROF) = PGMVS(JROF,YT9%MCSPPT)
  ENDDO
ENDIF

IF (LHOOK) CALL DR_HOOK('CPG_PT',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_PT
