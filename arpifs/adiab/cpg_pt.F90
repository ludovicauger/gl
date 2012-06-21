SUBROUTINE CPG_PT ( KSTART, KPROF,  &
           &PTENDU, PTENDV, PTENDT, PTENDQ, PTENDL, PTENDI,PTENDS, & 
           &PTENDR, PTENDG, PTENDTKE, PTENDEXT, PTENDSP, &
           &PGFLPT, PGFLT1, PGFL, PGMV, PGMVS,&
           &CDLOCK)

! -----------------------------------------------------------------------------
!     --------------------------------------------
!**** *CPG_PT*  physics tendencies written to or extracted from GFLPT
!     --------------------------------------------

!     Purpose.  Copy the physics tendencies calculated in predictor
!     --------  to GFLPT to be retrieved and used during corrector

!               This routine is called for lpc_full=true only.

!**   Interface.
!     ----------
!        CALL CPG_PT(...)

!     Input arguments
!     ------------------
!       KSTART  : start of horizontal loop
!       KPROF   : end of horizontal loop
!       PTEND[X]: tendency of X variable from phy.
!       PGFLPT  : tendency of X variable from phy.
!       PGFL    : tendency of X variable from phy.
!       PGMV    : upper air GMV variables at time t.
!       PGMVS   : surface GMV variables at time t.

!     Output arguments
!     --------------------
!       PTEND[X]: tendency of X variable from phy.
!       PGFLPT  : tendency of X variable from phy.
!       PGFLT1  : tendency of X variable from phy.
!       PGMV    : upper air GMV variables at time t.
!       PGMVS   : surface GMV variables at time t.

!     Implicit arguments
!     --------------------

!     Author.
!     -------
!        Martina Tudor

!     Modifications.
!     --------------
!        Original : 03-10-22
!        Y. Seity : 04-05-18 : Add AROME new GFL variables
!        K. Yessad and J. Masek, Jun 2004: cleanings.
!        Y. Seity : 05-09-28 : Add YEXT GFL field

! -----------------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LPC_FULL
USE YOM_YGFL , ONLY : YGFL, YQ, YL, YI,YR,YS,YG,YTKE, YCPF,YEXT,NGFL_EXT
USE YOMDIM   , ONLY : NPROMA, NFLEVG
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOMGMV   , ONLY : YT9,NDIMGMV,NDIMGMVS

! -----------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KSTART
INTEGER(KIND=JPIM),INTENT(IN) :: KPROF
REAL(KIND=JPRB),INTENT(INOUT) :: PTENDU(NPROMA,NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENDV(NPROMA,NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENDT(NPROMA,NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENDQ(NPROMA,NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENDL(NPROMA,NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENDI(NPROMA,NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENDR(NPROMA,NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENDS(NPROMA,NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENDG(NPROMA,NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENDTKE(NPROMA,NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENDEXT(NPROMA,NFLEVG,NGFL_EXT)
REAL(KIND=JPRB),INTENT(INOUT) :: PTENDSP(NPROMA)
REAL(KIND=JPRB),INTENT(INOUT) :: PGFLPT(NPROMA,NFLEVG,YGFL%NDIMPT)
REAL(KIND=JPRB),INTENT(OUT)   :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1)
REAL(KIND=JPRB),INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM)
REAL(KIND=JPRB),INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV)
REAL(KIND=JPRB),INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS)
CHARACTER(LEN=6),INTENT(IN)   :: CDLOCK

! -----------------------------------------------------------------------------
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JLEV, JROF, JEXT

! -----------------------------------------------------------------------------

#include "abor1.intfb.h"

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_PT',0,ZHOOK_HANDLE)

! -----------------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG_PT') CALL ABOR1('CPG_PT: BAD NUMBER OF ARGUMENTS!')

! -----------------------------------------------------------------------------

!*       1.  PREDICTOR FOR LPC_FULL.
!        ---------------------------

IF (LPC_FULL .AND. NCURRENT_ITER == 0) THEN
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
    IF (YS%LPT) THEN
      DO JROF = KSTART, KPROF
        PGFLPT(JROF,JLEV,YS%MPPT) = PTENDS(JROF,JLEV)
      ENDDO
    ENDIF
    IF (YR%LPT) THEN
      DO JROF = KSTART, KPROF
        PGFLPT(JROF,JLEV,YR%MPPT) = PTENDR(JROF,JLEV)
      ENDDO
    ENDIF
    IF (YG%LPT) THEN
      DO JROF = KSTART, KPROF
        PGFLPT(JROF,JLEV,YG%MPPT) = PTENDG(JROF,JLEV)
      ENDDO
    ENDIF
    IF (YTKE%LPT) THEN
      DO JROF = KSTART, KPROF
        PGFLPT(JROF,JLEV,YTKE%MPPT) = PTENDTKE(JROF,JLEV)
      ENDDO
    ENDIF
    DO JEXT=1,NGFL_EXT
      IF (YEXT(JEXT)%LPT) THEN
        DO JROF = KSTART, KPROF
          PGFLPT(JROF,JLEV,YEXT(JEXT)%MPPT) = PTENDEXT(JROF,JLEV,JEXT)
        ENDDO
      ENDIF
    ENDDO
!    IF (YCPF%LACTIVE) THEN
!      DO JROF = KSTART, KPROF
!        PGFL(JROF,JLEV,YCPF%MP)=PGFLT1(JROF,JLEV,YCPF%MP1)
!      ENDDO
!    ENDIF
  ENDDO
  DO JROF = KSTART, KPROF
    PGMVS(JROF,YT9%MCSPPT) = PTENDSP(JROF)
  ENDDO
ENDIF

! -----------------------------------------------------------------------------

!*       2.  CORRECTOR FOR LPC_FULL.
!        ---------------------------

IF (LPC_FULL .AND. NCURRENT_ITER > 0) THEN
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
    IF (YR%LPT) THEN
      DO JROF = KSTART, KPROF
        PTENDR(JROF,JLEV) = PGFLPT(JROF,JLEV,YR%MPPT)
      ENDDO
    ENDIF
    IF (YS%LPT) THEN
      DO JROF = KSTART, KPROF
        PTENDS(JROF,JLEV) = PGFLPT(JROF,JLEV,YS%MPPT)
      ENDDO
    ENDIF
    IF (YG%LPT) THEN
      DO JROF = KSTART, KPROF
        PTENDG(JROF,JLEV) = PGFLPT(JROF,JLEV,YG%MPPT)
      ENDDO
    ENDIF
    IF (YTKE%LPT) THEN
      DO JROF = KSTART, KPROF
        PTENDTKE(JROF,JLEV) = PGFLPT(JROF,JLEV,YTKE%MPPT)
      ENDDO
    ENDIF
    DO JEXT=1,NGFL_EXT
      IF (YEXT(JEXT)%LPT) THEN
        DO JROF = KSTART, KPROF
          PTENDEXT(JROF,JLEV,JEXT) = PGFLPT(JROF,JLEV,YEXT(JEXT)%MPPT)
        ENDDO
      ENDIF
    ENDDO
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

! -----------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_PT',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_PT
