SUBROUTINE CPG_END_AD( &
 !---------------------------------------------------------------------
 ! - INPUT in TL code.
 & KST,KEND,KSTC,KENDC,KPCT,KSTGLO, &
 & PGM, &
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT in TL code.
 & PD3Y0,PRRED0,PGPHL,PGPHM,PWW0, &
 & PGFL,PGPPC,PGMV,PGMVS, &
 !---------------------------------------------------------------------
 ! - INPUT-TEST .
 & CDLOCK)

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

USE PTRGPPC  , ONLY : MGPPCO_Y ,MGPPCO_GL,MGPPCO_GM,MGPPCO_RR,MGPPCO_WW
USE YOMGPPCB  , ONLY : GPPCBUF
USE YOMCT0   , ONLY : LSLAG    ,LPC_OLD
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NPROMNH  ,NFGPPC
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOMGEM   , ONLY : RSTRET
USE YOM_YGFL , ONLY : YGFL
USE YOMGMV

!**** *CPG_END_AD* - Grid point calculations: end of non lagged part, AD code.

!     Purpose.
!     --------
!           Grid point calculations: end of non lagged part, AD code.
!           Note that this routine looks like a subset of CPG_END:
!           - part 3 is quasi-identical to part 3 of CPG_END.
!           - part 5 is a subset of the part 5 of CPG_END.

!**   Interface.
!     ----------
!        *CALL* *CPG_END_AD(...)*

!        Explicit arguments :
!        --------------------

!     INPUT in TL code:
!     -----------------
!        KST       : first element of work.
!        KEND      : last element of work.
!        KSTC,KENDC: the same as KST,KEND but including zone C for ALADIN.
!        KPCT      : packet number.
!        KSTGLO    : global offset.
!        PGM       : mapping factor.

!     INPUT/OUTPUT in TL code:
!     ------------------------
!        PD3Y0     : term 'Y' at t.
!        PRRED0    : reduced gas constant by (1.+Prond) in NH at t.
!        PGPHL     : semi-reduced zonal component of "gz" gradient
!                    on interlayers.
!        PGPHM     : semi-reduced meridian component of "gz" gradient
!                    on interlayers.
!        PWW0      : weights to compute (U,V) on interlayers.
!        PGFL      : GFL variables at time t-dt and t.
!        PGPPC     : buffer containing some fields used in the PC schemes.
!        PGMV      : upper air GMV variables at time t and t-dt.
!        PGMVS     : surface GMV variables at time t and t-dt.

!     INPUT-TEST:
!      -----------
!        CDLOCK    : contains the name of the current subroutine;
!                    is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        K. Yessad, after CPGAD (old part 4 of CPGAD)

! Modifications
! -------------
!   Original     : 12 Jul 2004.
!   K. Yessad: 10-Apr-2006 Move some zeroing into CPG_ZERO_AD.
!   K. Yessad: 10-Apr-2006 PGPHL,PGPHM also in hydrostatic model.
!   17-Apr-2007 S.Ivatek-S: Over dimensioning of PGPNH to NFGPNH+1, boundary
!                           checking problem if NFGPNH=0 bf
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
! End Modifications
!------------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTC
INTEGER(KIND=JPIM),INTENT(IN)    :: KENDC
INTEGER(KIND=JPIM),INTENT(IN)    :: KPCT
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PD3Y0(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PRRED0(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGPHL(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGPHM(NPROMA,0:NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PWW0(NPROMNH,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGPPC(NPROMA,NFGPPC+1)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS)
CHARACTER(LEN=10) ,INTENT(IN)    :: CDLOCK

!     ------------------------------------------------------------------

LOGICAL :: LLSTR

INTEGER(KIND=JPIM) :: IFLAG, JLEV, JROF

REAL(KIND=JPRB) :: ZDUM(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gpmpfc.intfb.h"
#include "gpmpfc_gmvs.intfb.h"
#include "sc2rdg.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_END_AD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG_END_AD') CALL ABOR1('CPG_END_AD: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*    1.    PRELIMINARY INITIALISATIONS.
!           ----------------------------

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)

!     ------------------------------------------------------------------

!     5.    "WRITE" TO WORK FILES.
!           ----------------------

!*  Save the intermediate "strangers" for the corrective NHS
!   iteration, if needed.

IF(NCURRENT_ITER == 0 .AND. LPC_OLD) THEN
  CALL SC2RDG(GPPCBUF,KPCT,KSTGLO,KSTC,KENDC,PGPPC(1:NPROMA,1:NFGPPC))
  IF (.NOT.LSLAG) THEN
    DO JLEV=1,NFLEVG
      DO JROF=KST,KEND
        PD3Y0(JROF,JLEV  )=PD3Y0 (JROF,JLEV  )+PGPPC(JROF,MGPPCO_Y+JLEV-1)
        PGPPC(JROF,MGPPCO_Y+JLEV-1)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF
  DO JLEV=1,NFLEVG
    DO JROF=KST,KEND
      PRRED0(JROF,JLEV  )=PRRED0(JROF,JLEV  )+PGPPC(JROF,MGPPCO_RR+JLEV-1)
      PGPPC(JROF,MGPPCO_RR+JLEV-1)=0.0_JPRB
      PGPHL(JROF,JLEV-1)=PGPHL(JROF,JLEV-1)+PGPPC(JROF,MGPPCO_GL+JLEV-1)
      PGPPC(JROF,MGPPCO_GL+JLEV-1)=0.0_JPRB
      PGPHM(JROF,JLEV-1)=PGPHM(JROF,JLEV-1)+PGPPC(JROF,MGPPCO_GM+JLEV-1)
      PGPPC(JROF,MGPPCO_GM+JLEV-1)=0.0_JPRB
      PWW0(JROF,JLEV  )=PWW0(JROF,JLEV  )+PGPPC(JROF,MGPPCO_WW+JLEV-1)
      PGPPC(JROF,MGPPCO_WW+JLEV-1)=0.0_JPRB
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*    3.    DIVIDE BY MAPPING FACTOR.
!           -------------------------

IF(LLSTR) THEN

  IFLAG=1

  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   & KST,KEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MDIV),&
   & PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
   & PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM),&
   & PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM),&
   & ZDUM,ZDUM,&
   & PGMV(1,1,YT9%MU),PGMV(1,1,YT9%MV),PGMV(1,1,YT9%MDIV),&
   & PGMV(1,1,YT9%MTL),PGMV(1,1,YT9%MTM),&
   & PGMV(1,1,YT9%MSPDL),PGMV(1,1,YT9%MSPDM),&
   & PGMV(1,1,YT9%MSVDL),PGMV(1,1,YT9%MSVDM),&
   & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MVOR),&
   & PGMV(1,1,YT9%MUL),PGMV(1,1,YT9%MVL),PGMV(1,1,YT9%MVOR),&
   & PGFL,&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC')  

  CALL GPMPFC_GMVS(&
   ! --- INPUT ---------------------------------------------------------
   & KST,KEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMVS(1,YT0%MSPL),PGMVS(1,YT0%MSPM),&
   & PGMVS(1,YT9%MSPL),PGMVS(1,YT9%MSPM),&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC_GMVS')

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_END_AD',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_END_AD
