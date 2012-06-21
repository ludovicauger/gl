SUBROUTINE CPG_END( &
 !---------------------------------------------------------------------
 ! - INPUT .
 & CDCONF, &
 & KST,KEND,KSTC,KENDC,KPCT,KSTGLO, &
 & KGPN3Y,KGPNRR,KGPNGL,KGPNGM,KGPNWW, &
 & LDLNHSITER,LDLADNMI,LDLDIAB,LDLLSTEP,LDLNHSFIRST, &
 & PGM, &
 & PGFL, &
 & PD3Y0,PRRED0, &
 & PGPHL,PGPHM,PWW0, &
 & PQS, &
 & PGP1, &
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGP,PGPNH,PGMV,PGMVS, &
 !---------------------------------------------------------------------
 ! - INPUT-TEST .
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYN  , ONLY : NCURRENT_ITER
USE PTRGP0   , ONLY : MGP0     ,MFSNNU0  ,MTRENU0
USE PTRGP9   , ONLY : MGP9     ,MFSNNU9  ,MTRENU9
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS
USE YOM_YGFL , ONLY : YGFL
USE YOMCT3   , ONLY : NSTEP
USE YOMCT0   , ONLY : NSTOP    ,LSLAG    ,LTWOTL   ,LNHDYN    ,&
 & LPC_OLD  ,LPC_FULL ,LPC_XIDT, LTENC,LFULLIMP  
USE YOMIOP   , ONLY : NG2DS5
USE YOEPHY   , ONLY : LAGPHY
USE YOPHLC   , ONLY : LSPHLC
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NPROMNH   ,&
 & NPROMM   ,NFGPNH    
USE YOMGPPB  , ONLY : GPPBUF
USE YEMGNHB  , ONLY : GPNHBUF
USE YOMDPHY  , ONLY : NGP      ,NGPP
USE YOMGMV

#ifdef DOC
!**** *CPG_END* - Grid point calculations: end of non lagged part.

!     Purpose.
!     --------
!           Grid point calculations: end of non lagged part.
!           - save quantities at t and t-dt in buffers.
!           - save soil fields in a buffer.
!           - divide p-order derivatives (p=1 or 2) by M**p.
!           - temporal filter (GPTF1,GPTFP).

!           Remark concerning the names of the arrays containing
!           the derivatives of surface pressure variable:
!           the name is the same as in routine GPSPV in the current routine
!           (but not always in the callees).
!           For example the couple of arrays containing the components of
!           "vnabla' ln(prehyds)" is called
!           (PSPT0L;PSPT0M) as in routine GPSPV.

!           Abbreviation "vwv" stands for "vertical wind variable".

!**   Interface.
!     ----------
!        *CALL* *CPG_END(...)*

!        Explicit arguments :
!        --------------------

!     INPUT:
!     ------
!        CDCONF    : configuration.
!        KST       : first element of work.
!        KEND      : last element of work.
!        KSTC,KENDC: the same as KST,KEND but including zone C for ALADIN.
!        KPCT      : packet number.
!        KSTGLO    : global offset.
!        KGPN3Y    : pointer in PGPNH for stranger "Y".
!        KGPNRR    : pointer in PGPNH for "reduced" gas constant leval 0.
!        KGPNGL    : pointer in PGPNH for
!                    interlayer x-comp of "rssavnabla gz" level 0.
!        KGPNGM    : pointer in PGPNH for
!                    interlayer y-comp of "rssavnabla gz" level 0.
!        KGPNWW    : pointer in PGPNH for weights to compute (U,V) on interlay.
!        LDLNHSITER: .T.: NH iteration after Bubnova et al. (1995).
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
!        LDLDIAB   : .T. if complete physics is activated.
!        LDLLSTEP  : .T. if last time-step?
!        LDLNHSFIRST: .T. if initial predictive step in the case of NHS
!                    iterations to come afterwards.
!        PGM       : mapping factor.
!        PGFL      : GFL variables at time t-dt and t.
!        PD3Y0     : term 'Y' at t.
!        PRRED0    : reduced gas constant by (1.+Prond) in NH at t.
!        PGPHL     : semi-reduced zonal component of "gz" gradient
!                    on interlayers.
!        PGPHM     : semi-reduced meridian component of "gz" gradient
!                    on interlayers.
!        PWW0      : weights to compute (U,V) on interlayers.
!        PQS       : specific humidity at surface level.
!        PGP1      : grid-point surface fields at t+dt.

!     INPUT/OUTPUT:
!     -------------
!        PGP       : surface fields.
!        PGPNH     : buffer containing some fields used only in the NH model.
!        PGMV      : upper air GMV variables at time t and t-dt.
!        PGMVS     : surface GMV variables at time t and t-dt.

!     INPUT-TEST:
!     -----------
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
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!        K. YESSAD after the old part 9 of CPG. 

!     Modifications.
!     --------------
!      Original : 01-08-14
!      04 JAN 2002: K.YESSAD - pruning; thin layer hyp relaxation for SL.
!         03-2002, J. Vivoda: PC schemes for NH dynamics (LPC_XXXX keys)
!      30-09-02 P.Smolikova : variable d4 in NH
!      12-10-2002, J. Masek : PC bugfix.
!      Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!       semi-lag advection of vertical divergence in the NH model.
!      18 SEP 2002: C.MOUSSY - Surface pressure and its derivatives
!      31-01-03 P.Smolikova : variable d4 in 2tl PC NH
!      25-02-03 J.Vivoda : corrected test for PC-scheme
!      Modified 2003-07-17 C. Fischer - psvdauxt0* come from pgmv
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        JM.Audoin     20-jan-2004 reactive Tendency surface pressure
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTC 
INTEGER(KIND=JPIM),INTENT(IN)    :: KENDC 
INTEGER(KIND=JPIM)               :: KPCT ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPN3Y 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPNRR 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPNGL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPNGM 
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPNWW 
LOGICAL           ,INTENT(IN)    :: LDLNHSITER 
LOGICAL           ,INTENT(IN)    :: LDLADNMI 
LOGICAL           ,INTENT(IN)    :: LDLDIAB 
LOGICAL           ,INTENT(IN)    :: LDLLSTEP 
LOGICAL           ,INTENT(IN)    :: LDLNHSFIRST 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PD3Y0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRRED0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHL(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGPHM(NPROMNH,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWW0(NPROMNH,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQS(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGP1(NPROMM,NGPP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGP(NPROMA,NGP) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGPNH(NPROMA,NFGPNH) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS)
CHARACTER(LEN=7)  ,INTENT(IN)    :: CDLOCK 
! * geographical quantities.
! * t quantities.
! * surface quantities.
! * grid-point buffers.
! * INPUT/OUTPUT:
! * INPUT-TEST:
!     ------------------------------------------------------------------

LOGICAL    :: LLPC_CORRECTOR

INTEGER(KIND=JPIM) :: IFLAG, ISTEP, JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

#include "abor1.intfb.h"
#include "gpmpfc.intfb.h"
#include "gptfp.intfb.h"
#include "wrphtrsf.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('CPG_END',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'CPG_END') CALL ABOR1('CPG_END: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*    2.    SURFACE FIELDS TIMESTEPPING.
!           ----------------------------

! NO TIME-STEPPING FOR SURFACE FIELDS IF ADIABATIC CALL OR NNMI ITERATION OR
! NHS ITERATION.

IF ((.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER) &
   & .AND.(CDCONF /= 'M').AND.(CDCONF /= 'X').AND.LDLDIAB) THEN  
  CALL GPTFP(KST,KEND,PGP(1,MGP9),PGP(1,MGP0),PGP1)
ENDIF

IF ((LTRAJPS).AND.(NSTEP == (NSTOP-1))&
   & .AND.(.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER)) THEN  
  ISTEP=NSTEP+1
  IF (LTWOTL) THEN
    CALL WRPHTRSF(ISTEP,KST,KEND,KSTGLO,KPCT,NG2DS5,&
     & PQS,PGP(1,MTRENU0),PGP(1,MFSNNU0))  
  ELSE
    CALL WRPHTRSF(ISTEP,KST,KEND,KSTGLO,KPCT,NG2DS5,&
     & PQS,PGP(1,MTRENU9),PGP(1,MFSNNU9))  
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    3.    DIVIDE BY MAPPING FACTOR.
!           -------------------------

IF ((.NOT.LAGPHY).AND.(.NOT.LDLADNMI)) THEN
  IFLAG=1
  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   & LDLNHSITER,KST,KEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   & PGMV(1,1,YT0%MU),PGMV(1,1,YT0%MV),PGMV(1,1,YT0%MDIV),&
   & PGMV(1,1,YT0%MTL),PGMV(1,1,YT0%MTM),&
   & PGMV(1,1,YT0%MSPDL),PGMV(1,1,YT0%MSPDM),&
   & PGMV(1,1,YT0%MSVDL),PGMV(1,1,YT0%MSVDM),PGMV(1,1,YAUX%MSVDAUXL),PGMV(1,1,YAUX%MSVDAUXM),&
   & PGMV(1,1,YT9%MU)   ,PGMV(1,1,YT9%MV)   ,PGMV(1,1,YT9%MDIV),&
   & PGMV(1,1,YT9%MTL)  ,PGMV(1,1,YT9%MTM)  ,PGMV(1,1,YT9%MSPDL),&
   & PGMV(1,1,YT9%MSPDM),PGMV(1,1,YT9%MSVDL),PGMV(1,1,YT9%MSVDM),&
   & PGMV(1,1,YT0%MUL),PGMV(1,1,YT0%MVL),PGMV(1,1,YT0%MVOR),&
   & PGMV(1,1,YT9%MUL),PGMV(1,1,YT9%MVL),PGMV(1,1,YT9%MVOR),&
   & PGFL,&
   ! --- INPUT-TEST ----------------------------------------------------
   & 'GPMPFC')  
ENDIF
!     ------------------------------------------------------------------

!*    6.    SURFACE PRESSURE AND ITS DERIVATIVES.
!           -------------------------------------

IF (LTWOTL.AND.LTENC) THEN
! CALL ABOR1('CPG_END : THIS MAY NOT BE CORRECT SPT9 ARRAYS /GFL')
  PGMVS(KST:KEND,YT9%MSP)=PGMVS(KST:KEND,YT0%MSP)
  PGMVS(KST:KEND,YT9%MSPL)=PGMVS(KST:KEND,YT0%MSPL)
  PGMVS(KST:KEND,YT9%MSPM)=PGMVS(KST:KEND,YT0%MSPM)
ENDIF

!     ------------------------------------------------------------------

!*    5.    "WRITE" TO WORK FILES.
!           ----------------------

LLPC_CORRECTOR = LPC_FULL.AND.NCURRENT_ITER>0

IF(((.NOT.LDLLSTEP).AND.(.NOT.LDLNHSITER).AND..NOT.LLPC_CORRECTOR) &
   & .OR.(LFULLIMP.AND.(CDCONF /= 'T')) &
   & .OR.(LPC_FULL .AND.(CDCONF /= 'S')))&
   & THEN  

  IF( (LPC_FULL.AND.LPC_XIDT).AND.CDCONF /= 'S' )THEN
    ! JV store M(t-dt) 
    CALL SC2WRG(GPNHBUF,KPCT,KSTGLO,KSTC,KENDC,PGPNH)
  ENDIF
ENDIF

IF(.NOT.(LFULLIMP.AND.CDCONF == 'T').AND..NOT.(LPC_FULL.AND.CDCONF=='S'))THEN
  IF ((LDLDIAB.OR.LSPHLC.OR.LSIMPH).AND.(.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER))&
     & THEN  
    IF ((CDCONF /= 'M').AND.(CDCONF /= 'X')) THEN
      CALL SC2WRG(GPPBUF,KPCT,KSTGLO,KSTC,KENDC,PGP)
    ENDIF
  ENDIF
ELSE
  IF (LDLDIAB.OR.LSPHLC.OR.LSIMPH.AND.(.NOT.LDLNHSITER)) THEN
    CALL SC2WRG(GPPBUF,KPCT,KSTGLO,KSTC,KENDC,PGP)
  ENDIF
ENDIF

!*  Save the intermediate "strangers" for the corrective NHS
!   iteration, if needed.

IF(LDLNHSFIRST.AND.(LPC_OLD.AND.LNHDYN)) THEN
  IF(.NOT.LSLAG)THEN
    DO JLEV=1,NFLEVG
      PGPNH(KST:KEND,KGPN3Y+JLEV-1)=PD3Y0 (KST:KEND,JLEV  )
    ENDDO
  ENDIF
  DO JLEV=1,NFLEVG
    PGPNH(KST:KEND,KGPNRR+JLEV-1)=PRRED0(KST:KEND,JLEV  )
    PGPNH(KST:KEND,KGPNGL+JLEV-1)=PGPHL (KST:KEND,JLEV-1)
    PGPNH(KST:KEND,KGPNGM+JLEV-1)=PGPHM (KST:KEND,JLEV-1)
    PGPNH(KST:KEND,KGPNWW+JLEV-1)=PWW0  (KST:KEND,JLEV  )
  ENDDO
  CALL SC2WRG(GPNHBUF,KPCT,KSTGLO,KSTC,KENDC,PGPNH)
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPG_END',1,ZHOOK_HANDLE)
END SUBROUTINE CPG_END
