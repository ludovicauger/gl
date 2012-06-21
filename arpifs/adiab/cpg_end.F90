SUBROUTINE CPG_END( &
!---------------------------------------------------------------------
! - INPUT .
 & CDCONF, &
 & KST,KEND,KSTC,KENDC,KPCT,KSTGLO, &
 & KGPN3Y,KGPNRR,KGPNGL,KGPNGM,KGPNWW, &
 & LDLNHSITER,LDFULLIMP,LDLADNMI,LDLDIAB,LDLLSTEP,LDLNHSFIRST, &
 & PGM, &
 & PTT0,PQT0,PO3T0,PLT0,PIT0,PAT0,PSVT0, &
 & PSPDT0,PSVDT0,PSVDAUXT0,PSPT0,PZSPT0, &
 & PSPT0L,PSPT0M, &
 & PD3Y0,PRRED0,PGPHL,PGPHM,PWW0, &
 & PQS, &
 & PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PSVT9, &
 & PSPDT9,PSVDT9,PSVDAUXT9,PSPT9,PZSPT9, &
 & PVCASRS9F, &
 & PEDOTT9,PUNLT9,PVNLT9,PTNLT9,PSPNLT9,PSPDNLT9,PVWVNLT9,PYNLT9,PNHXT9, &
 & PCUNLT9 ,PCVNLT9 ,PCTNLT9 ,PCSPNLT9 ,PCSPDNLT9 ,PCVWVNLT9 ,PCSVDAUXT9, &
 & PGP1, &
!---------------------------------------------------------------------
! - INPUT/OUTPUT .
 & PUT0,PVT0, &
 & PDIVT0,PVORT0, &
 & PUT0L,PVT0L,PTT0L,PTT0M,PQT0L,PQT0M,PO3T0L,PO3T0M, &
 & PLT0L,PLT0M,PIT0L,PIT0M,PSVT0L,PSVT0M, &
 & PSPDT0L,PSPDT0M,PSVDT0L,PSVDT0M,PSVDAUXT0L,PSVDAUXT0M, &
 & PUT9,PVT9, &
 & PDIVT9,PVORT9, &
 & PUT9L,PVT9L,PTT9L,PTT9M,PSPDT9L,PSPDT9M,PSVDT9L,PSVDT9M,PSPT9L,PSPT9M, &
 & PB2,PGP,PGPNH, &
!---------------------------------------------------------------------
! - INPUT-TEST .
 & CDLOCK)


#include "tsmbkind.h"

USE YOMDYN  , ONLY : NCURRENT_ITER
USE PTRSLB2  , ONLY : MSLB2U9  ,MSLB2V9  ,MSLB2T9  ,MSLB2Q9  ,&
            &MSLB2O39 ,MSLB2L9  ,MSLB2I9  ,MSLB2A9  ,MSLB2SP9
USE PTRGP0   , ONLY : MGP0     ,MFSNNU0  ,MTRENU0
USE PTRGP9   , ONLY : MGP9     ,MFSNNU9  ,MTRENU9
USE YOMSIMPHL, ONLY : LSIMPH   ,LTRAJPS
USE YOMCT3   , ONLY : NSTEP
USE YOMCT0   , ONLY : NSTOP    ,LSLAG    ,LTWOTL   ,LNHDYN    ,LVERCOR ,&
            &LPC_OLD  ,LPC_FULL ,LPC_XIDT, LTENC
USE YOMIOP   , ONLY : NG2DS5
USE YOEPHY   , ONLY : LAGPHY
USE YOPHLC   , ONLY : LSPHLC
USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,NPROMNH   ,&
            &NPROMM   ,NFGPNH  ,NPROMVC  ,NSLEVW
USE YOMGPPB  , ONLY : GPPBUF
USE YEMGNHB  , ONLY : GPNHBUF
USE YOMDPHY  , ONLY : NGP      ,NGPP
USE YOMSC2   , ONLY : NFLDSLB2
USE YOMFIMP  , ONLY : MSLB2UP9,MSLB2VP9,MSLB2TP9,MSLB2QP9,MSLB2LP9, &
           & MSLB2IP9,MSLB2AP9,MSLB2O3P9,MSLB2SPP9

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
!        LDFULLIMP : .T.: predictor-corrector timestepping activated.
!        LDLADNMI  : .T. if adiabatic NNMI iteration.
!        LDLDIAB   : .T. if complete physics is activated.
!        LDLLSTEP  : .T. if last time-step?
!        LDLNHSFIRST: .T. if initial predictive step in the case of NHS
!                    iterations to come afterwards.
!        PGM       : mapping factor.
!        PTT0      : temperature "T" at time t.
!        PQT0      : humidity "q" at t.
!        PO3T0     : ozon mixing ratio "O3" at t.
!        PLT0      : liquid water "ql" at t.
!        PIT0      : ice "qi" at t.
!        PAT0      : cloud fraction "qa" at t.
!        PSVT0     : passive scalars at t.
!        PSPDT0    : NH variable "P" at time t.
!        PSVDT0    : NH variable "d" at time t.
!        PSVDAUXT0 : auxiliary NH variable "d3" at time t (if NVDVAR=4).
!        PSPT0     : "ln(prehyds)" at t.
!        PZSPT0    : the same as PSPT0.
!        PSPT0L    : zonal component of
!                    "vnabla' ln(prehyds)" at t (reduced gradient).
!        PSPT0M    : meridian component of
!                    "vnabla' ln(prehyds)" at t (reduced gradient).
!        PD3Y0     : term 'Y' at t.
!        PRRED0    : reduced gas constant by (1.+Prond) in NH at t.
!        PGPHL     : semi-reduced zonal component of "gz" gradient
!                    on interlayers.
!        PGPHM     : semi-reduced meridian component of "gz" gradient
!                    on interlayers.
!        PWW0      : weights to compute (U,V) on interlayers.
!        PQS       : specific humidity at surface level.
!        PTT9      : temperature at t-dt.
!        PQT9      : humidity at t-dt.
!        PO3T9     : ozon mixing ratio at t-dt.
!        PLT9      : liquid water at t-dt.
!        PIT9      : ice at t-dt.
!        PAT9      : cloud fraction at t-dt.
!        PSVT9     : passive scalars at t-dt.
!        PSPDT9    : NH variable "P" at t-dt.
!        PSVDT9    : NH variable "d" at t-dt.
!        PSVDAUXT9 : auxiliary NH variable "d3" at t-dt (if NVDVAR=4).
!        PSPT9     : "ln(prehyds)" at t-dt.
!        PZSPT9    : the same as PSPT9.
!        PVCASRS9F : "a/rs" on layers at t-dt.
!        PEDOTT9   : "etadot" at t-dt.
!        PUNLT9    : nonlinear term in U-equn at t-dt. (predictor)
!        PVNLT9    : nonlinear term in V-equn at t-dt. (predictor)
!        PTNLT9    : nonlinear term in T-equn at t-dt. (predictor)
!        PSPNLT9   : nonlinear term in ps-equn at t-dt. (predictor)
!        PSPDNLT9  : nonlinear term in "P"-equn at t-dt. (predictor)
!        PVWVNLT9  : nonlinear term in "vwv"-equn at t-dt. (predictor)

!        PCUNLT9   : nonlinear term in U-equn at t. (corrector)
!        PCVNLT9   : nonlinear term in V-equn at t. (corrector)
!        PCTNLT9   : nonlinear term in T-equn at t. (corrector)
!        PCSPDNLT9 : nonlinear term in "P"-equn at t. (corrector)
!        PCVWVNLT9 : nonlinear term in "vwv"-equn at t. (corrector)
!        PCSVDAUXT9: term d3+X-d4 at t used if d4 in NH. (corrector)
!        PCSPNLT9  : nonlinear term in continuity-equn at t (corrector)

!        PYNLT9    : nonlinear term in Y-corr. s.-i. at t-dt.
!        PNHXT9    : term X at time t-dt for extrapolations if d4 in NH.
!        PGP1      : grid-point surface fields at t+dt.

!     INPUT/OUTPUT:
!     -------------
!        --- wind, div, vor, derivatives:                                   --
!        --- the following comments are valid as input                      --
!        --- as output, contain reduced variables (reduced gradient vnabla' --
!        --- for derivatives)                                               --
!        PUT0      : zonal wind time t on layers.
!        PVT0      : meridian wind time t on layers.
!        PDIVT0    : divergence at t.
!        PVORT0    : vorticity at t.
!        PUT0L     : zonal component of "rssavnabla U-wind" at t.
!        PVT0L     : zonal component of "rssavnabla V-wind" at t.
!        PTT0L     : zonal component of "rssavnabla T" at t.
!        PTT0M     : meridian component of "rssavnabla T" at t.
!        PQT0L     : zonal component of "rssavnabla q" at t.
!        PQT0M     : meridian component of "rssavnabla q" at t.
!        PO3T0L    : zonal component of "rssavnabla O3" at t.
!        PO3T0M    : meridian component of "rssavnabla O3" at t.
!        PLT0L     : zonal component of "rssavnabla ql" at t.
!        PLT0M     : meridian component of "rssavnabla ql" at t.
!        PIT0L     : zonal component of "rssavnabla qi" at t.
!        PIT0M     : meridian component of "rssavnabla qi" at t.
!        PSVT0L    : zonal component of "rssavnabla 'pass scal'" at t.
!        PSVT0M    : meridian component of "rssavnabla 'pass scal'" at t.
!        PSPDT0L   : zonal component of "rssavnabla P" at t (NH).
!        PSPDT0M   : meridian component of "rssavnabla P" at t (NH).
!        PSVDT0L   : zonal component of "rssavnabla d" at t (NH).
!        PSVDT0M   : meridian component of "rssavnabla d" at t (NH).
!        PSVDAUXT0L: zonal component of "rssavnabla d3" at t (NH).
!        PSVDAUXT0M: meridian component of "rssavnabla d3" at t (NH).
!        PUT9      : zonal wind time t-dt on layers.
!        PVT9      : meridian wind time t-dt on layers.
!        PDIVT9    : divergence at t-dt.
!        PVORT9    : vorticity at t-dt.
!        PUT9L     : zonal component of "rssavnabla U-wind" at t-dt.
!        PVT9L     : zonal component of "rssavnabla V-wind" at t-dt.
!        PTT9L     : zonal component of "rssavnabla T" at t-dt.
!        PTT9M     : meridian component of "rssavnabla T" at t-dt.
!        PSPDT9L   : zonal component of "rssavnabla P" at t-dt (NH).
!        PSPDT9M   : meridian component of "rssavnabla P" at t-dt (NH).
!        PSVDT9L   : zonal component of "rssavnabla d" at t-dt (NH).
!        PSVDT9M   : meridian component of "rssavnabla d" at t-dt (NH).
!        PSPT9L    : zonal component of
!                    "vnabla' ln(prehyds)" at t-dt (reduced gradient).
!        PSPT9M    : meridian component of
!                    "vnabla' ln(prehyds)" at t-dt (reduced gradient).
!        ----------------------------------------------------------------------
!        PB2       : "SLB2" buffer.
!        PGP       : surface fields.
!        PGPNH     : buffer containing some fields used only in the NH model.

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
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * INPUT:
CHARACTER*1,INTENT(IN):: CDCONF
INTEGER_M,INTENT(IN)  :: KST
INTEGER_M,INTENT(IN)  :: KEND
INTEGER_M,INTENT(IN)  :: KSTC
INTEGER_M,INTENT(IN)  :: KENDC
INTEGER_M,INTENT(IN)  :: KPCT
INTEGER_M,INTENT(IN)  :: KSTGLO
INTEGER_M,INTENT(IN)  :: KGPN3Y
INTEGER_M,INTENT(IN)  :: KGPNRR
INTEGER_M,INTENT(IN)  :: KGPNGL
INTEGER_M,INTENT(IN)  :: KGPNGM
INTEGER_M,INTENT(IN)  :: KGPNWW
LOGICAL,INTENT(IN)    :: LDLNHSITER
LOGICAL,INTENT(IN)    :: LDFULLIMP
LOGICAL,INTENT(IN)    :: LDLADNMI
LOGICAL,INTENT(IN)    :: LDLDIAB
LOGICAL,INTENT(IN)    :: LDLLSTEP
LOGICAL,INTENT(IN)    :: LDLNHSFIRST
! * geographical quantities.
REAL_B,INTENT(IN)     :: PGM(NPROMA)
! * t quantities.
REAL_B,INTENT(IN)     :: PTT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PO3T0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PIT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PAT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSVT0(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN)     :: PSPDT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSVDT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSVDAUXT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSPT0(NPROMA)
REAL_B,INTENT(IN)     :: PZSPT0(NPROMA)
REAL_B,INTENT(IN)     :: PSPT0L(NPROMA)
REAL_B,INTENT(IN)     :: PSPT0M(NPROMA)
REAL_B,INTENT(IN)     :: PD3Y0(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PRRED0(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PGPHL(NPROMNH,0:NFLEVG)
REAL_B,INTENT(IN)     :: PGPHM(NPROMNH,0:NFLEVG)
REAL_B,INTENT(IN)     :: PWW0(NPROMNH,NFLEVG)
! * surface quantities.
REAL_B,INTENT(IN)     :: PQS(NPROMA)
! * t-dt quantities.
REAL_B,INTENT(IN)     :: PTT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PQT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PO3T9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PLT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PIT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PAT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSVT9(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN)     :: PSPDT9(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PSVDT9(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PSVDAUXT9(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PZSPT9(NPROMA)
REAL_B,INTENT(IN)     :: PVCASRS9F(NPROMVC,NFLEVG)
! * additional quantities to be saved for the following time-step
!   (for example non-linear terms for the SL2TL scheme).
REAL_B,INTENT(IN)     :: PEDOTT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PUNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PTNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PSPNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN)     :: PVWVNLT9(NPROMNH,NSLEVW:NFLEVG)
REAL_B,INTENT(IN)     :: PSPDNLT9(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PYNLT9(NPROMNH,NFLEVG)
REAL_B,INTENT(IN)     :: PNHXT9(NPROMNH,NFLEVG)

REAL_B,INTENT(INOUT) ::  PCUNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCVNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCTNLT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCSPDNLT9(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCVWVNLT9(NPROMNH,NSLEVW:NFLEVG)
REAL_B,INTENT(INOUT) ::  PCSVDAUXT9(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT) ::  PCSPNLT9(NPROMA,NFLEVG)

! * grid-point buffers.
REAL_B,INTENT(IN)     :: PGP1(NPROMM,NGPP)

! * INPUT/OUTPUT:
! * t quantities.
REAL_B,INTENT(INOUT)  :: PUT0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVT0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PDIVT0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVORT0(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PUT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PQT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PQT0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PO3T0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PO3T0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PLT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PLT0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PIT0L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PIT0M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVT0L(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(INOUT)  :: PSVT0M(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(INOUT)  :: PSPDT0L(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPDT0M(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVDT0L(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVDT0M(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVDAUXT0L(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVDAUXT0M(NPROMNH,NFLEVG)
! * t-dt quantities.
REAL_B,INTENT(INOUT)  :: PUT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PDIVT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVORT9(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PUT9L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PVT9L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT9L(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PTT9M(NPROMA,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPDT9L(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPDT9M(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVDT9L(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSVDT9M(NPROMNH,NFLEVG)
REAL_B,INTENT(INOUT)  :: PSPT9(NPROMA)
REAL_B,INTENT(INOUT)  :: PSPT9L(NPROMA)
REAL_B,INTENT(INOUT)  :: PSPT9M(NPROMA)
! * grid-point buffers.
REAL_B,INTENT(INOUT)  :: PB2(NPROMA,NFLDSLB2)
REAL_B,INTENT(INOUT)  :: PGP(NPROMA,NGP)
REAL_B,INTENT(INOUT)  :: PGPNH(NPROMA,NFGPNH)

! * INPUT-TEST:
CHARACTER*7,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL LOGICAL SCALARS:
LOGICAL    :: LLPC_CORRECTOR

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IFLAG, ISTEP, JLEV

!     ------------------------------------------------------------------

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'CPG_END') CALL ABOR1('CPG_END: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*    1.    SAVE DATA IN BUFFER "PB2".
!           --------------------------

IF((LDFULLIMP.AND.CDCONF == 'T').OR.(LPC_FULL.AND.CDCONF=='S'))THEN

! * Save 0 buffers.

  CALL GPINISLB9(KST,KEND,LDLADNMI,LDLNHSITER &
   &,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PAT0,PSPT0 &
   &,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PSPT9 &
   &,PB2(1,MSLB2UP9) ,PB2(1,MSLB2VP9) ,PB2(1,MSLB2TP9) &
   &,PB2(1,MSLB2QP9) ,PB2(1,MSLB2O3P9),PB2(1,MSLB2LP9) &
   &,PB2(1,MSLB2IP9) ,PB2(1,MSLB2AP9) ,PB2(1,MSLB2SPP9) &
   & )

! * Save 9 buffers containing t in all cases.

  CALL GPINISLB9(KST,KEND,LDLADNMI,LDLNHSITER &
   &,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PZSPT9 &
   &,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PZSPT9 &
   &,PB2(1,MSLB2U9),PB2(1,MSLB2V9),PB2(1,MSLB2T9) &
   &,PB2(1,MSLB2Q9),PB2(1,MSLB2O39),PB2(1,MSLB2L9) &
   &,PB2(1,MSLB2I9),PB2(1,MSLB2A9),PB2(1,MSLB2SP9) &
   &)

ELSE

! * Save 0 buffers containing t for SL2TL;
!   save 9 buffers containing t-dt for SL3TL and EUL.

  CALL GPINISLB9(KST,KEND,LDLADNMI,LDLNHSITER &
   &,PUT0,PVT0,PTT0,PQT0,PO3T0,PLT0,PIT0,PAT0,PZSPT0 &
   &,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PZSPT9 &
   &,PB2(1,MSLB2U9),PB2(1,MSLB2V9),PB2(1,MSLB2T9) &
   &,PB2(1,MSLB2Q9),PB2(1,MSLB2O39),PB2(1,MSLB2L9) &
   &,PB2(1,MSLB2I9),PB2(1,MSLB2A9),PB2(1,MSLB2SP9) &
   &)

ENDIF

!     ------------------------------------------------------------------

!*    2.    SURFACE FIELDS TIMESTEPPING.
!           ----------------------------

! NO TIME-STEPPING FOR SURFACE FIELDS IF ADIABATIC CALL OR NNMI ITERATION OR
! NHS ITERATION.

IF ((.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER) &
 &.AND.(CDCONF /= 'M').AND.(CDCONF /= 'X').AND.LDLDIAB) THEN
  CALL GPTFP(KST,KEND,PGP(1,MGP9),PGP(1,MGP0),PGP1)
ENDIF

IF ((LTRAJPS).AND.(NSTEP == (NSTOP-1))&
 &.AND.(.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER)) THEN
  ISTEP=NSTEP+1
  IF (LTWOTL) THEN
    CALL WRPHTRSF(ISTEP,KST,KEND,KSTGLO,KPCT,NG2DS5,&
     &PQS,PGP(1,MTRENU0),PGP(1,MFSNNU0))
  ELSE
    CALL WRPHTRSF(ISTEP,KST,KEND,KSTGLO,KPCT,NG2DS5,&
     &PQS,PGP(1,MTRENU9),PGP(1,MFSNNU9))
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*    3.    DIVIDE BY MAPPING FACTOR.
!           -------------------------

IF ((.NOT.LAGPHY).AND.(.NOT.LDLADNMI)) THEN
  IFLAG=1
  CALL GPMPFC(&
   ! --- INPUT ---------------------------------------------------------
   &LDLNHSITER,KST,KEND,IFLAG,PGM,&
   ! --- INPUT/OUTPUT --------------------------------------------------
   &PUT0,PVT0,PDIVT0,PTT0L,PTT0M,PSPDT0L,PSPDT0M,&
   &PSVDT0L,PSVDT0M,PSVDAUXT0L,PSVDAUXT0M,&
   &PUT9,PVT9,PDIVT9,PTT9L,PTT9M,PSPDT9L,PSPDT9M,PSVDT9L,PSVDT9M,&
   &PUT0L,PVT0L,PVORT0,PQT0L,PQT0M,PO3T0L,PO3T0M,PLT0L,PLT0M,&
   &PIT0L,PIT0M,PSVT0L,PSVT0M,&
   &PVORT9,PUT9L,PVT9L,&
   ! --- INPUT-TEST ----------------------------------------------------
   &'GPMPFC')
ENDIF

!     ------------------------------------------------------------------

!*    4.    TIME FILTER (PART 1).
!           ---------------------

! switch off time filter at T if NHS iteration is on

IF(.NOT.(LDFULLIMP.AND.CDCONF.EQ.'T').AND..NOT.(LPC_FULL.AND.CDCONF=='S'))THEN
  IF (.NOT.LDLNHSITER) THEN
    CALL GPTF1(&
     ! --- INPUT ---------------------------------------------------------
     &LDFULLIMP,KST,KEND,LDLLSTEP,&
     ! --- INPUT for P.T0.; INPUT/OUTPUT for P.T9. -----------------------
     &PUT0,PVT0,PTT0,PQT0,PO3T0,PDIVT0,PTT0L,PTT0M,PSVT0,PSPT0,PSPT0L,&
     &PSPT0M,PLT0,PIT0,PAT0,PSPDT0,PSVDT0,PSVDAUXT0,&
     &PSPDT0L,PSVDT0L,PSPDT0M,PSVDT0M,&
     &PUT9,PVT9,PTT9,PQT9,PO3T9,PDIVT9,PTT9L,PTT9M,PSVT9,PSPT9,&
     &PSPT9L,PSPT9M,PLT9,PIT9,PAT9,PSPDT9,PSVDT9,PSVDAUXT9,&
     &PSPDT9L,PSVDT9L,PSPDT9M,PSVDT9M,&
     &PVORT0,PUT0L,PVT0L,PVORT9,PUT9L,PVT9L,&
     ! --- INPUT-TEST ----------------------------------------------------
     &'GPTF1')
  ENDIF
ENDIF


!     ------------------------------------------------------------------

!*    6.    SURFACE PRESSURE AND ITS DERIVATIVES.
!           -------------------------------------

IF (LTWOTL.AND.LTENC) THEN
        PSPT9=PSPT0
        PSPT9L=PSPT0L
        PSPT9M=PSPT0M
ENDIF        

!     ------------------------------------------------------------------

!*    5.    WRITE TO WORK FILES.
!           --------------------

LLPC_CORRECTOR = LPC_FULL.AND.NCURRENT_ITER>0

IF(((.NOT.LDLLSTEP).AND.(.NOT.LDLNHSITER).AND..NOT.LLPC_CORRECTOR) &
  &.OR.(LDFULLIMP.AND.(CDCONF.NE.'T')) &
  &.OR.(LPC_FULL .AND.(CDCONF.NE.'S')))&
 &THEN

  CALL SC2WRT9(LDFULLIMP,LVERCOR,KSTC,KENDC,KSTGLO &
   &,PDIVT9,PUT9,PVT9,PTT9,PQT9,PO3T9,PLT9,PIT9,PAT9,PSVT9,PSPT9 &
   &,PTT9L,PTT9M,PSPT9L,PSPT9M &
   &,PSPDT9,PSVDT9,PSVDAUXT9,PSPDT9L,PSVDT9L,PSPDT9M,PSVDT9M &
   &,PEDOTT9,PVCASRS9F,PUNLT9,PVNLT9,PTNLT9,PSPNLT9,PVWVNLT9,PSPDNLT9,PYNLT9 &
   &,PCUNLT9 ,PCVNLT9 ,PCTNLT9 ,PCSPNLT9 ,PCSPDNLT9 ,PCVWVNLT9 ,PCSVDAUXT9  &
   &,PVORT9,PUT9L,PVT9L,PNHXT9 &
   &,'SC2WRT9')

  IF( (LPC_FULL.AND.LPC_XIDT).AND.CDCONF.NE.'S' )THEN
    ! JV store M(t-dt) 
    CALL SC2WRG(GPNHBUF,KPCT,KSTGLO,KSTC,KENDC,PGPNH)
  ENDIF
ENDIF


IF(.NOT.(LDFULLIMP.AND.CDCONF.EQ.'T').AND..NOT.(LPC_FULL.AND.CDCONF=='S'))THEN
  IF ((LDLDIAB.OR.LSPHLC.OR.LSIMPH).AND.(.NOT.LDLADNMI).AND.(.NOT.LDLNHSITER))&
   &THEN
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

RETURN
END SUBROUTINE CPG_END
