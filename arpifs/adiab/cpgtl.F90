#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE CPGTL(&
 !---------------------------------------------------------------------
 ! - INPUT .
 & CDCONF,KGPCOMP,YDSL,&
 !---------------------------------------------------------------------
 ! - INPUT/OUTPUT .
 & PGMV,PGMVS,&
 !---------------------------------------------------------------------
 ! - OUTPUT .
 & PB1,PB2,PGMVT1,PGMVT1S,PGFLT1, &
 !---------------------------------------------------------------------
 ! - TRAJECTORY .
 & PB15,PGMV5,PGMV5S)

!**** *CPGTL* - Tan. lin. grid point calculations.

!     Purpose.
!     --------
!           Tan. lin. grid point calculations.

!**   Interface.
!     ----------
!        *CALL* *CPGTL(...)*

!        Explicit arguments :
!        --------------------

!      INPUT:
!      ------
!       CDCONF         : configuration of work
!       KGPCOMP        : total number of grid points:
!                        ndglg*ndlon in global / ndguxg*ndlon in LAM
!                        used for model computations.
!       YDSL           : SL_STRUCT definition

!      INPUT/OUTPUT:
!      -------------
!       PGMV           : upper air GMV variables at t and t-dt.
!       PGMVS          : surface GMV variables at t and t-dt.

!      OUTPUT:
!      -------
!       PB1            : "SLBUF1" buffer for interpolations in SL scheme.
!       PB2            : "SLBUF2" buffer.
!       PGMVT1         : upper air GMV variables buffer.
!       PGMVT1S        : surface GMV variables buffer.
!       PGFLT1         : GFL variables buffer.

!      TRAJECTORY:
!      -----------
!       PB15           : "SLBUF15" buffer.
!       PGMV5          : upper air GMV variables at t and t-dt.
!       PGMV5S         : surface GMV variables at t and t-dt.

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
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original     : 88-02-04

! Modifications
! -------------
!   Modified 01-01-29 by C. Temperton: call to RDSLTRAJ (for LSPRT=.T.)
!   Modified 01-02-07 K. Yessad and F. Bouyssel:
!    - adapt MF_PHYSTL to SL2TL + cleaning of MF_PHYSTL.
!   Modified 01-07-11 by K. YESSAD: relaxation of thin layer hyp for SL2TL.
!   Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!   R. El Khatib : 01-08-07 Pruning options
!   J.Vivoda 03-2002 interface to SC2...9 routines
!   Modified 03-2002  J.Vivoda : PC schemes for NH dynamics (LPC_XXXX keys)
!   Modified 02-07-09 by C. Fischer and K. Yessad (as supervisor):
!          make code more modular and reorder operations (before splitting)
!   Modified 03-2002  J.Vivoda : PC schemes for NH dynamics (LPC_XXXX keys)
!   P.Smolikova 02-09-30 : interface to SC2...9 for d4 in NH
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   10-Jan-2004 M. Hamrud  CY28R1 Cleaning
!      Jan-2004 K. YESSAD  split GP_SPV into GP_SPV + GPMPFC_GMVS;
!                          remove ZSPT.. arrays and use PGMVS instead.
!      Jan-2004 K. YESSAD  make the code valid for any value of NFLSA.
!   09-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LLFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   06-Jul-2004 K. Yessad  Pointers of PTRGPPC are now computed in SUDIM2.
!      Jul-2004 K. Yessad  Modularization of CPGTL according to CPG.
!   17-Apr-2007 S. Ivatek-S Over dimensioning of ZGPNH and ZGPNH5 to NFGPNH+1,
!                          boundary checking problem if NFGPNH=0 bf
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Dec 2008): remove dummy CDLOCK + cleanings
!   F. Vana  13-Jan-2009: SLHDA and SLHDD0 for SLHD KAPPA
!   K. Yessad (Aug 2009): remove NTRSLTYPE/=2 cases
!   K. Yessad (Aug 2009): remove LPC_OLD in TL and AD codes.
!   K. Yessad (Nov 2009): cleanings, DT/Dt now pre-computed in CPG_GP_TL.
!   K. Yessad (Jan 2011): introduce INTDYN_MOD structures + cleanings.
!   O.Riviere (Feb 2011): add QL/QI in TL/AD.
!   G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!   G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
! End Modifications
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK    ,DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,NPROMM   ,NPROMNH  , &
 &                    NFGPPC   ,NGPBLKS
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN   ,LRETCFOU ,LPC_FULL
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TDT      ,NCURRENT_ITER      ,SLHDA    ,SLHDD0
USE YOMGC    , ONLY : YRGSGEOM ,YROROG
USE YOMGEM   , ONLY : YRCSGEOM ,NGPTOT   ,RSTRET
USE YOMMP    , ONLY : NFRSTLOFF
USE YOMSC2   , ONLY : NFLDSLB2 ,NFLDSLB1 ,NFLDSLB15
USE YOM_YGFL , ONLY : YGFL, YQ
USE YOMGFL   , ONLY : GFL      ,GFL5
USE YOMSIMPHL, ONLY : LSIMPH
USE SURFACE_FIELDS_MIX, ONLY : YSD_VFD   
USE YOMGMV   , ONLY : NDIMGMV  ,NDIMGMVS ,YT0,YT9,YT5,YT1
USE INTDYN_MOD,ONLY : YYTTND   ,YYTHW5   ,YYTCTY5  ,YYTCTY0  ,&
 & YYTXYBDER5,YYTRCP5  ,YYTRCP95 ,YYTRCP0  ,YYTRCP9  ,&
 & YYTXYB0  ,YYTXYB5  ,YYTXYB9  ,YYTXYB95 ,YYTGMVT95,YYTGFLT95
USE EINT_MOD , ONLY : SL_STRUCT

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPCOMP
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(NPROMA,NFLEVG,NDIMGMV,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(NPROMA,NDIMGMVS,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB1(YDSL%NASLB1,NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(NPROMA,NFLDSLB2,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVT1S(NPROMA,YT1%NDIMS,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB15(YDSL%NASLB1,NFLDSLB15)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV5S(NPROMA,YT5%NDIMS,NGPBLKS)

!     ------------------------------------------------------------------

! - semi-reduced derivatives of orography.
REAL(KIND=JPRB) :: ZOROGL(NPROMA)                   ! cf. POROGL in CPG5_GP.
REAL(KIND=JPRB) :: ZOROGM(NPROMA)                   ! cf. POROGM in CPG5_GP.
! - trajectory quantities at time t.
REAL(KIND=JPRB) :: ZPRE5(NPROMA,0:NFLEVG)           ! cf. PRE5 in CPG5_GP.
REAL(KIND=JPRB) :: ZPRE5F(NPROMA,NFLEVG)            ! cf. PRE5F in CPG5_GP.
REAL(KIND=JPRB) :: ZPRE5L(NPROMA)                   ! cf. PRE5L in CPG5_GP.
REAL(KIND=JPRB) :: ZPRE5M(NPROMA)                   ! cf. PRE5M in CPG5_GP.
REAL(KIND=JPRB) :: ZRPREF5(NPROMA,NFLEVG)           ! cf. PRPREF5 in CPG5_GP.
REAL(KIND=JPRB) :: ZRT5(NPROMA,NFLEVG)              ! cf. PRT5 in CPG5_GP.
REAL(KIND=JPRB) :: ZRT5L(NPROMA,NFLEVG)             ! cf. PRT5L in CPG5_GP.
REAL(KIND=JPRB) :: ZRT5M(NPROMA,NFLEVG)             ! cf. PRT5M in CPG5_GP.
REAL(KIND=JPRB) :: ZXYB5(NPROMA,NFLEVG,YYTXYB5%NDIM) ! cf. PXYB5 in CPG5_GP.
REAL(KIND=JPRB) :: ZRRED5(NPROMNH,NFLEVG)           ! cf. PRRED5 in CPG5_GP.
REAL(KIND=JPRB) :: ZUVH5(NPROMNH,0:NFLEVG,YYTHW5%NDIM) ! cf. PUVH5 in CPG5_GP.
REAL(KIND=JPRB) :: ZRCP5(NPROMA,NFLEVG,YYTRCP5%NDIM)   ! cf. PRCP5 in CPG5_GP.
REAL(KIND=JPRB) :: ZPHI5(NPROMA,0:NFLEVG)           ! cf. PHI5 in CPG5_GP.
REAL(KIND=JPRB) :: ZPHIF5(NPROMA,NFLEVG)            ! cf. PHIF5 in CPG5_GP.
REAL(KIND=JPRB) :: ZCTY5(NPROMA,0:NFLEVG,YYTCTY5%NDIM) ! cf. PCTY5 in CPG5_GP.
REAL(KIND=JPRB) :: ZSD_VF5(NPROMA,YSD_VFD%NDIM5)    ! Surface traj (VARSF)
REAL(KIND=JPRB) :: ZQCHA5L(NPROMNH,NFLEVG)          ! cf. PQCHA5L in CPG5_GP.
REAL(KIND=JPRB) :: ZQCHA5M(NPROMNH,NFLEVG)          ! cf. PQCHA5M in CPG5_GP.
REAL(KIND=JPRB) :: ZXYBDER5(NPROMA,NFLEVG,YYTXYBDER5%NDIM) ! cf. PXYBDER5 in CPG5_GP.
REAL(KIND=JPRB) :: ZRNHPPI5(NPROMA,NFLEVG)          ! cf. PRNHPPI5 in CPG5_GP.
REAL(KIND=JPRB) :: ZPHI5FL(NPROMA,NFLEVG)           ! cf. PHI5FL in CPG5_GP.
REAL(KIND=JPRB) :: ZPHI5FM(NPROMA,NFLEVG)           ! cf. PHI5FM in CPG5_GP.
REAL(KIND=JPRB) :: ZNH15L(NPROMA,NFLEVG)            ! cf. PNH15L in CPG5_GP.
REAL(KIND=JPRB) :: ZNH15M(NPROMA,NFLEVG)            ! cf. PNH15M in CPG5_GP.
! - trajectory quantities at time t-dt.
REAL(KIND=JPRB),ALLOCATABLE :: ZPRE95(:,:)          ! cf. PRE95 in CPG5_GP.
REAL(KIND=JPRB),ALLOCATABLE :: ZPRE95F(:,:)         ! cf. PRE95F in CPG5_GP.
REAL(KIND=JPRB),ALLOCATABLE :: ZXYB95(:,:,:)        ! cf. PXYB95 in CPG5_GP.
REAL(KIND=JPRB),ALLOCATABLE :: ZGFLT95(:,:,:)       ! cf. PGFLT95 in CPG5_GP.
REAL(KIND=JPRB),ALLOCATABLE :: ZGMVT95(:,:,:)       ! cf. PGMVT95 in CPG5_GP.
REAL(KIND=JPRB),ALLOCATABLE :: ZRCP95(:,:,:)        ! cf. PRCP95 in CPG5_GP.
REAL(KIND=JPRB),ALLOCATABLE :: ZPHI95(:,:)          ! cf. PHI95 in CPG5_GP.
REAL(KIND=JPRB),ALLOCATABLE :: ZPHIF95(:,:)         ! cf. PHIF95 in CPG5_GP.
REAL(KIND=JPRB),ALLOCATABLE :: ZRRED95(:,:)         ! cf. PRRED95 in CPG5_GP.
! - auxiliary quantities at time t.
REAL(KIND=JPRB) :: ZPRE0(NPROMA,0:NFLEVG)           ! cf. PRE0 in CPG_GP_TL.
REAL(KIND=JPRB) :: ZPRE0F(NPROMA,NFLEVG)            ! cf. PRE0F in CPG_GP_TL.
REAL(KIND=JPRB) :: ZPRE0L(NPROMA)                   ! cf. PRE0L in CPG_GP_TL.
REAL(KIND=JPRB) :: ZPRE0M(NPROMA)                   ! cf. PRE0M in CPG_GP_TL.
REAL(KIND=JPRB) :: ZRT0L(NPROMA,NFLEVG)             ! cf. PRT0L in CPG_GP_TL.
REAL(KIND=JPRB) :: ZRT0M(NPROMA,NFLEVG)             ! cf. PRT0M in CPG_GP_TL.
REAL(KIND=JPRB) :: ZXYB0(NPROMA,NFLEVG,YYTXYB0%NDIM) ! cf. PXYB0 in CPG_GP_TL.
REAL(KIND=JPRB) :: ZSGRTL(NPROMA,NFLEVG)            ! cf. PSGRTL in CPG_GP_TL.
REAL(KIND=JPRB) :: ZSGRTM(NPROMA,NFLEVG)            ! cf. PSGRTM in CPG_GP_TL.
!NYC-NH REAL(KIND=JPRB) :: ZUVH0(NPROMNH,0:NFLEVG,YYTHW0%NDIM) ! cf. PUVH0 in CPG_GP_TL.
REAL(KIND=JPRB) :: ZRCP0(NPROMA,NFLEVG,YYTRCP0%NDIM) ! cf. PRCP0 in CPG_GP_TL.
REAL(KIND=JPRB) :: ZPHI0(NPROMA,0:NFLEVG)           ! cf. PHI0 in CPG_GP_TL.
REAL(KIND=JPRB) :: ZPHIF0(NPROMA,NFLEVG)            ! cf. PHIF0 in CPG_GP_TL.
REAL(KIND=JPRB) :: ZCTY0(NPROMA,0:NFLEVG,YYTCTY0%NDIM) ! cf. PCTY0 in CPG_GP_TL.
REAL(KIND=JPRB) :: ZKENE0(NPROMA,NFLEVG)            ! cf. PKENE0 in CPG_GP_TL.
! - adiabatic Lagrangian tendencies.
REAL(KIND=JPRB) :: ZATND(NPROMA,NFLEVG,YYTTND%NDIM)
! - quantities for physics.
REAL(KIND=JPRB) :: ZQS(NPROMM)                      ! cf. PQS in MF_PHYS_TL.
REAL(KIND=JPRB) :: ZQS1(NPROMM)                     ! cf. PQS1 in MF_PHYS_TL.
REAL(KIND=JPRB) :: ZTS(NPROMM)                      ! cf. PTS in MF_PHYS_TL.
REAL(KIND=JPRB) :: ZTS1(NPROMM)                     ! cf. PTS1 in MF_PHYS_TL.
REAL(KIND=JPRB) :: ZSNS(NPROMM)                     ! cf. PSNS in MF_PHYS_TL.
! - auxiliary quantities at time t-dt.
REAL(KIND=JPRB),ALLOCATABLE :: ZPRE9(:,:)           ! cf. PRE9 in CPG_GP_TL.
REAL(KIND=JPRB),ALLOCATABLE :: ZPRE9F(:,:)          ! cf. PRE9F in CPG_GP_TL.
REAL(KIND=JPRB),ALLOCATABLE :: ZXYB9(:,:,:)         ! cf. PXYB9 in CPG_GP_TL.
REAL(KIND=JPRB),ALLOCATABLE :: ZRCP9(:,:,:)         ! cf. PCP9 in CPG_GP_TL.
REAL(KIND=JPRB),ALLOCATABLE :: ZPHI9(:,:)           ! cf. PHI9 in CPG_GP_TL.
REAL(KIND=JPRB),ALLOCATABLE :: ZPHIF9(:,:)          ! cf. PHIF9 in CPG_GP_TL.
! - other quantities.
REAL(KIND=JPRB),ALLOCATABLE :: ZGPPC(:,:)           ! cf. PGPPC in CPG_GP.
REAL(KIND=JPRB),ALLOCATABLE :: ZGPPC5(:,:)          ! cf. PGPPC5 in CPG5_GP.
REAL(KIND=JPRB),ALLOCATABLE :: ZSLBUF1AU(:,:)       ! local version of SLBUF1 
REAL(KIND=JPRB),ALLOCATABLE :: ZSLBUF1AU5(:,:)      ! local version of SLBUF15 

REAL(KIND=JPRB) :: ZEPS
REAL(KIND=JPRB) :: ZDT, ZDTPHY, ZTE
REAL(KIND=JPRB) :: ZDUM(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDUMSPT(NPROMA)

INTEGER(KIND=JPIM) :: JROF,JKGLO,JFLD
INTEGER(KIND=JPIM) :: IEND, IENDC, IST, ISTC
INTEGER(KIND=JPIM) :: IBL
INTEGER(KIND=JPIM) :: ICEND, ICENDE
INTEGER(KIND=JPIM) :: IFIELDS, IFLAG
INTEGER(KIND=JPIM) :: IGL3, IGL4
INTEGER(KIND=JPIM) :: IGPCOMP
INTEGER(KIND=JPIM) :: IOFF
INTEGER(KIND=JPIM) :: ISTGLO

LOGICAL :: LLADNMI, LLFSTEP
LOGICAL :: LLSTR
LOGICAL :: LLUSEPB1

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "cpg5_gp.intfb.h"
#include "cpg_dyn_tl.intfb.h"
#include "cpg_end_tl.intfb.h"
#include "cpg_gp_tl.intfb.h"
#include "gpmpfc.intfb.h"
#include "gpmpfc_gmvs.intfb.h"
#include "mf_phystl.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPGTL',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    Local scalar initializations.
!              -----------------------------

IF(NSTEP > 0) THEN
  LLFSTEP=.FALSE.
ELSE
  LLFSTEP=.TRUE.
ENDIF

! Adiabatic NNMI iteration
LLADNMI= CDCONF == 'E' .OR. CDCONF == 'F'

IF (LSLAG .AND. ((NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)))&
 & THEN
  LLUSEPB1=.TRUE.
ELSE
  LLUSEPB1=.FALSE.
ENDIF

ZEPS=100.0_JPRB*TINY(1.0_JPRB)
LLSTR=(ABS(RSTRET-1.0_JPRB)>ZEPS)


! * Time dimension.
ZDT=0.0_JPRB
ZDTPHY=0.0_JPRB
ZTE=0.0_JPRB
IF (CDCONF == 'A'.OR.CDCONF == 'S') THEN
  ZDT=TDT
  ZDTPHY=TDT
  ZTE=1.0_JPRB
ELSEIF (LLADNMI) THEN
  ZDT=1.0_JPRB
  ZDTPHY=0.0_JPRB
  ZTE=0.0_JPRB
ENDIF

IGPCOMP=KGPCOMP
IST=1
ISTC=1

!     ------------------------------------------------------------------

!*       2.    Allocations.
!              ------------

!$OMP PARALLEL  &
!$OMP& PRIVATE (JKGLO,IOFF,ISTGLO,IBL,ICEND,ICENDE,IEND,IENDC,JROF,JFLD) &
!$OMP& PRIVATE (IGL3,IGL4,IFLAG) &
!$OMP& PRIVATE ( ZOROGL,ZOROGM)&
!$OMP& PRIVATE ( ZPRE5,ZPRE5F,ZPRE5L,ZPRE5M,ZRPREF5)&
!$OMP& PRIVATE ( ZRT5, ZRT5L, ZRT5M, ZXYB5, ZRRED5)&
!$OMP& PRIVATE ( ZUVH5, ZRCP5, ZPHI5, ZPHIF5, ZCTY5)&
!$OMP& PRIVATE ( ZSD_VF5, ZPRE95, ZPRE95F, ZXYB95)&
!$OMP& PRIVATE ( ZGMVT95, ZGFLT95)&
!$OMP& PRIVATE ( ZPRE0, ZPRE0F, ZPRE0L, ZPRE0M, ZRT0L, ZRT0M, ZXYB0)&
!$OMP& PRIVATE ( ZSGRTL, ZSGRTM)&
!NYC-NH !$OMP& PRIVATE ( ZUVH0)&
!$OMP& PRIVATE ( ZRCP0, ZPHI0, ZPHIF0, ZCTY0)&
!$OMP& PRIVATE ( ZKENE0, ZQS, ZQS1, ZTS, ZTS1, ZSNS)&
!$OMP& PRIVATE ( ZRCP95, ZPHI95, ZPHIF95, ZRRED95)&
!$OMP& PRIVATE ( ZPRE9, ZPRE9F, ZXYB9)&
!$OMP& PRIVATE ( ZRCP9, ZPHI9, ZPHIF9, ZGPPC, ZGPPC5)&
!$OMP& PRIVATE ( ZSLBUF1AU, ZSLBUF1AU5) &
!$OMP& PRIVATE ( ZDUM, ZDUMSPT)&
!$OMP& PRIVATE ( ZQCHA5L, ZQCHA5M)&
!$OMP& PRIVATE ( ZXYBDER5, ZRNHPPI5, ZPHI5FL, ZPHI5FM)&
!$OMP& PRIVATE ( ZATND) &
!$OMP& PRIVATE ( ZNH15L, ZNH15M )

! * Allocate some "95" variables.
IF (.NOT.ALLOCATED(ZPRE95)) ALLOCATE(ZPRE95(NPROMA,0:NFLEVG))
IF (.NOT.ALLOCATED(ZPRE95F)) ALLOCATE(ZPRE95F(NPROMA,NFLEVG))
IF (.NOT.ALLOCATED(ZXYB95)) ALLOCATE(ZXYB95(NPROMA,NFLEVG,YYTXYB95%NDIM))
IF (.NOT.ALLOCATED(ZGMVT95)) ALLOCATE(ZGMVT95(NPROMA,NFLEVG,YYTGMVT95%NDIM))
IF (.NOT.ALLOCATED(ZGFLT95)) ALLOCATE(ZGFLT95(NPROMA,NFLEVG,YYTGFLT95%NDIM))
IF ((.NOT.LTWOTL).AND.LSIMPH) THEN
  IF (.NOT.ALLOCATED(ZRCP95)) ALLOCATE(ZRCP95(NPROMA,NFLEVG,YYTRCP95%NDIM))
  IF (.NOT.ALLOCATED(ZPHI95)) ALLOCATE(ZPHI95(NPROMA,0:NFLEVG))
  IF (.NOT.ALLOCATED(ZPHIF95)) ALLOCATE(ZPHIF95(NPROMA,NFLEVG))
  IF (.NOT.ALLOCATED(ZRRED95)) ALLOCATE(ZRRED95(NPROMA,NFLEVG))
ELSE
  IF (.NOT.ALLOCATED(ZRCP95)) ALLOCATE(ZRCP95(1,NFLEVG,YYTRCP95%NDIM))
  IF (.NOT.ALLOCATED(ZPHI95)) ALLOCATE(ZPHI95(1,0:NFLEVG))
  IF (.NOT.ALLOCATED(ZPHIF95)) ALLOCATE(ZPHIF95(1,NFLEVG))
  IF (.NOT.ALLOCATED(ZRRED95)) ALLOCATE(ZRRED95(1,NFLEVG))
ENDIF

! * Allocate some "9" variables (leap-frog scheme only).

IF ((LTWOTL.AND.LPC_FULL).OR.(.NOT.LTWOTL)) THEN
  IF (.NOT.ALLOCATED(ZPRE9)) ALLOCATE(ZPRE9(NPROMA,0:NFLEVG))
ELSE
  IF (.NOT.ALLOCATED(ZPRE9)) ALLOCATE(ZPRE9(1,0:NFLEVG))
ENDIF

IF ((.NOT.LTWOTL) .AND. (NCURRENT_ITER == 0) .AND. &
 & ((LSIMPH.AND.(.NOT.LLADNMI)).OR.LNHDYN) ) THEN
  IF (.NOT.ALLOCATED(ZPRE9F)) ALLOCATE(ZPRE9F(NPROMA,NFLEVG))
  IF (.NOT.ALLOCATED(ZXYB9)) ALLOCATE(ZXYB9(NPROMA,NFLEVG,YYTXYB9%NDIM))
ELSE
  IF (.NOT.ALLOCATED(ZPRE9F)) ALLOCATE(ZPRE9F(1,NFLEVG))
  IF (.NOT.ALLOCATED(ZXYB9)) ALLOCATE(ZXYB9(1,NFLEVG,YYTXYB9%NDIM))
ENDIF

IF ((.NOT.LTWOTL).AND.LSIMPH) THEN
  IF (.NOT.ALLOCATED(ZRCP9)) ALLOCATE(ZRCP9(NPROMA,NFLEVG,YYTRCP9%NDIM))
  IF (.NOT.ALLOCATED(ZPHI9)) ALLOCATE(ZPHI9(NPROMA,0:NFLEVG))
  IF (.NOT.ALLOCATED(ZPHIF9)) ALLOCATE(ZPHIF9(NPROMA,NFLEVG))
ELSE
  IF (.NOT.ALLOCATED(ZRCP9)) ALLOCATE(ZRCP9(1,NFLEVG,YYTRCP9%NDIM))
  IF (.NOT.ALLOCATED(ZPHI9)) ALLOCATE(ZPHI9(1,0:NFLEVG))
  IF (.NOT.ALLOCATED(ZPHIF9)) ALLOCATE(ZPHIF9(1,NFLEVG))
ENDIF

! * Allocate some other arrays.

IF (.NOT.ALLOCATED(ZGPPC)) ALLOCATE(ZGPPC(NPROMA,NFGPPC+1))
IF (.NOT.ALLOCATED(ZGPPC5)) ALLOCATE(ZGPPC5(NPROMA,NFGPPC+1))

IF (.NOT.ALLOCATED(ZSLBUF1AU)) ALLOCATE(ZSLBUF1AU(NPROMA,NFLDSLB1))
IF (.NOT.ALLOCATED(ZSLBUF1AU5)) ALLOCATE(ZSLBUF1AU5(NPROMA,NFLDSLB15))

ZDUM(:,:)=0.0_JPRB
ZDUMSPT(:)=0.0_JPRB
ZGPPC(:,:)=0.0_JPRB
ZGPPC5(:,:)=0.0_JPRB

!     ------------------------------------------------------------------
!     BEGIN LOOP ON JKGLO
!     ------------------------------------------------------------------

!$OMP DO SCHEDULE(DYNAMIC,1)

DO JKGLO=1,IGPCOMP,NPROMA

  IOFF=JKGLO
  ISTGLO=JKGLO
  IBL=(JKGLO-1)/NPROMA+1
  ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
  ICENDE=MIN(NPROMA,NGPTOT-JKGLO+1)
  IEND=ICEND
  IENDC=ICENDE

!     ------------------------------------------------------------------

!*       3.    Gridpoint computations for the trajectory
!              -----------------------------------------

  CALL CPG5_GP( &
   !---------------------------------------------------------------------
   ! - INPUT .
   & IST,IEND,ISTGLO,LLADNMI, &
   & YRGSGEOM(IBL)%GM,YROROG(IBL)%OROG, &
   & YROROG(IBL)%OROGL,YROROG(IBL)%OROGM,YROROG(IBL)%OROGLL,YROROG(IBL)%OROGMM,YROROG(IBL)%OROGLM, &
   !---------------------------------------------------------------------
   ! - INPUT/OUTPUT .
   & GFL5(:,:,:,IBL),PGMV5(1,1,1,IBL),PGMV5S(1,1,IBL), &
   !---------------------------------------------------------------------
   ! - OUTPUT .
   & ZOROGL,ZOROGM, &
   & ZGMVT95,ZGFLT95, &
   & ZPRE5,ZPRE5L,ZPRE5M,ZPRE5F,ZXYB5,ZRPREF5, &
   & ZUVH5,ZPHI5,ZPHIF5,ZRCP5,ZRRED5,ZCTY5,ZRT5,ZRT5L,ZRT5M, &
   & ZPRE95,ZPRE95F,ZXYB95,ZRRED95,ZPHI95,ZPHIF95,ZRCP95,&
   & ZGPPC5,ZQS,ZQS1,ZTS,ZTS1,ZSNS,ZSD_VF5,ZQCHA5L,ZQCHA5M, &
   & ZXYBDER5,ZRNHPPI5,ZPHI5FL,ZPHI5FM,ZNH15L,ZNH15M)

!     ------------------------------------------------------------------

!*       4.    Gridpoint computations before physics for perturbations
!              at t-dt and t
!              -------------

  CALL CPG_GP_TL( &
   !---------------------------------------------------------------------
   ! - INPUT .
   & IST,IEND,LLFSTEP,LLADNMI,ZTE,YRGSGEOM(IBL)%GM, &
   & GFL(:,:,:,IBL), &
   !---------------------------------------------------------------------
   ! - INPUT/OUTPUT .
   & PGMV(1,1,1,IBL),PGMVS(1,1,IBL), &
   !---------------------------------------------------------------------
   ! - OUTPUT .
   & ZPRE0,ZPRE0L,ZPRE0M,ZPRE0F,ZXYB0, &
   !NYC-NH & ZUVH0, &
   & ZPHI0,ZPHIF0,ZRCP0,ZCTY0,ZKENE0,ZSGRTL,ZSGRTM,ZRT0L,ZRT0M, &
   & ZPRE9,ZPRE9F,ZXYB9,ZPHI9,ZPHIF9,ZRCP9, &
   & ZGPPC,PB2(1,1,IBL), &
   & PGMVT1(1,1,1,IBL),PGMVT1S(1,1,IBL),PGFLT1(1,1,1,IBL), &
   & ZATND, &
   !---------------------------------------------------------------------
   ! - TRAJECTORY (INPUT) .
   & GFL5(:,:,:,IBL),PGMV5(1,1,1,IBL),PGMV5S(1,1,IBL), &
   & ZPRE5,ZPRE5L,ZPRE5M,ZPRE5F,ZXYB5,ZRCP5, &
   !NYC-NH & ZRRED5, &
   & ZCTY5,ZRT5,ZRT5L,ZRT5M, &
   !NYC-NH & ZUVH5, &
   & ZRPREF5, &
   !NYC-NH & ZGPPC5,&
   !NYC-NH & ZQCHA5L,ZQCHA5M, &
   & ZXYBDER5,ZRNHPPI5,ZPHI5FL,ZPHI5FM, &
   !NYC-NH & ZNH15L,ZNH15M, &
   & ZGMVT95,ZPRE95,ZXYB95,ZRCP95 &
   !NYC-NH & ZRRED95 &
   & )

!     ------------------------------------------------------------------

!*       5.    Call physics.
!              -------------

  ! * IGL3: first DM-local lat index of the current NPROMA-packet.
  IGL3=YRGSGEOM(IBL)%NGPLAT(1)-NFRSTLOFF

  ! * IGL4: last DM-local lat index of the current NPROMA-packet.
  IGL4=YRGSGEOM(IBL)%NGPLAT(ICEND)-NFRSTLOFF

  ! * Set ZSLBUF1AU and ZSLBUF1AU5 to zero.
  IF (LLUSEPB1) THEN
    DO JFLD=1,NFLDSLB1
      DO JROF=ISTGLO,MIN(ISTGLO-1+NPROMA,IGPCOMP)
        ZSLBUF1AU(JROF-ISTGLO+1,JFLD)=0.0_JPRB
      ENDDO
    ENDDO
    DO JFLD=1,NFLDSLB15
      DO JROF=ISTGLO,MIN(ISTGLO-1+NPROMA,IGPCOMP)
        ZSLBUF1AU5(JROF-ISTGLO+1,JFLD)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF

  ! * Unlagged ECMWF physics (CALL EC_PHYS_TL) or
  !   split ECMWF physics (CALL EC_PHYS_LSLPHY_TL) not yet coded.

  ! * Unlagged MF physics.
  !   Remark! the management of physics for LPC_FULL PC scheme
  !   (CALL CPG_PT_TL after CALL MF_PHYSTL) is not yet coded.

  IF (LSIMPH.AND.(.NOT.LLADNMI).AND.(NCURRENT_ITER == 0)) THEN

    CALL MF_PHYSTL &
     & (IST,IEND,IGL3,IGL4,IOFF,ISTGLO,LRETCFOU,ZDTPHY, &
     & YRGSGEOM(IBL)%GELAM,YRGSGEOM(IBL)%GEMU,YRGSGEOM(IBL)%GM,YROROG(IBL)%OROG, &
     & PGMV(1,1,1,IBL),GFL(:,:,:,IBL), &
     & ZRCP0,ZXYB0,ZPHI0,ZPHIF0,ZPRE0,ZPRE0F,ZCTY0, &
     & ZRCP9,ZXYB9,ZPHI9,ZPHIF9,ZPRE9,ZPRE9F, &
     & ZQS,ZQS1,ZSNS,ZTS,ZTS1, &
     & ZSLBUF1AU,PGMVT1(1,1,1,IBL),PGFLT1(1,1,1,IBL), &
     & IFIELDS, &
     & PGMV5(1,1,1,IBL),GFL5(:,:,:,IBL), &
     & ZRCP5,ZXYB5,ZPHI5,ZPHIF5,ZPRE5,ZPRE5F,ZCTY5, &
     & ZGMVT95,ZGFLT95,ZRCP95,ZXYB95,ZPHI95,ZPHIF95,ZPRE95,ZPRE95F,ZSD_VF5)  

  ENDIF

!     ------------------------------------------------------------------

!*       6.    Dynamics.
!              ---------

  CALL CPG_DYN_TL( &
   ! --- INPUT ----------------------------------------------------------
   & CDCONF,IST,IEND,ISTGLO,LLADNMI,ZDT, &
   & SLHDA(IOFF),SLHDD0(IOFF), &
   & YRGSGEOM(IBL)%GM,YRGSGEOM(IBL)%RCORI,YRCSGEOM(IBL)%RATATX,YRCSGEOM(IBL)%RATATH,&
   & YROROG(IBL)%OROG,ZOROGL,ZOROGM, &
   & ZPRE0,ZXYB0(1,1,YYTXYB0%M_RDELP),ZPHI0,ZPHIF0,ZCTY0,ZKENE0,ZSGRTL,ZSGRTM,ZATND, &
   & GFL(:,:,:,IBL),&
   ! --- INPUT/OUTPUT ---------------------------------------------------
   & PGMV(1,1,1,IBL),PGMVS(1,1,IBL),&
   & ZSLBUF1AU,PB2(1,1,IBL),PGMVT1(1,1,1,IBL),PGMVT1S(1,1,IBL),PGFLT1(1,1,1,IBL), &
   ! --- TRAJECTORY-INPUT -----------------------------------------------
   & ZPRE5,ZXYB5(1,1,YYTXYB5%M_RDELP),ZPHI5,ZPHIF5,ZCTY5,ZSD_VF5,&
   ! --- TRAJECTORY-INOUT -----------------------------------------------
   & ZSLBUF1AU5,PGMV5(1,1,1,IBL),PGMV5S(1,1,IBL),GFL5(:,:,:,IBL))

  ! * Update PB1 and PB15.
  IF (LLUSEPB1) THEN
    DO JFLD=1,NFLDSLB1
      DO JROF=ISTGLO,MIN(ISTGLO-1+NPROMA,IGPCOMP)
        PB1(YDSL%NSLCORE(JROF),JFLD)=ZSLBUF1AU(JROF-ISTGLO+1,JFLD)
      ENDDO
    ENDDO
    DO JFLD=1,NFLDSLB15
      DO JROF=ISTGLO,MIN(ISTGLO-1+NPROMA,IGPCOMP)
        PB15(YDSL%NSLCORE(JROF),JFLD)=ZSLBUF1AU5(JROF-ISTGLO+1,JFLD)
      ENDDO
    ENDDO
  ENDIF

!     ------------------------------------------------------------------

!*       7.    Final part of vector gridpoint operations.
!              ------------------------------------------

  CALL CPG_END_TL( &
   !---------------------------------------------------------------------
   ! - INPUT .
   & IST,IEND,ISTC,IENDC,ISTGLO, &
   & YRGSGEOM(IBL)%GM, &
   !---------------------------------------------------------------------
   ! - INPUT/OUTPUT .
   & GFL(:,:,:,IBL),PGMV(1,1,1,IBL),PGMVS(1,1,IBL))

!     ------------------------------------------------------------------

!*       8.    Division by M or M**2 for derivatives: trajectory
!              -------------------------------------------------

  IF(LLSTR) THEN

    IFLAG=1

    CALL GPMPFC(&
     ! --- INPUT ---------------------------------------------------------
     & IST,IEND,IFLAG,YRGSGEOM(IBL)%GM,&
     ! --- INPUT/OUTPUT --------------------------------------------------
     & PGMV5(1,1,YT5%MU,IBL),PGMV5(1,1,YT5%MV,IBL),PGMV5(1,1,YT5%MDIV,IBL),&
     & PGMV5(1,1,YT5%MTL,IBL),PGMV5(1,1,YT5%MTM,IBL),&
     & PGMV5(1,1,YT5%MSPDL,IBL),PGMV5(1,1,YT5%MSPDM,IBL),&
     & PGMV5(1,1,YT5%MSVDL,IBL),PGMV5(1,1,YT5%MSVDM,IBL),&
     & ZDUM,ZDUM,&
     & ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
     & PGMV5(1,1,YT5%MUL,IBL),PGMV5(1,1,YT5%MVL,IBL),PGMV5(1,1,YT5%MVOR,IBL),&
     & ZDUM,ZDUM,ZDUM,&
     & GFL5(:,:,:,IBL))

    CALL GPMPFC_GMVS(&
     ! --- INPUT ---------------------------------------------------------
     & IST,IEND,IFLAG,YRGSGEOM(IBL)%GM,&
     ! --- INPUT/OUTPUT --------------------------------------------------
     & PGMV5S(1,YT5%MSPL,IBL),PGMV5S(1,YT5%MSPM,IBL),&
     & ZDUMSPT,ZDUMSPT)

  ENDIF

ENDDO

!$OMP END DO

!     ------------------------------------------------------------------
!     END LOOP ON JKGLO
!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       9.    Deallocations
!              -------------

! * Deallocate some "95" variables.

IF (ALLOCATED(ZPRE95)) DEALLOCATE(ZPRE95)
IF (ALLOCATED(ZPRE95F)) DEALLOCATE(ZPRE95F)
IF (ALLOCATED(ZXYB95)) DEALLOCATE(ZXYB95)
IF (ALLOCATED(ZRCP95)) DEALLOCATE(ZRCP95)
IF (ALLOCATED(ZPHI95)) DEALLOCATE(ZPHI95)
IF (ALLOCATED(ZPHIF95)) DEALLOCATE(ZPHIF95)
IF (ALLOCATED(ZRRED95)) DEALLOCATE(ZRRED95)
IF (ALLOCATED(ZGMVT95)) DEALLOCATE(ZGMVT95)
IF (ALLOCATED(ZGFLT95)) DEALLOCATE(ZGFLT95)

! * Deallocate some "9" variables.

IF (ALLOCATED(ZPRE9)) DEALLOCATE(ZPRE9)
IF (ALLOCATED(ZPRE9F)) DEALLOCATE(ZPRE9F)
IF (ALLOCATED(ZXYB9)) DEALLOCATE(ZXYB9)
IF (ALLOCATED(ZRCP9)) DEALLOCATE(ZRCP9)
IF (ALLOCATED(ZPHI9)) DEALLOCATE(ZPHI9)
IF (ALLOCATED(ZPHIF9)) DEALLOCATE(ZPHIF9)

! * Deallocate some other arrays.

IF (ALLOCATED(ZGPPC)) DEALLOCATE(ZGPPC)
IF (ALLOCATED(ZGPPC5)) DEALLOCATE(ZGPPC5)
IF (ALLOCATED(ZSLBUF1AU)) DEALLOCATE(ZSLBUF1AU)
IF (ALLOCATED(ZSLBUF1AU5)) DEALLOCATE(ZSLBUF1AU5)

!$OMP END PARALLEL

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CPGTL',1,ZHOOK_HANDLE)
END SUBROUTINE CPGTL
