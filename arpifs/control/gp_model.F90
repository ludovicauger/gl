#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE GP_MODEL(YDFIELDS,CDCONF,LD_DFISTEP,PTRAJEC,KL0,PLSCAW,PSLBUF1,PSLBUF2)
!****-------------------------------------------------------------------
!**** *GP_MODEL* - Grid-point model
!****-------------------------------------------------------------------
!     Purpose.   Computations in grid-point space
!     --------

!**   Interface.
!     ----------
!        *CALL* *GP_MODEL (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   See includes below.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Deborah Salmond   *ECMWF*

! Modifications
! -------------
!   J.Vivoda (03-2002) PC schemes for NH dynamics (LPC_XXXX keys)
!   K. YESSAD (10-2002): option lwrtcfou=T: allow to store a temporal
!    average of transmission coefficients + cleanings.
!   P.Smolikova 02-09-30 : variable d4 in NH (GPPAUX etc.)
!   R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!   Modified 02-10-01 G.Mozdzynski: support for radiation on-demand comms
!   C. Fischer   03-07-16: gppaux -> gmv or zslbuf2aux and zgt1aux -> gmvt1
!   K. YESSAD (04-2003): bug correction for CALL_SL.
!   G. Hello (11-2003): initialization of ZSLBUF to zero.
!   M. Tudor (10-2003): GFLPT
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!     Modified 04-01-21 C.Temperton: bugfixes for SWE.
!     M.Hortal   01-12-2003  Introduce the possibility of extra-fields coming from the dynamics
!     D.Salmond  02-Apr-2004 Rain Assimilation
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR, LFULLIMP)
!   01-Jul-2004 K. Yessad  Make clearer the tests for PC scheme.
!   29-Jul-2004 R. El Khatib  Security with NRADFR
!   06-Dec-2004 J. Hague  Load Balancing for Rain Assimilation
!   17-Feb-2005 J. Hague  Multiple Helpers for Load balancing
!   15-Feb-2006 R. Zaaboul  Remove call to SURFEXT
!   22-Nov-2005 D.Salmond & M.Hortal   Mods for coarser/finer physics
!   22-Nov-2005 J. Hague   Clean Load balancing
!   03-03-2006  R.Brozkova set T1 arrays to zero for security (extension zone problem)
!   05-04-2006  M. Jidane : CY31 Phasing
!   01-08-2006  D. Salmond : 4D-Var rain assimilation
!   06-Feb-2007 A.Geer   Call 1DVAR rain during final analysis trajectory to get TBs
!   04-Jun-2007 M. Jidane  : Fix NSLCORE bug
!   25-Apr-2008 A. Geer    : Mutilple sensor 4D-Var rain assimilation
!   23-APR-2008 S.Serrar   : A Tracer Mass Fixer is implemented for GEMS/GHG (controlled by LTRCMFIX)
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   01-Oct-2008 A. Geer    : Rainy 4D-Var tidying up
!   GMozdzynski/JJMorcrette 20090129 bugfix dynamical extra fields
!   K. Yessad Dec 2008: merge SLCOMM+SLCOMM1 -> SLCOMM.
!   K. Yessad Dec 2008: merge the different (E)SLEXTPOL.. -> (E)SLEXTPOL.
!   09-Mar-2009 W. Bell    : Add azimuth angle for windsat
!   10-Jun-2009 A. Geer   Rainy 4D-Var passive mode and diagnostics
!   K. Yessad (Nov 2009): prune lpc_old.
!   16-Dec-2009   F. Karbou  Allow surface emissivity handling
!   27-Sep-2010   O. Spaniel,K. Yessad  Fix of the allocation of ZPB[X]P9 arrays
!   21-Sep-2010 A. Geer   Streamline the all-sky code
!   Jan 2011    G.Mozdzynski  OOPS cleaning, use of derived type SL_STRUCT
!   G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!   K. Yessad (Dec 2011): various contributions.
!   22-Sep-2011   J. Flemming, GFL mass fixer in separate routine
!   22-Sep-2011   J. Flemming , call to NOx family advection
!   N. Wedi (Nov 2011) : add LGPSTRESS option
!   11-Jan-2011 A. Geer   Remove all-sky operator (MWAVE) - it's in HOP now
!   G. Mozdzynski (May 2012): further cleaning
!   10-Aug-2012 P. Lopez : Added rain gauge assimilation
!   10-May-2012   M. Diamantakis , add code for quasi-monotone mass fixer
!   10-Nov-2012   M. Diamantakis , put mass fixers in separate subroutine
!   K. Yessad (Nov 2012): simplify testings.
!   F. Vana  28-Nov-2013 : Redesigned trajectory handling
!   F. Vana  17-Feb-2014 : Avoid double call of ECMWF radiation with LPHYLIN
!   11-Jan-2014 G. Balsamo : Added lakes buffer
!   M. Ahlgrimm Apr 2014: Add precip fraction buffer for DDH output
!   T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!   2013-11, J. Masek: Passing intermittency arrays for ACRANEB2.
!   K. Yessad (July 2014): Move some variables.
!   O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!-------------------------------------------------------------------------------

USE FIELDS_MOD , ONLY : FIELDS
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMVAR   , ONLY : NUPTRA, MUPTRA
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMCT0   , ONLY : LSLAG, LRETCFOU, LWRTCFOU, NCONF, LR2D, LELAM, LSLPHY, &
 & LCANARI, LTWOTL, LSCREEN, LIFSTRAJ, LIFSMIN, LECMWF, &
 & NOPT_MEMORY
USE YOMRIP   , ONLY : YRRIP
USE YOMDYNA  , ONLY : LPC_FULL
USE YOMMP0   , ONLY : NPROC
USE YOMCT3   , ONLY : NSTEP
USE YOMGEM   , ONLY : YRGEM
USE YOMCSGEOM, ONLY : YRCSGEOM
USE YOMGSGEOM, ONLY : YRGSGEOM
USE YOMOROG  , ONLY : YROROG
USE YOMDYN   , ONLY : YRDYN
USE YOERAD   , ONLY : YRERAD
USE YOEPHY   , ONLY : YREPHY
USE PTRSLB1  , ONLY : YRPTRSLB1
USE PTRSLB2  , ONLY : YRPTRSLB2
USE YOMSLPHY , ONLY : YRSLPHY
USE YOMDPHY  , ONLY : YRDPHY
USE YOM_YGFL , ONLY : YGFL
USE YOM_PTR_SSMI , ONLY : LERAIN_ACTIVE, M_TB_OB
USE YOMSMOS  , ONLY : LESMOS_ACTIVE, LESMOS_SEKF, NPOL_MAX, NANG_MAX
USE YOMSEKF  , ONLY : LUSE_SMOS
USE YOMGBRAD , ONLY : LEGBRAD_ACTIVE
USE YOMRAINGG, ONLY : LERAINGG_ACTIVE, NACCLX
USE YOMPHY   , ONLY : YRPHY
USE YOM_SSMI , ONLY : RAIN_2DCHAN_GP
USE YOMONEDVAR,ONLY : LERAIN_LB, STREAM1D_NUM, STREAM1D_MODE,STREAM1D_ACTIVE
USE MPL_MODULE,ONLY : MPL_BARRIER, MPL_ALLGATHERV
USE YOMDYNCORE,ONLY : LAQUA, LHELDSUAREZ
USE YOMSATS  , ONLY : LRTSETUP
USE YOMPHY2  , ONLY : YRPHY2
USE EINT_MOD , ONLY : YRSL
USE YOMGPDDH , ONLY : YRGPDDH
USE INTDYNSL_MOD,ONLY : YYTLSCAW
USE YOMCHEM  , ONLY : YRCHEM
USE YOMMCC   , ONLY : YRMCC
USE YOE_CUCONVCA  , ONLY : YRECUCONVCA
USE YOMRADF  , ONLY : YRRADF
USE YOMSPSDT , ONLY : YGPSDT
USE YOMTRC   , ONLY : YRTRC
USE YOMTRAJ  , ONLY : TRAJ_TYPE
USE YOEPHLI  , ONLY : YREPHLI

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(FIELDS), INTENT(INOUT)      :: YDFIELDS
CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF
LOGICAL           ,INTENT(IN)    :: LD_DFISTEP
TYPE(TRAJ_TYPE)   ,INTENT(INOUT) :: PTRAJEC
INTEGER(KIND=JPIM),INTENT(INOUT) :: KL0 (YRDIM%NPROMA,YRDIMV%NFLEVG,0:3,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PLSCAW(YRDIM%NPROMA,YRDIMV%NFLEVG,YYTLSCAW%NDIM,YRDIM%NGPBLKS)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSLBUF1(YRSL%NASLB1,YRPTRSLB1%NFLDSLB1)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSLBUF2(YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2,YRDIM%NGPBLKS)
!     ------------------------------------------------------------------
REAL(KIND=JPRB) :: ZEXTRADYN(YRDIM%NPROMA,YRDIMV%NFLEVG,YRDPHY%NVEXTRDYN,YRDIM%NGPBLKS)

!   --- PHYSICS TENDENCIES TO BE INTERPOLATED AT THE ORIGIN POINT ---
REAL(KIND=JPRB), ALLOCATABLE :: ZPBUP9(:,:,:),ZPBVP9(:,:,:),ZPBTP9(:,:,:),&
 & ZPBGFLP9(:,:,:,:), ZSLBUF1(:,:)
!   --- MISCELLANEOUS ---
REAL(KIND=JPRB) :: ZSLBUF1AUX(YRDIM%NPROMA,YRPTRSLB1%NFLDSLB1)

INTEGER(KIND=JPIM) :: IBL,ICEND,JKGLO,JROF,IGPCOMP

INTEGER(KIND=JPIM) :: IVSEPC(YRDIM%NGPBLKS), IVSEPL(YRDIM%NGPBLKS)
INTEGER(KIND=JPIM) :: IDUMARR(2)

LOGICAL :: LLINC,LLRETCFOU,LLWRTCFOU0
LOGICAL :: LL_CALLRADDRV
LOGICAL :: LL_CALL_SL
LOGICAL :: LLCONFX

REAL(KIND=JPRB) :: ZZZ

REAL(KIND=JPRB) :: ZOUT(YRDIM%NPROMA,YRDIMV%NFLEVG,2,YRDIM%NGPBLKS)

!------ Arrays for Bermejo-Conde mass fixer  ----------------

!------ Timing and Printout Variables ----------------
CHARACTER(LEN=1) :: CLCONF
INTEGER(KIND=JPIM) :: ICNTA(NPROC)
INTEGER(KIND=JPIM) :: J,ICNT,IFIRST=0,JSTREAM1D

REAL(KIND=JPRB), ALLOCATABLE :: ZSMOS_OBS_BUF(:,:,:), ZSMOS_TB_BUF(:,:,:),&
  & ZSMOS_ANGLE(:,:,:), ZSMOS_FARAD(:,:,:), ZSMOS_GEOMET(:,:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: ISMOS_BUF(:,:,:)

! Arrays for radar assimilation
REAL(KIND=JPRB), ALLOCATABLE :: ZGBRAD_OBS_BUF(:), ZGBRAD_RR_BUF(:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IGBRAD_BUF(:)

! Arrays for rain gauge assimilation
REAL(KIND=JPRB), ALLOCATABLE :: ZRAINGG_OBS_BUF(:,:), ZRAINGG_RR_BUF(:,:)
INTEGER(KIND=JPIM), ALLOCATABLE :: IRAINGG_BUF(:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "call_sl_heap.intfb.h"
#include "call_sl_stack.intfb.h"
#include "cpg_drv.intfb.h"
#include "cpg2.intfb.h"
#include "cpg2lag.intfb.h"
#include "cpglag.intfb.h"
#include "define_pointers_mp9.intfb.h"
#include "gp_ssmi.intfb.h"
#include "gp_ssmi_inv.intfb.h"
#include "gp_ptr_ssmi.intfb.h"
#include "smos_process.intfb.h"
#include "smos_update.intfb.h"
#include "gbrad_get.intfb.h"
#include "gbrad_put.intfb.h"
#include "gbrad_get_tl.intfb.h"
#include "raingg_get.intfb.h"
#include "raingg_put.intfb.h"
#include "raingg_get_tl.intfb.h"
#include "ec_phys_drv.intfb.h"
#include "raddrv.intfb.h"
#include "slcomm.intfb.h"
#include "slextpol.intfb.h"
#include "onedvar_raintb_prc.intfb.h"
#include "chem_noxadv.intfb.h"
#include "gpstress.intfb.h"
#include "cuconvca.intfb.h"
#include "trmfixers.intfb.h"
#include "cpicgfl.intfb.h"
#include "gmassdiag.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_MODEL',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF)
ASSOCIATE(LADVNEGFIX=>YGFL%LADVNEGFIX, LTRCMFBC=>YGFL%LTRCMFBC, &
 & LTRCMFIX=>YGFL%LTRCMFIX, LTRCMFMG=>YGFL%LTRCMFMG, LTRCMFPR=>YGFL%LTRCMFPR, &
 & NDIM1=>YGFL%NDIM1, NMFDIAGLEV=>YGFL%NMFDIAGLEV, NUMFLDS=>YGFL%NUMFLDS, &
 & LCHEM_ANAO3=>YRCHEM%LCHEM_ANAO3, LCHEM_NOXADV=>YRCHEM%LCHEM_NOXADV, &
 & NGPBLKS=>YRDIM%NGPBLKS, NPROMA=>YRDIM%NPROMA, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NVEXTRDYN=>YRDPHY%NVEXTRDYN, &
 & LFINDVSEP=>YRDYN%LFINDVSEP, LGPSTRESS=>YRDYN%LGPSTRESS, &
 & NCURRENT_ITER=>YRDYN%NCURRENT_ITER, NSITER=>YRDYN%NSITER, &
 & NVSEPC=>YRDYN%NVSEPC, NVSEPL=>YRDYN%NVSEPL, &
 & LCUCONV_CA=>YRECUCONVCA%LCUCONV_CA, &
 & LPHYLIN=>YREPHLI%LPHYLIN, &
 & LAGPHY=>YREPHY%LAGPHY, LEGBRAD=>YREPHY%LEGBRAD, LEPHYS=>YREPHY%LEPHYS, &
 & LERADI=>YREPHY%LERADI, LERAIN=>YREPHY%LERAIN, LERAINGG=>YREPHY%LERAINGG, &
 & LESMOS=>YREPHY%LESMOS, NPRACCL=>YREPHY%NPRACCL, &
 & NRADFR=>YRERAD%NRADFR, &
 & NGPTOT=>YRGEM%NGPTOT, NGPTOT_CAP=>YRGEM%NGPTOT_CAP, &
 & GFL=>YDGFL%GFL, GFLPC=>YDGFL%GFLPC, GFLPT=>YDGFL%GFLPT, GFLSLP=>YDGFL%GFLSLP, &
 & GMV=>YDGMV%GMV, GMVS=>YDGMV%GMVS, YPH9=>YDGMV%YPH9, YT0=>YDGMV%YT0, &
 & YT1=>YDGMV%YT1, YT9=>YDGMV%YT9, &
 & GFLTNDHD_DDH=>YRGPDDH%GFLTNDHD_DDH, GFLTNDSL_DDH=>YRGPDDH%GFLTNDSL_DDH, &
 & GMVTNDHD_DDH=>YRGPDDH%GMVTNDHD_DDH, GMVTNDSI_DDH=>YRGPDDH%GMVTNDSI_DDH, &
 & GMVTNDSL_DDH=>YRGPDDH%GMVTNDSL_DDH, &
 & LMCC_COMPO=>YRMCC%LMCC_COMPO, &
 & NFLDSLB1=>YRPTRSLB1%NFLDSLB1, RPARSL1=>YRPTRSLB1%RPARSL1, &
 & NFLDSLB2=>YRPTRSLB2%NFLDSLB2, &
 & EMTD=>YRRADF%EMTD, EMTU=>YRRADF%EMTU, RMOON=>YRRADF%RMOON, TRSW=>YRRADF%TRSW, &
 & NSTOP=>YRRIP%NSTOP, &
 & SAVTEND=>YRSLPHY%SAVTEND, &
 & SD_PF=>YDSURF%SD_PF, SD_SFL=>YDSURF%SD_SFL, SD_SFO=>YDSURF%SD_SFO, &
 & SD_V2=>YDSURF%SD_V2, SD_V3=>YDSURF%SD_V3, SD_VA=>YDSURF%SD_VA, &
 & SD_VC=>YDSURF%SD_VC, SD_VD=>YDSURF%SD_VD, SD_VF=>YDSURF%SD_VF, &
 & SD_VH=>YDSURF%SD_VH, SD_VN=>YDSURF%SD_VN, SD_VP=>YDSURF%SD_VP, &
 & SD_VV=>YDSURF%SD_VV, SD_WS=>YDSURF%SD_WS, SD_WW=>YDSURF%SD_WW, &
 & SD_X2=>YDSURF%SD_X2, SD_XA=>YDSURF%SD_XA, SP_EP=>YDSURF%SP_EP, &
 & SP_OM=>YDSURF%SP_OM, SP_RR=>YDSURF%SP_RR, SP_SB=>YDSURF%SP_SB, &
 & SP_SG=>YDSURF%SP_SG, SP_SL=>YDSURF%SP_SL, SP_X2=>YDSURF%SP_X2, &
 & TSPHY=>YRPHY2%TSPHY, LMPHYS=>YRPHY%LMPHYS, SD_DI=>YDSURF%SD_DI, &
 & GDEOSI=>YRTRC%GDEOSI, GUEOSI=>YRTRC%GUEOSI, GMU0=>YRTRC%GMU0, &
 & GMU0_MIN=>YRTRC%GMU0_MIN, GMU0_MAX=>YRTRC%GMU0_MAX)
!     ------------------------------------------------------------------
!*       1.    INITIALISATION
!     ------------------------------------------------------------------

ZEXTRADYN(:,:,:,:)=0.0_JPRB

! Total number of grid points - ndglg*ndlon in global / ndguxg*ndlon in LAM
! used for model computations

! Changed NGPTOT into IGPCOMP in order to pass properly
! the scan of NSLCORE values for the LAM models
IF(.NOT.LELAM) THEN
  IGPCOMP=NGPTOT
ELSE
  IGPCOMP=MIN(NGPTOT,NGPTOT_CAP)
ENDIF

LLRETCFOU = (.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A'.OR.CDCONF(2:2) == 'E')&
 & .AND.LRETCFOU
LLWRTCFOU0 = (.NOT.LAGPHY).AND.(CDCONF(3:3) == 'A')&
 & .AND.(CDCONF(4:4) == 'A')&
 & .AND.(.NOT.(LPC_FULL.AND. NCURRENT_ITER > 0)) &
 & .AND.(NSTEP >= 1 .AND. NSTEP <= NSTOP-1).AND.LWRTCFOU

IF (CDCONF(3:3) == 'A'.OR.CDCONF(3:3) == 'B'.OR.CDCONF(3:3) == '1') THEN
  IF(NUMFLDS>0.AND..NOT.ALLOCATED(YDGFL%GFL)) THEN
    CALL ABOR1('GP_MODEL: GFL NOT ALLOCATED')
  ENDIF
  IF(LPC_FULL.AND.LSLAG.AND.(LEPHYS.OR.LMPHYS).AND..NOT.ALLOCATED(YDGFL%GFLPT)) THEN
    CALL ABOR1('GP_MODEL: GFLPT NOT ALLOCATED')
  ENDIF
  IF(LPC_FULL.AND..NOT.LTWOTL.AND..NOT.ALLOCATED(YDGFL%GFLPC)) THEN
    CALL ABOR1('GP_MODEL: GFLPC NOT ALLOCATED FOR 3TL PC SCHEME')
  ENDIF
ENDIF

CALL GSTATS(1228,0)
IF(.NOT.ALLOCATED(YDGMV%GMVT1))  THEN
  ALLOCATE(YDGMV%GMVT1(NPROMA,NFLEVG,YT1%NDIM,NGPBLKS))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
  DO J=1,NGPBLKS
    YDGMV%GMVT1(:,:,:,J)=0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
ENDIF
IF(.NOT.ALLOCATED(YDGMV%GMVT1S)) THEN
  ALLOCATE(YDGMV%GMVT1S(NPROMA,YT1%NDIMS,NGPBLKS))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
  DO J=1,NGPBLKS
    YDGMV%GMVT1S(:,:,J)=0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
ENDIF
IF(.NOT.ALLOCATED(YDGFL%GFLT1))  THEN
  ALLOCATE(YDGFL%GFLT1(NPROMA,NFLEVG,NDIM1,NGPBLKS))
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
  DO J=1,NGPBLKS
    YDGFL%GFLT1(:,:,:,J)=0.0_JPRB
  ENDDO
!$OMP END PARALLEL DO
ENDIF
CALL GSTATS(1228,1)

IF (LCANARI .AND. LHOOK) CALL DR_HOOK('GP_MODEL',1,ZHOOK_HANDLE)
IF (LCANARI) RETURN

CALL GSTATS(1228,0)
ALLOCATE (ZSLBUF1(YRSL%NASLB1,NFLDSLB1))
IF (YRSL%NSLPAD > 0)THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
  DO J=1,NFLDSLB1
    PSLBUF1(:,J)=HUGE(ZZZ)
  ENDDO
!$OMP END PARALLEL DO
ENDIF

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(J)
DO J=1,NGPBLKS
  PSLBUF2(:,:,J)=0.0_JPRB
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1228,1)

IF(CDCONF(6:6) == 'V' .AND. LESMOS) THEN
  LESMOS_ACTIVE=.TRUE.
ELSE
  LESMOS_ACTIVE=.FALSE.
ENDIF

IF(NCONF==302 .AND. LUSE_SMOS) THEN
  LESMOS_SEKF=.TRUE.
ELSE
  LESMOS_SEKF=.FALSE.
ENDIF

ALLOCATE( ZSMOS_OBS_BUF(NGPTOT,0:NPOL_MAX-1,NANG_MAX) )
ALLOCATE( ISMOS_BUF(NGPTOT,0:NPOL_MAX-1,NANG_MAX) )
ALLOCATE( ZSMOS_TB_BUF(NGPTOT,0:NPOL_MAX-1,NANG_MAX) )
ALLOCATE( ZSMOS_ANGLE(NGPTOT,0:NPOL_MAX-1,NANG_MAX) )
ALLOCATE( ZSMOS_FARAD(NGPTOT,0:NPOL_MAX-1,NANG_MAX) )
ALLOCATE( ZSMOS_GEOMET(NGPTOT,0:NPOL_MAX-1,NANG_MAX) )

IF( (LIFSTRAJ .OR. LIFSMIN) .AND. LEGBRAD .AND. &
 & MOD((NSTEP+1)*NINT(TSPHY),NPRACCL) == 0 .AND. NSTEP < NSTOP)THEN
  LEGBRAD_ACTIVE=.TRUE.
ELSE
  LEGBRAD_ACTIVE=.FALSE.
ENDIF
ALLOCATE( ZGBRAD_OBS_BUF(NGPTOT) )
ALLOCATE( ZGBRAD_RR_BUF(NGPTOT) )
ALLOCATE( IGBRAD_BUF(NGPTOT) )

IF( (LIFSTRAJ .OR. LIFSMIN) .AND. LERAINGG .AND. &
 & MOD((NSTEP+1)*NINT(TSPHY),3600) == 0 .AND. NSTEP < NSTOP)THEN
  LERAINGG_ACTIVE=.TRUE.
ELSE
  LERAINGG_ACTIVE=.FALSE.
ENDIF
ALLOCATE( ZRAINGG_OBS_BUF(NGPTOT,NACCLX) )
ALLOCATE( ZRAINGG_RR_BUF(NGPTOT,NACCLX) )
ALLOCATE( IRAINGG_BUF(NGPTOT,NACCLX) )

!     ------------------------------------------------------------------
!*       2.    AROME/ALARO EXTERNALIZED SURFACE
!     -----------------------------------------------------------------

! THIS HAS BEEN MOVED UNDER APL_AROME IN THE NPROMA LOOP

IF(LPC_FULL.AND.LTWOTL.AND.LEPHYS)THEN
  CALL DEFINE_POINTERS_MP9
ENDIF

! fill NOXA array - has to be done before CPG because SL Buffers are set in there
IF (LCHEM_NOXADV) THEN
  CALL CHEM_NOXADV( 1, GFL, YDGFL%GFLT1)
ENDIF

!     ------------------------------------------------------------------
!*        CELLULAR AUTOMATON SCHEME (FOR ALARO CONVECTION)
!     ------------------------------------------------------------------

!  (Must be called outside the SM-parallel region as it issues MPI comms.)
IF(.NOT.LECMWF .AND. LCUCONV_CA) CALL CUCONVCA(YDGMV,NSTEP)

!     ------------------------------------------------------------------
!*       3.    DYNAMICS
!     ------------------------------------------------------------------

IF (.NOT.LR2D) THEN

  CALL CPG_DRV(YDGMV,YDSURF,&
   & CDCONF(4:4),LD_DFISTEP,YRGSGEOM,YRCSGEOM,YROROG,YRSL,LLRETCFOU,LLWRTCFOU0, &
   & IGPCOMP,GFLSLP,SAVTEND,GMVTNDHD_DDH,GFLTNDHD_DDH,YGPSDT%GP2D,SD_PF, &
   & GMV,GMVS,GFL,GFLPC,GFLPT, &
   & SP_SB,SP_SG,SP_RR,SD_VF,SD_VP,SD_VV,SD_VH,SD_VA,SD_VC, &
   & SD_VD,SD_SFL,SD_SFO,SD_XA,SD_DI, &
   & EMTD,EMTU,TRSW,RMOON,GMVTNDSI_DDH, &
   & YRTRC%GDEOSI,YRTRC%GUEOSI,YRTRC%GMU0,YRTRC%GMU0_MIN,YRTRC%GMU0_MAX, &
   & YRTRC%GDEOTI,YRTRC%GDEOTI2,YRTRC%GUEOTI,YRTRC%GUEOTI2,YRTRC%GEOLT,YRTRC%GEOXT, &
   & YRTRC%GRPROX,YRTRC%GMIXP,YRTRC%GFLUXC,YRTRC%GRSURF, &
   & PSLBUF1,PSLBUF2,YDGMV%GMVT1,YDGMV%GMVT1S,YDGFL%GFLT1,ZEXTRADYN, &
   & GMVTNDSL_DDH,GFLTNDSL_DDH,PTRAJEC)

ELSE
!$OMP PARALLEL PRIVATE(ICEND,IBL,ZSLBUF1AUX)
!$OMP DO SCHEDULE(STATIC,1)
  DO JKGLO=1,IGPCOMP,NPROMA
    ICEND=MIN(NPROMA,IGPCOMP-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1

    CALL CPG2(YDGMV,CDCONF(4:4),ICEND,JKGLO,&
     & ZSLBUF1AUX,PSLBUF2(1,1,IBL),GMV(:,:,:,IBL),GMVS(:,:,IBL),&
     & YRGSGEOM(IBL),YRCSGEOM(IBL),YROROG(IBL),&
     & GMV(:,:,YT0%MU,IBL)  ,GMV(:,:,YT0%MV,IBL),&
     & GMV(:,:,YT0%MUL,IBL) ,GMV(:,:,YT0%MVL,IBL),&
     & GMV(:,:,YT0%MDIV,IBL),GMV(:,:,YT0%MVOR,IBL),&
     & GMVS(:,YT0%MSP,IBL)  ,GMVS(:,YT0%MSPL,IBL),&
     & GMVS(:,YT0%MSPM,IBL),&
     & GMV(:,:,YT9%MU,IBL)  ,GMV(:,:,YT9%MV,IBL),&
     & GMV(:,:,YT9%MDIV,IBL),GMV(:,:,YT9%MSPNL,IBL),&
     & GMVS(:,YT9%MSP,IBL)  ,GMVS(:,YT9%MSPL,IBL),&
     & GMVS(:,YT9%MSPM,IBL),&
     & YDGMV%GMVT1(:,:,YT1%MU,IBL),YDGMV%GMVT1(:,:,YT1%MV,IBL),&
     & YDGMV%GMVT1S(:,YT1%MSP,IBL),PTRAJEC%SLAG(IBL))  

    ! move data from blocked form to latitude (NASLB) form
    IF (LSLAG) THEN
      DO JROF=JKGLO,MIN(JKGLO-1+NPROMA,IGPCOMP)
        PSLBUF1(YRSL%NSLCORE(JROF),:)=ZSLBUF1AUX(JROF-JKGLO+1,:)
      ENDDO
    ENDIF
  ENDDO
!$OMP END DO
!$OMP END PARALLEL
ENDIF ! LR2D

!     ------------------------------------------------------------------
!*       4.     ECMWF RADIATION
!     ------------------------------------------------------------------

IF (.NOT.LR2D) THEN
  IF ((LEPHYS.OR.LAQUA).AND.LAGPHY.AND.LERADI.AND.(.NOT.LPHYLIN)) THEN
    IF (NRADFR == 0 ) THEN
      CALL ABOR1('GP_MODEL: NRADFR=0 !')
    ELSEIF (MOD(NSTEP,NRADFR) == 0) THEN
      IF (LPC_FULL) THEN
        LL_CALLRADDRV=(NCURRENT_ITER == NSITER)
      ELSE
        LL_CALLRADDRV=.TRUE.
      ENDIF
      IF (LL_CALLRADDRV) THEN
        CALL GSTATS(8,2)
        CALL GSTATS(13,0)
        CALL RADDRV(YDFIELDS%YRGMV,YDFIELDS%YRSURF,NGPTOT,NFLDSLB2,NGPBLKS,GMV,GMVS,PSLBUF2,GFL)
        CALL GSTATS(13,1)
        CALL GSTATS(8,3)
        ! UNCOMMENT THE FOLLOWING LINE TO GET FORECAST DAYS PER DAY STATS
        ! SINCE THE PREVIOUS RADIATION STEP (USEFUL WHEN BENCHMARKING)
        ! IF( NCONF==1 ) CALL FORECAST_DAYS_CALC
      ENDIF
    ENDIF
  ENDIF
ENDIF

!IF (LCOUPLO4_ENV) THEN
!  ! call of oasis4 exchange - get chemistry
!  CALL COUPLO4_EXCHANGE(1)
!ENDIF


!     ------------------------------------------------------------------
!*       5.     SEMI-LAGRANGIAN INTERPOLATION
!     ------------------------------------------------------------------

IF (LSLAG) THEN
  IF (LSLPHY) THEN
    ALLOCATE (ZPBUP9(NPROMA,NFLEVG,NGPBLKS))
    ALLOCATE (ZPBVP9(NPROMA,NFLEVG,NGPBLKS))
    ALLOCATE (ZPBTP9(NPROMA,NFLEVG,NGPBLKS))
    ALLOCATE (ZPBGFLP9(NPROMA,NFLEVG,NUMFLDS,NGPBLKS))
  ELSE
    ! minimal alloc to avoid false alarms with bound checking option
    IF (.NOT.LR2D) THEN
      ALLOCATE (ZPBUP9(1,NFLEVG,NGPBLKS))
      ALLOCATE (ZPBVP9(1,NFLEVG,NGPBLKS))
      ALLOCATE (ZPBTP9(1,NFLEVG,NGPBLKS))
      ALLOCATE (ZPBGFLP9(1,NFLEVG,NUMFLDS,NGPBLKS))
    ENDIF
  ENDIF
ENDIF


IF (.NOT.LR2D) THEN

  IVSEPC(:) = 0
  IVSEPL(:) = 0

  LL_CALL_SL=LSLAG
  IF(LL_CALL_SL) THEN

    !FIELDS: PSLBUF1 contains PB1 fields to be interpolated (input)
    !FIELDS: PSLBUF2 contains PB2 fields (input and output)

    IF (NOPT_MEMORY == 0) THEN
      CALL CALL_SL_HEAP(YDGMV,YDGFL%GFL,YRSL,&
       & IVSEPC,IVSEPL,PSLBUF1,PSLBUF2,YDGMV%GMVT1,YDGMV%GMVT1S,YDGFL%GFLT1,&
       & GFLPC,KL0,PLSCAW,ZPBUP9,ZPBVP9,ZPBTP9,ZPBGFLP9)
    ELSE
      CALL CALL_SL_STACK(YDGMV,YDGFL%GFL,YRSL,&
       & IVSEPC,IVSEPL,PSLBUF1,PSLBUF2,YDGMV%GMVT1,YDGMV%GMVT1S,YDGFL%GFLT1,&
       & GFLPC,KL0,PLSCAW,ZPBUP9,ZPBVP9,ZPBTP9,ZPBGFLP9)
    ENDIF

!------------------------------------------------------------------
!*  TRACER MASS FIXER - MADE OPTIONAL THROUGH LTRCMFIX
!   A FIX FOR A LOSS OR GAIN OF MASS DUE TO THE ADVECTION SCHEME ONLY
!------------------------------------------------------------------
    IF (LTRCMFIX.OR.LADVNEGFIX) &
     & CALL TRMFIXERS(YDFIELDS%YRGMV,LL_CALL_SL,KL0,PLSCAW,PSLBUF1,YRSL,GMVS,YDGMV%GMVT1S, &
     & GFL,YDGFL%GFLT1,ZEXTRADYN)

    IF (NMFDIAGLEV>0) CALL GMASSDIAG(YDGMV,GMVS, YDGMV%GMVT1S, GFL, YDGFL%GFLT1)

  ENDIF

  CALL GSTATS(8,2)
  CALL GSTATS(10,0)

! copy ozone 203 into chemistry O3 in stratosphere 
  IF (LMCC_COMPO .AND. LCHEM_ANAO3 ) CALL CPICGFL(YDGFL%GFLT1)

  ! reset NO and NO2 arrays
  IF (LCHEM_NOXADV) THEN
    CALL CHEM_NOXADV(2,GFL,YDGFL%GFLT1)
  ENDIF

  IF(CDCONF(6:6) == 'V' .AND. LERAIN .AND. LRTSETUP .AND. (&
       & NUPTRA == 0 .OR. NUPTRA == MUPTRA) ) THEN

    LERAIN_ACTIVE=.TRUE.

    ! Prevent load balancing on final trajectory (no
    ! time-consuming 1D-Var retrievals are made.)
    IF (NUPTRA == MUPTRA) LERAIN_LB=.FALSE.

    CALL GP_PTR_SSMI
    CALL GP_SSMI

    ! Count number of active observations
    ICNT=0
    DO J=1,NGPTOT
      DO JSTREAM1D=1,STREAM1D_NUM
        IF (STREAM1D_MODE(JSTREAM1D) == STREAM1D_ACTIVE ) THEN
          IF(RAIN_2DCHAN_GP(J,JSTREAM1D,1,M_TB_OB) /= 0.0_JPRB) THEN
            ICNT=ICNT+1
          ENDIF
        ENDIF
      ENDDO
    ENDDO
    IFIRST=IFIRST+1
    CALL GSTATS(704,0)
    CALL MPL_BARRIER(CDSTRING='GP_MODEL:')
    CALL GSTATS(704,1)

    CALL MPL_ALLGATHERV(ICNT,ICNTA,CDSTRING='GP_MODEL:')

    !--- Load Balancing
    IF(LERAIN_LB) CALL ONEDVAR_RAINTB_PRC(ICNTA)
  ELSE
    LERAIN_ACTIVE=.FALSE.
  ENDIF

  ! COLLECT SMOS DATA IN GRID POINT
  IF(LESMOS_ACTIVE.OR.LESMOS_SEKF) THEN
    IF(LSCREEN.OR.LESMOS_SEKF)THEN
      CALL SMOS_PROCESS(ZSMOS_OBS_BUF,ISMOS_BUF,ZSMOS_ANGLE,ZSMOS_FARAD,ZSMOS_GEOMET)
    ENDIF
  ENDIF

  IF(LEGBRAD_ACTIVE) THEN
    IF(LSCREEN)THEN
      CALL GBRAD_GET(ZGBRAD_OBS_BUF,IGBRAD_BUF)
    ELSE
      CALL GBRAD_GET_TL(ZGBRAD_OBS_BUF,IGBRAD_BUF)
    ENDIF
  ENDIF

IF(LERAINGG_ACTIVE) THEN
  IF(LSCREEN)THEN
    CALL RAINGG_GET(ZRAINGG_OBS_BUF,IRAINGG_BUF)
  ELSE
    CALL RAINGG_GET_TL(ZRAINGG_OBS_BUF,IRAINGG_BUF)
  ENDIF
ENDIF

  !   ------------------------------------------------------------------
  !*     6.    ECMWF Physics
  !   ------------------------------------------------------------------

  IF( LGPSTRESS ) THEN
    CALL GPSTRESS(YDGMV,GMV,GMVS,POUT=ZOUT)
  ENDIF

  IF((LEPHYS.OR.LAQUA.OR.LHELDSUAREZ) .AND. LAGPHY) THEN
    IF ((LPC_FULL.AND.(NCURRENT_ITER == NSITER)).OR.(.NOT.LPC_FULL)) THEN
      IF (LCUCONV_CA) CALL CUCONVCA(YDGMV,NSTEP) !update CA
      CLCONF=CDCONF(4:4)
      CALL EC_PHYS_DRV(YDGMV,YDSURF,CLCONF,PSLBUF2,ZPBUP9,ZPBVP9,ZPBTP9,ZPBGFLP9,ZEXTRADYN,SD_PF, &
          & GMV,GMVS,YDGMV%GMVT1,YDGMV%GMVT1S,&
          & YDGFL%GFLT1,GFLPT,GFL,GFLSLP,&
          & SP_SB,SP_SG,SP_SL,SP_RR,&
          & SP_EP,SP_X2,&
          & SD_VF,SD_VN,SD_VD,&
          & SD_WS,SD_WW,&
          & SD_XA,SD_X2,&
          & SP_OM,SD_V2,SD_V3,&!KPP
          & ZSMOS_OBS_BUF,ZSMOS_TB_BUF,ZSMOS_ANGLE,ZSMOS_FARAD,ZSMOS_GEOMET,&
          & ISMOS_BUF,&
          & ZGBRAD_OBS_BUF,ZGBRAD_RR_BUF,&
          & IGBRAD_BUF,&
          & ZRAINGG_OBS_BUF,ZRAINGG_RR_BUF,&
          & IRAINGG_BUF,PTRAJEC)
    ENDIF
  ENDIF

  IF (ALLOCATED(ZPBUP9)) DEALLOCATE(ZPBUP9)
  IF (ALLOCATED(ZPBVP9)) DEALLOCATE(ZPBVP9)
  IF (ALLOCATED(ZPBTP9)) DEALLOCATE(ZPBTP9)
  IF (ALLOCATED(ZPBGFLP9)) DEALLOCATE(ZPBGFLP9)

  IF (LESMOS_ACTIVE)THEN
    IF (LSCREEN) THEN
       CALL SMOS_UPDATE(ZSMOS_TB_BUF,ISMOS_BUF)
    ENDIF
  ENDIF

  IF(LERAIN_ACTIVE)THEN
    CALL GP_SSMI_INV
  ENDIF

  IF(LEGBRAD_ACTIVE)THEN
    CALL GBRAD_PUT(ZGBRAD_RR_BUF,IGBRAD_BUF)
  ENDIF

! IF (LCOUPLO4_ENV) THEN
!   ! call of oasis4 exchange - put meteo
!   CALL COUPLO4_EXCHANGE(2)
! ENDIF

  IF(LERAINGG_ACTIVE)THEN
    CALL RAINGG_PUT(ZRAINGG_RR_BUF,IRAINGG_BUF)
  ENDIF

  !   ------------------------------------------------------------------
  !*     7.    TRANSFER TO PUT1 ARRAYS
  !   ------------------------------------------------------------------


  LLCONFX=(CDCONF(4:4)=='X')
  CALL CPGLAG(YDGMV,IGPCOMP,LLCONFX,YRGSGEOM,YROROG,&
     & GMV,GMVS,PSLBUF2,YDGFL%GFLT1,YDGMV%GMVT1,YDGMV%GMVT1S,GFL,&
     & GMVTNDSL_DDH,GFLTNDSL_DDH,PTRAJEC,PGPSTRESS=ZOUT)

  CALL GSTATS(10,1)
  CALL GSTATS(8,3)

  IF (LFINDVSEP) THEN
    DO IBL=1,NGPBLKS
      NVSEPC=MAX(NVSEPC,IVSEPC(IBL))
      NVSEPL=MAX(NVSEPL,IVSEPL(IBL))
    ENDDO
  ENDIF

ELSE

  IF (LSLAG) THEN
    IF (NPROC > 1) THEN
      LLINC = .FALSE.
      CALL SLCOMM(YRSL,IDUMARR,NFLDSLB1,LLINC,0,PSLBUF1)
    ENDIF
    CALL SLEXTPOL(YRSL,NFLDSLB1,IDUMARR,1,RPARSL1,PSLBUF1)
  ENDIF
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    CALL CPG2LAG(YDGMV,ICEND,YRSL,YRGSGEOM(IBL),YRCSGEOM(IBL),&
     & PSLBUF1,PSLBUF2(1,1,IBL),GMV(:,:,:,IBL),GMVS(:,:,IBL),&
     & YDGMV%GMVT1(:,:,YT1%MU,IBL),YDGMV%GMVT1(:,:,YT1%MV,IBL),YDGMV%GMVT1S(:,YT1%MSP,IBL))
  ENDDO

ENDIF ! LR2D

DEALLOCATE(ZGBRAD_OBS_BUF,ZGBRAD_RR_BUF,IGBRAD_BUF)
DEALLOCATE(ZRAINGG_OBS_BUF,ZRAINGG_RR_BUF,IRAINGG_BUF)
DEALLOCATE(ZSMOS_OBS_BUF,ISMOS_BUF,ZSMOS_TB_BUF,ZSMOS_ANGLE, &
          & ZSMOS_FARAD,ZSMOS_GEOMET)

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GP_MODEL',1,ZHOOK_HANDLE)
END SUBROUTINE GP_MODEL
