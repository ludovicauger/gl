SUBROUTINE SUJBWAVGEN(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDML_GCONF,YD_JB_STRUCT)

!      SUJBWAVGEN - Generate Covariance matrices for wavelet Jb

!     Purpose: Generate statistics for wavelet Jb
!     -------

!     Interface: called from SUJBWAVELET
!     ---------

!     Author: Mike Fisher 98-06-23
!     ------

!     Modifications:
!     -------------
!     02-Fev-2000  M.Hamrud  :  Removal of MYSENDA etc.
!     22-Aug-2000  M.Fisher  :  Removal of call to SUJBCOSU. (It spoils
!                               the vertical matrices for large scales.)
!     01-Sep-2000  D.Dent    :  Convert from MPE to MPL
!     26-Oct-2000  M.Fisher  :  Distributed the matrices over PEs
!     03-Dec-2001  M.Fisher  :  Omega-equation balance operator
!     01-Oct-2003  M.Hamrud  :  CY28 Cleaning
!     10-Jan-2004  M.Hamrud  :  CY28R1 Cleaning
!     24-Mai-2004  E.Holm    :  Add ozone change of variable 
!        Nov-2006  K.Yessad  :  Check that the matrix entering EIGENMD is positive
!                               definite.
!     14-Dec-2007  E.Holm    :  Add to FQSIGMA interface (T^b, rh^b) and
!                               change from rh to (q/q_s)_unbal. Simplify
!                               retaining in-memory version only.
!     20-Avr-2010  H.Varella :  Lines 516 and 549 commented to avoid the
!                               problem of unassociated SPJB%SP1D field
!     10-Sep-2012  M.Bonavita :  Faster I/O 
!     16-Jan-2013  E.Holm    :  Read separate spectral/gridpoint variable files
!                               and rename variables for clarity,
!                               interpolation (filtering) during read-in.
!                               Humidity transform into jbchvar.
!!!!        May-2011  H.Varella :  Optimization of the reading cost and introduction
!!!!                               of the LJBWFDMEM option to manage memory
!!!!        Jan-2012  H.Varella :  LJBWHYB option to calculate hybrid perturbations
!     01-Feb-2013  M.Bonavita :  Covariance computation with weighted samples
!     15-Feb-2103  M.Fisher   : CVA_DATA
!     T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     Oct-2014  M.Bonavita :    Hybrid JB from input JB file + online ensemble
!     04-Feb-2015  E. Holm    : Introduce LONLINEWEIGHTED_HYBRID_JB
!     16-Feb-2015  E. Holm    : Power-spectrum calculation parallel
!      6-Aug-2015  E. Holm    : Taper ALPHA to zero above 1hPa if L_TAPER_ALPHA_HYBRID_JB
!                               (only for global profiles/spectra)
!        May-2016  O. Marsden : Removed redundant geometry arguments


!     End Modifications
!     ------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD   , ONLY : FIELDS
USE MTRAJ_MOD    , ONLY : MTRAJ
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK,  DR_HOOK
USE YOMLUN       , ONLY : NULOUT, NULERR
USE YOMFGER      , ONLY : JPMAXVAR
USE YOMJG        , ONLY : TYPE_JB_STRUCT, TYPE_JBCHVAR
USE YOMCVA       , ONLY : CVA_DATA
USE YOMCT0       , ONLY : NINTERPTRAJ 
USE YOMMPI       , ONLY : MREALT
USE YOMWAVELET   , ONLY : TYPE_WAVELETJB_VCOR_STRUCT  
USE MPL_MODULE   , ONLY : MPL_SEND, MPL_RECV, MPL_BARRIER, MPL_BROADCAST, MPL_GATHERV
USE YOMMP0       , ONLY : NPROC, MYPROC
USE YOMCST       , ONLY : RV, RCPV, RETV, RCW, RCS, RLVTT, RLSTT, RTT,&
 & RALPW, RBETW, RGAMW, RALPS, RBETS, RGAMS, RALPD, RBETD, RGAMD, RA
USE YOETHF       , ONLY : R2ES, R3LES, R3IES, R4LES, R4IES, R5LES, R5IES, R5ALVCP,&
 & R5ALSCP, RALVDCP, RALSDCP, RTWAT, RTICE, RTICECU, RTWAT_RTICE_R, RTWAT_RTICECU_R
USE YOM_GRIB_CODES      , ONLY : NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, NGRBLNSP
USE IOSTREAM_MIX , ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, IO_GET,&
 & CLOSE_IOSTREAM, CLOSE_IOREQUEST, TYPE_IOSTREAM , TYPE_IOREQUEST,&
 & IO_INQUIRE
USE YOM_GRID_BICONSERV , ONLY : RGPPRS_HR, RGPPRS_LR
USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
TYPE(TYPE_JB_STRUCT),INTENT(INOUT) :: YD_JB_STRUCT

INTEGER(KIND=JPIM) ::      J, JLEV, INM, JN, JSCALE, IFL,&
 & JKGLO, ISTC, IENDC, JDATE, JMEMBER, INFCDIFFS,&
 & INGPBLKS, IOFF, IBL, ICEND, IGPTOT, INAVG,&
 & IFCEBO3, JROF, JFIELD, IPTJB, IPTJBVO, IPTJBD, IPTJBT, IPTJBQ, IPTJBO3,&
 & IGFL, IT, IQ, IO3, IISP, IPTFCE, ILENG, ILENL,&
 & IGRIBJB, IGPTOTG_HR, IOMASTER, ITAG, IARR(1),&
 & I2DSPIN, I3DSPIN, IGRIB2DSP(JPMAXVAR),IGRIB3DSP(JPMAXVAR),&
 & I2DGGIN, I3DGGIN, IGRIB2DGG(JPMAXVAR),IGRIB3DGG(JPMAXVAR), ILEVS2DGG(JPMAXVAR),&
 & ILEVS3D(YDGEOMETRY%YRDIMV%NFLEVG),IBSET3D(YDGEOMETRY%YRDIMV%NFLEVG),&
 & JMLOC, IM, JIR, JPROC, INOFF, INOFFG, IOFFG, IRECVOFF, IRECVLEV, ISTLEV, IPSP, IDUM, IV,&
 & ILEV, IRECVCOUNTS(NPROC),IRECV(NPROC),ISEND(1), JLEVTOP, JLEVBOT
REAL(KIND=JPRB) :: ZNDIFFS, ZPOLE, ZFILT, ZWEIGHT_SUM, ZWINDOW,&
  & ZGP(2), ZGFL, ZGFLR, ZVARLIM(YD_JB_STRUCT%CONFIG%N_SPJB_VARS), ZMFACT,&
  & ZPRES00, ZPTOP, ZPBOT, ZX
REAL(KIND=JPRB),ALLOCATABLE :: ZZP(:,:),ZGSPA3(:,:,:), ZGSPA2(:,:),&
 & ZSPA3(:,:,:), ZSPA2(:,:), ZFGSCNM(:,:), ZFGSCNMG(:), ZFGSCNML(:), ZRECV(:),&
 & ZSPAVG3(:,:,:), ZSPAVG2(:,:), ZPSPEC(:,:),ZFCE(:,:), ZDIV(:,:),&
 & ZSP3IN(:,:,:,:),ZSP2IN(:,:,:), ZSP3INU(:,:,:,:),ZSP2INU(:,:,:),&
 & ZSPMEAN3(:,:,:), ZSPMEAN2(:,:), ZSPDIF3(:,:,:), ZSPDIF2(:,:),&
 & ZGPMEAN3(:,:,:), ZGPMEAN2(:,:,:), ZGPDIF3(:,:,:), ZGPDIF2(:,:,:),&
 & ZGP3IN(:,:,:,:,:), ZGP2IN(:,:,:,:), ZGP2_HR(:,:,:), ZWEIGHT(:), ZALPHATAPE(:)
REAL(KIND=JPRB),ALLOCATABLE :: ZSP3MEM(:,:,:,:),ZSP2MEM(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE  :: ZGP7(:,:,:)
INTEGER(KIND=JPIM) :: IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_NS_T, &
                    & IOFF_EW_U, IOFF_EW_V, IOFF_EW_T
CHARACTER (LEN = 16) ::  CLFILE
CHARACTER (LEN = 18) ::  CLGGFILE
LOGICAL :: LLEVI,LLEVN,LLEVZ, LLWEIGHTS
REAL(KIND=JPRB) :: ZHOOK_HANDLE
TYPE(TYPE_IOSTREAM)  :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST
                  
!     ------------------------------------------------------------------

#include "dir_trans.h"

#include "abor1.intfb.h"
#include "balomega.intfb.h"
#include "balomegatl.intfb.h"
#include "balnonlin.intfb.h"
#include "balnonlintl.intfb.h"
#include "balstat.intfb.h"
#include "balverti.intfb.h"
#include "cvargptl.intfb.h"
#include "eigenmd.intfb.h"
#include "fcttre.func.h"
#include "fcttrm.func.h"
#include "fjbchvar.func.h"
#include "inv_trans.h"
#include "jbchvar.intfb.h"
#include "pe2set.intfb.h"
#include "read_spec.intfb.h"
#include "scalefe.intfb.h"
#include "sqrtfe.intfb.h"
!#include "stepo.intfb.h"
#include "sujbwavvc.intfb.h"
#include "sujbwavwri.intfb.h"
#include "suprffce.intfb.h"
#include "transinv_wavelet.intfb.h"
#include "wavxform.intfb.h"
#include "write_spec.intfb.h"

#ifdef __INTEL_COMPILER
!-- Even the next line does not help here for Intel compiler !!
!INTRINSIC :: SHAPE ! Fails with Intel compiler as it thinks we use ATLAS shape function
#endif

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV,  &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM,  &
 & YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP, YDVAB=>YDGEOMETRY%YRVAB) 
ASSOCIATE(NPROMA=>YDDIM%NPROMA, NRESOL=>YDDIM%NRESOL, NSMAX=>YDDIM%NSMAX, &
 & NSPEC2=>YDDIM%NSPEC2, NSPEC2G=>YDDIM%NSPEC2G, NUMP=>YDDIM%NUMP, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & MYMS=>YDLAP%MYMS, NASM0=>YDLAP%NASM0, &
 & NBSETLEV=>YDMP%NBSETLEV, NPSP=>YDMP%NPSP, NPSURF=>YDMP%NPSURF, &
 & NPTRLL=>YDMP%NPTRLL, NUMLL=>YDMP%NUMLL)
!----------------------------------------------------------------------
! 1. Setup
!----------------------------------------------------------------------
IPTJBVO = HUGE(IPTJBVO)
IPTJBD  = HUGE(IPTJBD)
IPTJBT  = HUGE(IPTJBT)
IPTJBQ  = HUGE(IPTJBQ)
IPTJBO3 = HUGE(IPTJBO3)
IT      = HUGE(IT)
IQ      = HUGE(IQ)
IO3     = HUGE(IO3)
IISP    = HUGE(IISP)
I2DSPIN   = 0
I3DSPIN   = 0
I2DGGIN   = 0
I3DGGIN   = 0
ZVARLIM(:) = 5.0_JPRB
ALLOCATE(ZALPHATAPE(NFLEVG))
ZALPHATAPE(:)=1.0_JPRB
!    ------------------------------------------------------------------
!    1.0 Taper alpha to zero in mesosphere, from 0 at ca. 20Pa to 1 at ca. 100Pa
!        Only for global profiles/spectra
!    ------------------------------------------------------------------
IF (YD_JB_STRUCT%WJBCONF%L_TAPER_ALPHA_HYBRID_JB .AND. YD_JB_STRUCT%WJBCONF%LHYBRID_JB) THEN
  ZPRES00 = 101325._JPRB
  ZPTOP = 20._JPRB
  ZPBOT = 100._JPRB
  JLEVTOP = 1
  JLEVBOT = 1
  DO JLEV = 1, NFLEVG
    IF (YDVAB%VAH(JLEV)+YDVAB%VBH(JLEV)*ZPRES00 < ZPTOP) JLEVTOP=JLEV
    IF (YDVAB%VAH(JLEV)+YDVAB%VBH(JLEV)*ZPRES00 < ZPBOT) JLEVBOT=JLEV+2
  ENDDO
  WRITE(NULOUT,*) 'SUJBWAVGEN: Reducing errors between JEVTOP, JLEVBOT:', JLEVTOP, JLEVBOT
  IF (JLEVTOP < JLEVBOT) THEN
    DO JLEV = JLEVTOP, JLEVBOT
      ZX = ACOS(-1._JPRB)*(REAL(JLEV-JLEVTOP,JPRB)/REAL(JLEVBOT-JLEVTOP,JPRB)-0.5_JPRB)
      ZALPHATAPE(JLEV)=0.5_JPRB*(1._JPRB+SIN(ZX))
    ENDDO
  ENDIF
  IF (JLEVTOP > 1) ZALPHATAPE(1:JLEVTOP)=1.0E-9_JPRB
ENDIF
!    ------------------------------------------------------------------
!    1.1 Setup for reading files:
!        - YD_JB_STRUCT%WJBCONF%LEDA_READ_AV=.false. : input spectral files
!        - YD_JB_STRUCT%WJBCONF%LEDA_READ_AV=.true. : input spectral and gridpoint
!            files at original resolution (to be interpolated and
!            and filtered with iostream on reading):
!            - spectral        YD_JB_STRUCT%WJBCONF%CINBGSTATES
!                              Spectral variables
!            - gridpoint 'gp'//YD_JB_STRUCT%WJBCONF%CINBGSTATE  
!                              Gridpoint variables + gp copy of T/LNSP
!    ------------------------------------------------------------------
!        --------------------------------------------------------------
!        1.1.1 GRIB id's for spectral only states
!        --------------------------------------------------------------
IF (.NOT. YD_JB_STRUCT%WJBCONF%LEDA_READ_AV) THEN
  DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
    IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      I2DSPIN=I2DSPIN+1
      IGRIB2DSP(I2DSPIN)=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
    ELSE
      I3DSPIN=I3DSPIN+1
      IGRIB3DSP(I3DSPIN)=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
    ENDIF
  ENDDO
!        --------------------------------------------------------------
!        1.1.2 GRIB id's for spectral+gridpoint states (T/lnps in both)
!        --------------------------------------------------------------
ELSEIF (YD_JB_STRUCT%WJBCONF%LEDA_READ_AV) THEN
  DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
    IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      I2DSPIN=I2DSPIN+1
      IGRIB2DSP(I2DSPIN)=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
      IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
        I2DGGIN=I2DGGIN+1
        IGRIB2DGG(I2DGGIN)=IGRIB2DSP(I2DSPIN)
        ILEVS2DGG(I2DGGIN)=1
      ENDIF
    ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN
      I3DGGIN=I3DGGIN+1
      IGRIB3DGG(I3DGGIN)=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
    ELSE
      I3DSPIN=I3DSPIN+1
      IGRIB3DSP(I3DSPIN)=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
      IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
        I3DGGIN=I3DGGIN+1
        IGRIB3DGG(I3DGGIN)=IGRIB3DSP(I3DSPIN)
      ENDIF
    ENDIF
  ENDDO
ENDIF
!        --------------------------------------------------------------
!        1.1.3 Setup pointers etc for the different control variables
!        --------------------------------------------------------------
DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBVO) THEN
    IPTJBVO = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBD) THEN
    IPTJBD  = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
    IPTJBT  = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    IT      = 1+NFLEVG*(IPTJBT-1)
  ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBLNSP) THEN
    IISP=YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
    IPTJBQ  = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    IQ      = 1+NFLEVG*(IPTJBQ-1)
    ZVARLIM(JFIELD) = 4.5_JPRB
  ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
    IPTJBO3 = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    IO3     = 1+NFLEVG*(IPTJBO3-1)
  ENDIF
ENDDO
!    ------------------------------------------------------------------
!    1.2 Allocate memory to store the vectors
!    ------------------------------------------------------------------
INFCDIFFS = (YD_JB_STRUCT%WJBCONF%N_BGMEMBERS-1)*YD_JB_STRUCT%WJBCONF%N_BGDATES

!        --------------------------------------------------------------
!        1.2.1 Spectral memory
!        --------------------------------------------------------------

ALLOCATE (ZSP3IN(NFLEVL,NSPEC2,I3DSPIN,2))
ALLOCATE (ZSP2IN(NSPEC2,I2DSPIN,2))
#ifdef __INTEL_COMPILER
WRITE (NULOUT,'(A,8(1X,I8))')'ALLOCATED SPECTRAL INPUT 3D',SIZE(ZSP3IN)
WRITE (NULOUT,'(A,8(1X,I8))')'ALLOCATED SPECTRAL INPUT 2D',SIZE(ZSP2IN)
#else
WRITE (NULOUT,'(A,8(1X,I8))')'ALLOCATED SPECTRAL INPUT 3D',SIZE(ZSP3IN),SHAPE(ZSP3IN)
WRITE (NULOUT,'(A,8(1X,I8))')'ALLOCATED SPECTRAL INPUT 2D',SIZE(ZSP2IN),SHAPE(ZSP2IN)
#endif
IF (.NOT. YD_JB_STRUCT%CONFIG%LJB_TLBALSTAT) THEN
  ALLOCATE (ZSP3INU(NFLEVL,NSPEC2,I3DSPIN,2))
  ALLOCATE (ZSP2INU(NSPEC2,I2DSPIN,2))
ENDIF

ALLOCATE (ZSPAVG3(NFLEVL,NSPEC2,CVA_DATA%NVA3D))
ALLOCATE (ZSPAVG2(NSPEC2,CVA_DATA%NVA2D))
ZSPAVG3(:,:,:) = 0.0_JPRB
ZSPAVG2  (:,:) = 0.0_JPRB
IF (YD_JB_STRUCT%WJBCONF%LJBWFDMEM) THEN
  ALLOCATE (ZSP3MEM(NFLEVL,NSPEC2,CVA_DATA%NVA3D,INFCDIFFS))
  ALLOCATE (ZSP2MEM(NSPEC2,CVA_DATA%NVA2D,INFCDIFFS))
ENDIF

ALLOCATE (ZSPMEAN3(NFLEVL,NSPEC2,CVA_DATA%NVA3D))
ALLOCATE (ZSPMEAN2(NSPEC2,CVA_DATA%NVA2D))
ALLOCATE (ZSPDIF3 (NFLEVL,NSPEC2,CVA_DATA%NVA3D))
ALLOCATE (ZSPDIF2 (NSPEC2,CVA_DATA%NVA2D))
ZSPMEAN3(:,:,:) = 0.0_JPRB
ZSPMEAN2  (:,:) = 0.0_JPRB
ZSPDIF3 (:,:,:) = 0.0_JPRB
ZSPDIF2   (:,:) = 0.0_JPRB
IF (YD_JB_STRUCT%CONFIG%L_JBVCOORD) ALLOCATE (YD_JB_STRUCT%JB_DATA%BLTOP(NGPTOT))

!        --------------------------------------------------------------
!        1.2.2 Gridpoint memory
!        --------------------------------------------------------------
INGPBLKS = (NGPTOT+NPROMA-1)/NPROMA
ALLOCATE (ZGPMEAN3(NPROMA,NFLEVG*CVA_DATA%NVA3D,INGPBLKS))
ALLOCATE (ZGPMEAN2(NPROMA,CVA_DATA%NVA2D,INGPBLKS))
ALLOCATE (ZGPDIF3 (NPROMA,NFLEVG*CVA_DATA%NVA3D,INGPBLKS))
ALLOCATE (ZGPDIF2 (NPROMA,CVA_DATA%NVA2D,INGPBLKS))
IF (YD_JB_STRUCT%WJBCONF%LEDA_READ_AV) THEN
  ALLOCATE (ZGP3IN (NGPTOT,NFLEVG,I3DGGIN,1,2))
  ALLOCATE (ZGP2IN (NGPTOT,I2DGGIN,1,2))
#ifdef __INTEL_COMPILER
  WRITE (NULOUT,'(A,8(1X,I8))')'ALLOCATED GRIDPOINT INPUT 3D',SIZE(ZGP3IN)
  WRITE (NULOUT,'(A,8(1X,I8))')'ALLOCATED GRIDPOINT INPUT 2D',SIZE(ZGP2IN)
#else
  WRITE (NULOUT,'(A,8(1X,I8))')'ALLOCATED GRIDPOINT INPUT 3D',SIZE(ZGP3IN),SHAPE(ZGP3IN)
  WRITE (NULOUT,'(A,8(1X,I8))')'ALLOCATED GRIDPOINT INPUT 2D',SIZE(ZGP2IN),SHAPE(ZGP2IN)
#endif
ENDIF
!              Gridpoint memory - for conserving interpolation
IF (ALLOCATED(RGPPRS_HR)) DEALLOCATE(RGPPRS_HR)
IF (ALLOCATED(RGPPRS_LR)) DEALLOCATE(RGPPRS_LR)

!    ------------------------------------------------------------------
!    1.3 Initialize by zero
!    ------------------------------------------------------------------
YD_JB_STRUCT%JB_DATA%SPJB = 0.0_JPRB
!        Zero FCE%BUF
ALLOCATE (ZFCE(NPROMA,YD_JB_STRUCT%JB_DATA%NOFCEF))
DO JKGLO=1,NGPTOT,NPROMA
  ISTC=1
  IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
  ZFCE(:,:)=0.0_JPRB
  YD_JB_STRUCT%JB_DATA%FCE%BUF (:, :, 1+(JKGLO-1)/YDDIM%NPROMA) = ZFCE
ENDDO
YD_JB_STRUCT%JB_DATA%FCE%LFILLED = .TRUE.

DEALLOCATE (ZFCE)

!    ------------------------------------------------------------------
!    1.4 Define weights to apply to sampled differences
!    ------------------------------------------------------------------
LLWEIGHTS=.FALSE.
IF(LLWEIGHTS) THEN
  ALLOCATE (ZWEIGHT(INFCDIFFS))
  ! Equal Weights
  DO J=1,INFCDIFFS
    ZWEIGHT(J)=1.0_JPRB/REAL(INFCDIFFS,JPRB)
  ENDDO
  ! Exponential Weights
  WRITE (NULOUT,*) 'N_BGDATES is: ', YD_JB_STRUCT%WJBCONF%N_BGDATES
  WRITE (NULOUT,*) 'N_BGSTEPBY is: ', YD_JB_STRUCT%WJBCONF%N_BGSTEPBY
!!  zwindow = REAL(YD_JB_STRUCT%WJBCONF%N_BGDATES*YD_JB_STRUCT%WJBCONF%N_BGSTEPBY, JPRB)
  ZWINDOW = 0.5_JPRB*REAL(YD_JB_STRUCT%WJBCONF%N_BGDATES*YD_JB_STRUCT%WJBCONF%N_BGSTEPBY, JPRB)
  WRITE (NULOUT,*) 'zwindow is: ', ZWINDOW
  DO JDATE=1,YD_JB_STRUCT%WJBCONF%N_BGDATES
    DO JMEMBER=1,YD_JB_STRUCT%WJBCONF%N_BGMEMBERS-1
      ZWEIGHT(JMEMBER+(JDATE-1)*(YD_JB_STRUCT%WJBCONF%N_BGMEMBERS-1)) =&
      & EXP(-(JDATE-1)*YD_JB_STRUCT%WJBCONF%N_BGSTEPBY/ZWINDOW) 
    ENDDO
  ENDDO
  ZWEIGHT(:)=ZWEIGHT(:)/SUM(ZWEIGHT(1:INFCDIFFS))
  DO JDATE=1,YD_JB_STRUCT%WJBCONF%N_BGDATES
    WRITE (NULOUT,*) 'DATE is: ', JDATE,' Members: 1 -',YD_JB_STRUCT%WJBCONF%N_BGMEMBERS-1 ,&
                 & ' j is: ', (JDATE-1)*(YD_JB_STRUCT%WJBCONF%N_BGMEMBERS-1)+1,'-', (&
                 & JDATE-1)*(YD_JB_STRUCT%WJBCONF%N_BGMEMBERS-1)+YD_JB_STRUCT%WJBCONF%N_BGMEMBERS-1,&
      & ' ZWEIGHT is: ', ZWEIGHT((JDATE-1)*(YD_JB_STRUCT%WJBCONF%N_BGMEMBERS-1)+1)
  ENDDO
  ZWEIGHT_SUM=SUM(ZWEIGHT(1:INFCDIFFS))
  ZNDIFFS= ZWEIGHT_SUM/(ZWEIGHT_SUM**2-DOT_PRODUCT(ZWEIGHT(1:INFCDIFFS),ZWEIGHT(1:INFCDIFFS)))
  WRITE (NULOUT,*) 'SUM OF WEIGHTS is: ',ZWEIGHT
  WRITE (NULOUT,*) 'SUM OF SQUARED WEIGHTS is: ',DOT_PRODUCT(ZWEIGHT(1:INFCDIFFS),ZWEIGHT(1:INFCDIFFS))
  WRITE (NULOUT,*) 'zndiffs is: ',ZNDIFFS
ENDIF
!----------------------------------------------------------------------
! 2. Calculate the background differences and their mean
!----------------------------------------------------------------------
WRITE (NULOUT,*) 'Calculating background differences and their mean'
WRITE (NULOUT,*) 'LLWEIGHTS is: ', LLWEIGHTS
IFL = 1
IOMASTER = 1
ITAG=1111
DO JLEV=1,NFLEVG
  ILEVS3D(JLEV)=JLEV
ENDDO
DO JLEV=1,NFLEVG
  IBSET3D(JLEV) = NBSETLEV(ILEVS3D(JLEV))
ENDDO

CALL GSTATS(201,0)

DO JDATE=1,YD_JB_STRUCT%WJBCONF%N_BGDATES
  DO JMEMBER=1,YD_JB_STRUCT%WJBCONF%N_BGMEMBERS

!    ------------------------------------------------------------------
!    2.1 Read in background state
!    ------------------------------------------------------------------

!        --------------------------------------------------------------
!        2.1.1 Spectral part of background state
!        --------------------------------------------------------------
    CALL GSTATS(214,0)
!              Read
    CLFILE = YD_JB_STRUCT%WJBCONF%CINBGSTATES
    WRITE (CLFILE(7:16),'(''m'',I3.3,''_d'',I3.3,'' '')') JMEMBER,JDATE
    WRITE (NULOUT,*) 'reading member - spectral',JMEMBER,' date ',JDATE,' from file ',CLFILE
    CALL FLUSH(NULOUT)
!              --------------------------------------------------------
!              2.1.1.1 Read and truncate spectral background state
!              --------------------------------------------------------
    CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',TRIM(CLFILE),CDMODE='r',&
     & KIOMASTER=IOMASTER)
    CALL SETUP_IOREQUEST(YL_IOREQUEST,'SPECTRAL_FIELDS',LDGRIB=.TRUE.,CDLEVTYPE='ML',&
     & LDINTERP=.TRUE.,&
     & KGRIB3D=IGRIB3DSP(1:I3DSPIN),KLEVS3D=ILEVS3D,KBSET3D=IBSET3D,&
     & KGRIB2D=IGRIB2DSP(1:I2DSPIN),KSMAX=NSMAX)
    CALL IO_GET(YL_IOSTREAM,YL_IOREQUEST,PR2=ZSP2IN(:,:,IFL),PR3=ZSP3IN(:,:,:,IFL))
    CALL CLOSE_IOREQUEST(YL_IOREQUEST)
    CALL CLOSE_IOSTREAM(YL_IOSTREAM)
    CALL GSTATS(214,1)

!        --------------------------------------------------------------
!        2.1.2 Gridpoint part of background state
!        --------------------------------------------------------------
    CALL GSTATS(215,0)
    IF (YD_JB_STRUCT%WJBCONF%LEDA_READ_AV) THEN
!              Read
      CLGGFILE = 'gp'//YD_JB_STRUCT%WJBCONF%CINBGSTATES
      WRITE (CLGGFILE(9:18),'(''m'',I3.3,''_d'',I3.3,'' '')') JMEMBER,JDATE
      WRITE (NULOUT,*) 'reading member - gridpoint ',JMEMBER,' date ',JDATE,'from file ',CLGGFILE
!              --------------------------------------------------------
!              2.1.2.1 Read hres global gridpoint surface pressure and 
!                      put on each processor for conserving interpolation
!              --------------------------------------------------------
      CALL GSTATS(216,0)
      IF (JMEMBER==1 .AND. NINTERPTRAJ==3) THEN
        CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',CLGGFILE,CDMODE='r',KIOMASTER=IOMASTER)
        CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,&
                           & KGRIB2D=IGRIB2DGG(1:I2DGGIN),KLEVS2D=ILEVS2DGG(1:I2DGGIN),KCHUNKSIZE=1)
        CALL IO_INQUIRE(YL_IOSTREAM,YL_IOREQUEST,KPTS=IGPTOTG_HR)
        CALL CLOSE_IOREQUEST(YL_IOREQUEST)
        CALL CLOSE_IOSTREAM(YL_IOSTREAM)
        IF (NPROC > 1) THEN
          ITAG=ITAG+1
          IF(MYPROC == IOMASTER) IARR(1)=IGPTOTG_HR
          CALL MPL_BROADCAST(IARR,KROOT=IOMASTER,KTAG=ITAG,CDSTRING='SUJBWAVGEN')
          IGPTOTG_HR=IARR(1)
        ENDIF
        IF (.NOT. ALLOCATED(ZGP2_HR)) ALLOCATE(ZGP2_HR(IGPTOTG_HR,I2DGGIN,1))
        IF (.NOT. ALLOCATED(RGPPRS_HR)) ALLOCATE(RGPPRS_HR(IGPTOTG_HR))
        CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',CLGGFILE,CDMODE='r',KIOMASTER=IOMASTER)
        CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,KPROMA=IGPTOTG_HR,&
                           & KGRIB2D=IGRIB2DGG(1:I2DGGIN),KLEVS2D=ILEVS2DGG(1:I2DGGIN),LDISTRIBUTE=.FALSE.,KCHUNKSIZE=1)
        CALL IO_GET(YL_IOSTREAM,YL_IOREQUEST,PR3=ZGP2_HR)
        CALL CLOSE_IOREQUEST(YL_IOREQUEST)
        CALL CLOSE_IOSTREAM(YL_IOSTREAM)
        IF(MYPROC == IOMASTER) THEN
          DO J = 1, I2DGGIN
            IF (IGRIB2DGG(J)==NGRBLNSP) THEN
              RGPPRS_HR(1:IGPTOTG_HR)=EXP(ZGP2_HR(1:IGPTOTG_HR,J,1))
            ENDIF
          ENDDO
        ENDIF
        IF(NPROC >1) THEN
          ITAG = ITAG+1
          CALL MPL_BROADCAST(RGPPRS_HR(1:IGPTOTG_HR),KTAG=ITAG,KROOT=IOMASTER,CDSTRING='SUJBWAVGEN')
        ENDIF
      ENDIF
      CALL GSTATS(216,1)
!              --------------------------------------------------------
!              2.1.2.2 Read, interpolate and save gridpoint part
!                      needed from background state
!              --------------------------------------------------------
      CALL GSTATS(217,0)
      CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',CLGGFILE,CDMODE='r',KIOMASTER=IOMASTER)
      CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,KPROMA=NGPTOT,&
                         & KGRIB3D=IGRIB3DGG(1:I3DGGIN),KGRIB2D=IGRIB2DGG(1:I2DGGIN),KLEVS2D=ILEVS2DGG(1:I2DGGIN),&
                         & LDINTERP=.TRUE.,KTYPE_INTERP=NINTERPTRAJ)
      CALL IO_GET(YL_IOSTREAM,YL_IOREQUEST,PR3=ZGP2IN(:,:,:,IFL),PR4=ZGP3IN(:,:,:,:,IFL))
      CALL GSTATS(217,1)
      CALL CLOSE_IOREQUEST(YL_IOREQUEST)
      CALL CLOSE_IOSTREAM(YL_IOSTREAM)
    ENDIF  
    CALL GSTATS(215,1)
!    ------------------------------------------------------------------
!    2.2 Mean and difference of background states
!    ------------------------------------------------------------------
    IF (JMEMBER>1) THEN

!        --------------------------------------------------------------
!        2.2.1 Spectral background state mean and difference
!        --------------------------------------------------------------
      DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
        IGRIBJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
        IPTJB   = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
        DO J = 1, I3DSPIN
          IF (IGRIBJB==IGRIB3DSP(J)) THEN
            ZSPMEAN3(:,:,IPTJB) = 0.5_JPRB*( ZSP3IN(:,:,J,IFL) + ZSP3IN(:,:,J,3-IFL) )
            ZSPDIF3 (:,:,IPTJB) = ( ZSP3IN(:,:,J,IFL) - ZSP3IN(:,:,J,3-IFL) )
          ENDIF
        ENDDO
      ENDDO 
      IF (NPSP==1) THEN
        ZSPMEAN2(:,:) = 0.5_JPRB*( ZSP2IN(:,:,IFL) + ZSP2IN(:,:,3-IFL) )
        ZSPDIF2 (:,:) = ( ZSP2IN(:,:,IFL) - ZSP2IN(:,:,3-IFL) ) 
      ENDIF
!        --------------------------------------------------------------
!        2.2.2 Gridpoint part of background state mean and difference
!        --------------------------------------------------------------

      IF (.NOT. YD_JB_STRUCT%WJBCONF%LEDA_READ_AV) THEN
!              --------------------------------------------------------
!              2.2.2.1 Transform to gridpoint space from spectral
!                      if only spectral input files
!              --------------------------------------------------------
        CALL TRANSINV_WAVELET(YDGEOMETRY,0, ZSPMEAN3, ZSPMEAN2, ZGPMEAN3, ZGPMEAN2, YD_JB_STRUCT)
        CALL TRANSINV_WAVELET(YDGEOMETRY,0, ZSPDIF3 , ZSPDIF2 , ZGPDIF3 , ZGPDIF2, YD_JB_STRUCT)

!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ICEND,ISTC,JLEV,JROF,&
!$OMP& JFIELD,IBL,IPTJB,IGFL,ZGP)
        DO JKGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          ISTC=1
          DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
            IBL     = (JKGLO-1)/NPROMA+1
            IPTJB   = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
            IGFL    = 1+NFLEVG*(IPTJB-1)
            IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN
              DO JLEV=1,NFLEVG
                DO JROF=ISTC,ICEND
                  ZGP(1) = MAX(0._JPRB, ZGPMEAN3(JROF,IGFL+JLEV-1,IBL)+0.5_JPRB*ZGPDIF3(JROF,IGFL+JLEV-1,IBL))
                  ZGP(2) = MAX(0._JPRB, ZGPMEAN3(JROF,IGFL+JLEV-1,IBL)-0.5_JPRB*ZGPDIF3(JROF,IGFL+JLEV-1,IBL))
                  ZGPMEAN3(JROF,IGFL+JLEV-1,IBL) = 0.5_JPRB*(ZGP(1)+ZGP(2))
                  ZGPDIF3 (JROF,IGFL+JLEV-1,IBL) =          (ZGP(1)-ZGP(2))
                ENDDO
              ENDDO
            ENDIF
          ENDDO
        ENDDO
!$OMP END PARALLEL DO

      ELSEIF (YD_JB_STRUCT%WJBCONF%LEDA_READ_AV) THEN
!              --------------------------------------------------------
!              2.2.2.2 Directly if gridpoint input files available
!              --------------------------------------------------------
!              2D-fields
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ICEND,ISTC,JROF,&
!$OMP& JFIELD,IBL,J,IGRIBJB,IPTJB)
        DO JKGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          ISTC=1
          DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
            IBL     = (JKGLO-1)/NPROMA+1
            IGRIBJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
            IPTJB   = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
            DO J = 1, I2DGGIN
              IF (IGRIBJB==IGRIB2DGG(J)) THEN
                DO JROF=ISTC,ICEND
                  ZGPMEAN2(JROF,IPTJB,IBL) = 0.5_JPRB*(  ZGP2IN(JKGLO+JROF-1,J,1,IFL)&
                                                     & + ZGP2IN(JKGLO+JROF-1,J,1,3-IFL) )
                  ZGPDIF2 (JROF,IPTJB,IBL) =             ZGP2IN(JKGLO+JROF-1,J,1,IFL)&
                                                     & - ZGP2IN(JKGLO+JROF-1,J,1,3-IFL)
                ENDDO
              ENDIF
            ENDDO
          ENDDO
        ENDDO
!$OMP END PARALLEL DO
!              3D-fields
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ICEND,ISTC,JLEV,JROF,&
!$OMP& JFIELD,IBL,J,IGRIBJB,IPTJB,IGFL)
        DO JKGLO=1,NGPTOT,NPROMA
          ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
          ISTC=1
          DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
            IBL     = (JKGLO-1)/NPROMA+1
            IGRIBJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
            IPTJB   = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
            IGFL    = 1+NFLEVG*(IPTJB-1)
            DO J = 1, I3DGGIN
              IF (IGRIBJB==IGRIB3DGG(J)) THEN
                DO JLEV=1,NFLEVG
                  DO JROF=ISTC,ICEND
                    ZGPMEAN3(JROF,IGFL+JLEV-1,IBL) = 0.5_JPRB*(  ZGP3IN(JKGLO+JROF-1,JLEV,J,1,IFL)&
                                                             & + ZGP3IN(JKGLO+JROF-1,JLEV,J,1,3-IFL) )
                    ZGPDIF3 (JROF,IGFL+JLEV-1,IBL) =             ZGP3IN(JKGLO+JROF-1,JLEV,J,1,IFL)&
                                                             & - ZGP3IN(JKGLO+JROF-1,JLEV,J,1,3-IFL)
                  ENDDO
                ENDDO
              ENDIF
            ENDDO
          ENDDO
        ENDDO
!$OMP END PARALLEL DO
 
      ENDIF
 
    ENDIF

!    ------------------------------------------------------------------
!    2.3 Calculate pressure on Jb vertical levels for vertical coordinate
!        transform
!    ------------------------------------------------------------------
!   EH: Not needed? Can we use the calculation done in pregprh, 
!   maybe including bl-topcalculation there?
    IF (YD_JB_STRUCT%CONFIG%L_JBVCOORD) THEN
!      SPA7%SP3D(:,:,:) = YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
!      IF (NPSP==1) SPA7%SP2D(:,:) = YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)
      CALL ABOR1 ('SUJBWAVGEN: BROKEN: CONVERT JB VERT COORD TO USE SPA3JB/SPA2JB')
!      CALL STEPO(YDFIELDS,YDMTRAJ,'0IB00H000')
    ENDIF

!    ------------------------------------------------------------------
!    2.4 Apply "balance" operators
!    ------------------------------------------------------------------

!        --------------------------------------------------------------
!        2.4.1 Apply gridpoint "balance" change of variable
!        --------------------------------------------------------------
    IF (JMEMBER>1) THEN
      CALL GSTATS(218,0)
!              --------------------------------------------------------
!              2.4.1.1 Change of variable
!              --------------------------------------------------------
      IF (YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM) THEN
        DO JKGLO=1,NGPTOT,NPROMA
          ICEND = MIN(NPROMA,NGPTOT-JKGLO+1)
          IBL   = (JKGLO-1)/NPROMA+1
          CALL JBCHVAR(YDGEOMETRY,YDML_GCONF%YGFL,ICEND,ZGPDIF3(:,IT:IT+NFLEVG-1,IBL),&
                     & ZGPDIF3(:,IQ:IQ+NFLEVG-1,IBL),ZGPDIF3(:,IO3:IO3+NFLEVG-1,IBL),&
                     & ZGPMEAN3(:,IT:IT+NFLEVG-1,IBL),ZGPMEAN3(:,IQ:IQ+NFLEVG-1,IBL),&
                     & ZGPMEAN3(:,IO3:IO3+NFLEVG-1,IBL),ZGPMEAN2(:,IISP,IBL),&
                     & ZGPMEAN3(:,IT:IT+NFLEVG-1,IBL),ZGPMEAN3(:,IQ:IQ+NFLEVG-1,IBL),&
                     & ZGPMEAN3(:,IO3:IO3+NFLEVG-1,IBL),ZGPMEAN2(:,IISP,IBL),YD_JB_STRUCT)
        ENDDO
      ENDIF
!              --------------------------------------------------------
!              2.4.1.2  Limit gridpoint fields before transform
!              --------------------------------------------------------
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JKGLO,ICEND,ISTC,JLEV,JROF,&
!$OMP& JFIELD,IBL,J,IPTJB,IGFL,ZGFL,ZGFLR)
      DO JKGLO=1,NGPTOT,NPROMA
        ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
        ISTC=1
        DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
          IBL=(JKGLO-1)/NPROMA+1
          IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN
            IPTJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
            IGFL  = 1+NFLEVG*(IPTJB-1)
            DO JLEV=1,NFLEVG
              DO JROF=1,ICEND
                ZGFL = ZGPDIF3 (JROF,IGFL+JLEV-1,IBL)
                ZGFLR = ABS(ZGFL)-ZVARLIM(JFIELD)
                IF (ZGFLR>0.) ZGPDIF3 (JROF,IGFL+JLEV-1,IBL) =&
                             & SIGN(1._JPRB,ZGFL)*(ZVARLIM(JFIELD)+ZGFLR/(1._JPRB+ZGFLR))
              ENDDO
            ENDDO
          ENDIF
        ENDDO
      ENDDO
!$OMP END PARALLEL DO
!              --------------------------------------------------------
!              2.4.1.3  Transform gp part to spectral background state
!              --------------------------------------------------------
      IF (.NOT.(ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%Q))) THEN
        CALL ABOR1('SUJBWAVGEN: YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM REQUIRES Q IN JB')
      ENDIF
      DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
        IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN
          IPTJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
          IGFL  = 1+NFLEVG*(IPTJB-1)
          CALL DIR_TRANS (PGP=ZGPDIF3(:,IGFL:IGFL+NFLEVG-1,:),&
                    & PSPSCALAR=ZSPDIF3(:,:,IPTJB), KRESOL=NRESOL, KPROMA=NPROMA, KVSETSC=NBSETLEV)
        ENDIF
      ENDDO
      CALL GSTATS(218,1)
      
    ENDIF

!        --------------------------------------------------------------
!        2.4.2 Apply full balance operator (or TL, see 2.4.3)
!        --------------------------------------------------------------
    CALL GSTATS(219,0)
    IF (.NOT. YD_JB_STRUCT%CONFIG%LJB_TLBALSTAT) THEN
!              --------------------------------------------------------
!              2.4.2.1 State into YD_JB_STRUCT%JB_DATA%SPJB%SP3D/SP2D
!                      Note: gridpoint file input, e. g.
!                            ozone, not used in the balance operator,
!                            BALVERTI will need redesign.
!              --------------------------------------------------------
      IF (NPSP==1) YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:) = ZSP2IN(:,:,IFL)
      DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
        IGRIBJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
        IPTJB   = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
        DO J = 1, I3DSPIN
          IF (IGRIBJB==IGRIB3DSP(J)) THEN
            YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,IPTJB)=ZSP3IN(:,:,J,IFL)
          ENDIF
        ENDDO
      ENDDO
        
      IF (.NOT.YD_JB_STRUCT%CONFIG%LJB_UNIVARIATE) THEN
!              --------------------------------------------------------
!              2.4.2.2 Apply the balance operator
!              --------------------------------------------------------
!                      Omega equation
        IF (YD_JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
          ALLOCATE (ZDIV(NFLEVL,NSPEC2))
          IF (.NOT.(ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%VOR).AND.&
                  & ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%T).AND.&
                  & ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%DIV)     ) ) THEN
            CALL ABOR1('SUJBWAVGEN: YD_JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE REQUIRES VOR, T AND DIV IN JB')
          ENDIF
          CALL BALOMEGA(YDGEOMETRY,YD_JB_STRUCT%JB_DATA%SPJB%VOR,&
                       & YD_JB_STRUCT%JB_DATA%SPJB%T,ZDIV)
          YD_JB_STRUCT%JB_DATA%SPJB%DIV(:,:) =&
                       & YD_JB_STRUCT%JB_DATA%SPJB%DIV(:,:) - ZDIV(:,:)
          DEALLOCATE (ZDIV)
        ENDIF
!                      Nonlinear or quasi-geostrophic balance
        ALLOCATE (ZZP(NFLEVG,NSPEC2))
        IF (YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE) THEN
          IF (.NOT.(ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%VOR))) THEN
            CALL ABOR1('SUJBWAVGEN: BALNONLIN REQUIRES VORTICITY IN JB')
          ENDIF
          CALL BALNONLIN(YDGEOMETRY,YD_JB_STRUCT%JB_DATA%SPJB%VOR,ZZP)
        ELSE
          IF (.NOT.(ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%VOR).AND.&
                  & ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%DIV)     ) ) THEN
            CALL ABOR1('SUJBWAVGEN: BALSTAT REQUIRES VOR AND DIV IN JB')
          ENDIF
          CALL BALSTAT(YDGEOMETRY,&
                      & YD_JB_STRUCT%JB_DATA%SPJB%VOR,YD_JB_STRUCT%JB_DATA%SPJB%DIV,&
                      & ZZP,YD_JB_STRUCT%JB_DATA%BFACT1,YD_JB_STRUCT%JB_DATA%BFACT2)
        ENDIF
!                      Vertical (hydrostatic etc) balance
        IF (.NOT.ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%T).OR. (&
          & NPSP==1.AND..NOT.ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%SP))) THEN
          CALL ABOR1('SUJBWAVGEN: BALVERTI REQUIRES T AND LNSP IN JB')
        ENDIF
        CALL BALVERTI(YDGEOMETRY,YD_JB_STRUCT,ZZP,YD_JB_STRUCT%JB_DATA%SPJB)
        DEALLOCATE (ZZP)
      ENDIF
!              --------------------------------------------------------
!              2.4.2.3 Interpolate onto Jb vertical levels
!              --------------------------------------------------------
      IF (YD_JB_STRUCT%CONFIG%L_JBVCOORD) THEN
        CALL ABOR1 ('SUJBWAVGEN: BROKEN: CONVERT TO USE SPA3JB/SPA2JB')
!        CALL STEPO(YDFIELDS,YDMTRAJ,'0AA00NAA0')
      ENDIF
!              --------------------------------------------------------
!              2.4.2.4 Save current background state
!              --------------------------------------------------------
      IF (NPSP==1) ZSP2INU(:,:,IFL)   = YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)
      DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
        IGRIBJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
        IPTJB   = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
        DO J = 1, I3DSPIN
          IF (IGRIBJB==IGRIB3DSP(J)) THEN
            ZSP3INU(:,:,J,IFL) = YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,IPTJB)
          ENDIF
        ENDDO
      ENDDO
!              --------------------------------------------------------
!              2.4.2.5 Calculate differences
!              --------------------------------------------------------
      IF (JMEMBER>1) THEN
        IF (NPSP==1) YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:) =&
                               & ZSP2INU(:,:,IFL) - ZSP2INU(:,:,3-IFL)
        DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
          IGRIBJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
          IPTJB   = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
          IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_GPGFL) THEN 
            YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,IPTJB) = ZSPDIF3(:,:,IPTJB)
          ELSE
            DO J = 1, I3DSPIN
              IF (IGRIBJB==IGRIB3DSP(J)) THEN
                YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,IPTJB) =&
                           & ZSP3INU(:,:,J,IFL) - ZSP3INU(:,:,J,3-IFL)
              ENDIF
            ENDDO
          ENDIF
        ENDDO
      ENDIF

!        --------------------------------------------------------------
!        2.4.3 Apply the TL balance operator (or full, see 2.4.2)
!        --------------------------------------------------------------
    ELSEIF (YD_JB_STRUCT%CONFIG%LJB_TLBALSTAT) THEN
!              --------------------------------------------------------
!              2.4.3.1 Differences into states
!              --------------------------------------------------------
      IF (JMEMBER>1) THEN
        YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) = ZSPDIF3(:,:,:)
        IF (NPSP==1) YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:) = ZSPDIF2(:,:)
        IF (.NOT.YD_JB_STRUCT%CONFIG%LJB_UNIVARIATE) THEN
!              --------------------------------------------------------
!              2.4.3.2 Apply the balance operator
!              --------------------------------------------------------

          IF (YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE .OR. YD_JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
            ALLOCATE(ZGP7(NPROMA, 9*NFLEVG, (NGPTOT+NPROMA-1)/NPROMA))
            ALLOCATE (ZDIV(NFLEVL,NSPEC2))
            ZDIV(:,:) = 0.0_JPRB
            CALL INV_TRANS (PSPVOR=ZSPMEAN3(:,:,IPTJBVO), PSPDIV=ZDIV,&
                          & PSPSCALAR=ZSPMEAN3(:,:,IPTJBT),&
                          & LDUVDER=.TRUE., LDSCDERS=.TRUE., LDVORGP=.TRUE., LDDIVGP=.TRUE.,&
                          & KRESOL=NRESOL, KPROMA=NPROMA, KVSETUV=NBSETLEV, KVSETSC=NBSETLEV, PGP=ZGP7)  
            IOFF_VOR  = 0
            IOFF_DIV  = NFLEVG
            IOFF_U    = 2*NFLEVG
            IOFF_V    = 3*NFLEVG

            IOFF_NS_T = 5*NFLEVG
            IOFF_EW_U = 6*NFLEVG
            IOFF_EW_V = 7*NFLEVG
            IOFF_EW_T = 8*NFLEVG
          ENDIF
!                      Omega equation
          IF (YD_JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
            IF (.NOT.(ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%VOR).AND.&
                    & ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%T).AND.&
                    & ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%DIV)     ) ) THEN
              CALL ABOR1('SUJBWAVGEN: YD_JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE REQUIRES VOR, T AND DIV IN JB')
            ENDIF
            CALL BALOMEGATL(YDGEOMETRY,YD_JB_STRUCT%JB_DATA%SPJB%VOR,&
                           & YD_JB_STRUCT%JB_DATA%SPJB%T,ZDIV,ZGP7,&
                           & IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_NS_T,&
                           & IOFF_EW_U, IOFF_EW_V, IOFF_EW_T)
            YD_JB_STRUCT%JB_DATA%SPJB%DIV(:,:) =&
                        & YD_JB_STRUCT%JB_DATA%SPJB%DIV(:,:) - ZDIV(:,:)
          ENDIF
!                        Nonlinear or quasi-geostrophic balance
          ALLOCATE (ZZP(NFLEVG,NSPEC2))
          IF (YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE) THEN
            IF (.NOT.(ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%VOR))) THEN
              CALL ABOR1('SUJBWAVGEN: BALNONLINTL REQUIRES VORTICITY IN JB')
            ENDIF
            CALL BALNONLINTL(YDGEOMETRY,YD_JB_STRUCT%JB_DATA%SPJB%VOR,ZZP,ZGP7,&
                           & IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_EW_U, IOFF_EW_V)
          ELSE
            IF (.NOT.(ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%VOR).AND.&
                    & ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%DIV))) THEN
              CALL ABOR1('SUJBWAVGEN: BALSTAT REQUIRES VOR AND DIV IN JB')
            ENDIF
            CALL BALSTAT(YDGEOMETRY,&
                        & YD_JB_STRUCT%JB_DATA%SPJB%VOR,YD_JB_STRUCT%JB_DATA%SPJB%DIV,&
                        & ZZP,YD_JB_STRUCT%JB_DATA%BFACT1,YD_JB_STRUCT%JB_DATA%BFACT2)
          ENDIF
!                        Vertical (hydrostatic etc) balance
          IF (.NOT.ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%T).OR. (&
            & NPSP==1.AND..NOT.ASSOCIATED(YD_JB_STRUCT%JB_DATA%SPJB%SP))) THEN
            CALL ABOR1('SUJBWAVGEN: BALVERTI REQUIRES T AND LNSP IN JB')
          ENDIF
          CALL BALVERTI(YDGEOMETRY,YD_JB_STRUCT,ZZP,YD_JB_STRUCT%JB_DATA%SPJB)
          DEALLOCATE (ZZP)
          IF (YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE .OR. YD_JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
            DEALLOCATE(ZGP7)
            DEALLOCATE(ZDIV)
          ENDIF
        ENDIF
      ENDIF
!              --------------------------------------------------------
!              2.4.3.3 Interpolate onto Jb vertical levels
!              --------------------------------------------------------
      IF (YD_JB_STRUCT%CONFIG%L_JBVCOORD) THEN
        CALL ABOR1 ('SUJBWAVGEN: BROKEN: CONVERT TO USE SPA3JB/SPA2JB')
!        CALL STEPO(YDFIELDS,YDMTRAJ,'0AA00NAA0')
      ENDIF
    ENDIF
    CALL GSTATS(219,1)
   
!    ------------------------------------------------------------------
!    2.5 Update mean difference using the running-mean formula
!        and write differences
!    ------------------------------------------------------------------
    IF (JMEMBER>1) THEN
      INAVG = JMEMBER-1  + (YD_JB_STRUCT%WJBCONF%N_BGMEMBERS-1)*(JDATE-1)
      IF (LLWEIGHTS) THEN
        ZSPAVG3(:,:,:) = ZSPAVG3(:,:,:)&
          & +(YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)-ZSPAVG3(:,:,:))&
          & *ZWEIGHT(INAVG)/SUM(ZWEIGHT(1:INAVG))
        IF (NPSP==1) ZSPAVG2  (:,:) = ZSPAVG2  (:,:)&
          & +(YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)  -ZSPAVG2(:,:)  )&
          & *ZWEIGHT(INAVG)/SUM(ZWEIGHT(1:INAVG))
      ELSE
        ZSPAVG3(:,:,:) = ZSPAVG3(:,:,:)&
          & +(YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)-ZSPAVG3(:,:,:))/REAL(INAVG,JPRB)
        IF (NPSP==1) ZSPAVG2  (:,:) = ZSPAVG2  (:,:)&
          & +(YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)  -ZSPAVG2(:,:)  )/REAL(INAVG,JPRB)
      ENDIF
      IF (.NOT.YD_JB_STRUCT%WJBCONF%LJBWFDMEM) THEN
        CLFILE = 'sujbwavgen_DNNN_'
        WRITE (CLFILE(13:15),'(I3.3)') INAVG
        CALL WRITE_STATE_DIFF(YDGEOMETRY,YDML_GCONF%YRRIP,CLFILE)
      ELSE
        ZSP3MEM(:,:,:,INAVG) = YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
        IF (NPSP==1) ZSP2MEM(:,:,INAVG)   = YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)
      ENDIF
    ENDIF

    IFL = 3-IFL
  ENDDO

ENDDO

CALL GSTATS(201,1)

DEALLOCATE (ZSP3IN)
DEALLOCATE (ZSP2IN)
IF (ALLOCATED(ZSP3INU)) DEALLOCATE (ZSP3INU)
IF (ALLOCATED(ZSP2INU)) DEALLOCATE (ZSP2INU)
DEALLOCATE (ZSPMEAN3)
DEALLOCATE (ZSPMEAN2)
DEALLOCATE (ZSPDIF3)
DEALLOCATE (ZSPDIF2)
DEALLOCATE (ZGPMEAN3)
DEALLOCATE (ZGPMEAN2)
DEALLOCATE (ZGPDIF3)
DEALLOCATE (ZGPDIF2)
IF (ALLOCATED(ZGP3IN)) DEALLOCATE (ZGP3IN)
IF (ALLOCATED(ZGP2IN)) DEALLOCATE (ZGP2IN)
IF (ALLOCATED(RGPPRS_HR)) DEALLOCATE(RGPPRS_HR)
IF (ALLOCATED(RGPPRS_LR)) DEALLOCATE(RGPPRS_LR)
IF (ALLOCATED(ZGP2_HR  )) DEALLOCATE(ZGP2_HR)

WRITE (NULOUT,'('' DEALLOCATED Z/SP/2/3/MEM, Z/SP/GP/MEAN/DIF/2/3 '')')

!       Subtract the mean difference from the differences,
!       and calculate the gridpoint standard deviations

WRITE (NULOUT,*) 'Calculate Sample Gridpoint Standard Deviations'

CALL GSTATS(202,0)

DO J=1,INFCDIFFS
  IF (.NOT.YD_JB_STRUCT%WJBCONF%LJBWFDMEM) THEN
    CLFILE = 'sujbwavgen_DNNN_'
    WRITE (CLFILE(13:15),'(I3.3)') J
    CALL READ_STATE_DIFF(YDMP,CLFILE) ! initialise YD_JB_STRUCT%JB_DATA%SPJB%SP3D and SP2D
    IF (LLWEIGHTS) THEN
      YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) =  SQRT(ZWEIGHT(J)*REAL(INFCDIFFS-1,JPRB))  * (&
                & YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) - ZSPAVG3(:,:,:))
      IF (NPSP==1) YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)   = SQRT(ZWEIGHT(J)*REAL(INFCDIFFS-1,JPRB)) * (&
                & YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:) - ZSPAVG2(:,:))
    ELSE
      YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) =&
                & YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) - ZSPAVG3(:,:,:)
      IF (NPSP==1) YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)   =&
                & YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)  - ZSPAVG2(:,:)
    ENDIF
    CALL WRITE_STATE_DIFF(YDGEOMETRY,YDML_GCONF%YRRIP,CLFILE)
    CALL CVARGPTL(YDGEOMETRY,'S',0,YD_JB_STRUCT,YD_JB_STRUCT%JB_DATA%SPJB%SP3D,&
               & YD_JB_STRUCT%JB_DATA%SPJB%SP2D,YD_JB_STRUCT%JB_DATA%SPJB%SP1D)
  ELSE
    IF (LLWEIGHTS) THEN
      ZSP3MEM(:,:,:,J) = (ZSP3MEM(:,:,:,J) - ZSPAVG3(:,:,:)) * SQRT(ZWEIGHT(J)*REAL(INFCDIFFS-1,JPRB)) 
      IF (NPSP==1) ZSP2MEM(:,:,J) =  (ZSP2MEM(:,:,J) - ZSPAVG2(:,:)) * SQRT(ZWEIGHT(J)*REAL(INFCDIFFS-1,JPRB)) 
    ELSE
      ZSP3MEM(:,:,:,J) =&
                & ZSP3MEM(:,:,:,J) - ZSPAVG3(:,:,:)
      IF (NPSP==1) ZSP2MEM(:,:,J)   =&
                & ZSP2MEM(:,:,J)  - ZSPAVG2(:,:)
    ENDIF
    YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) = ZSP3MEM(:,:,:,J)
    IF (NPSP==1) YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:) = ZSP2MEM(:,:,J)
    CALL CVARGPTL(YDGEOMETRY,'S',0,YD_JB_STRUCT,YD_JB_STRUCT%JB_DATA%SPJB%SP3D,&
               & YD_JB_STRUCT%JB_DATA%SPJB%SP2D,YD_JB_STRUCT%JB_DATA%SPJB%SP1D)
  ENDIF
ENDDO

DEALLOCATE (ZSPAVG3)
DEALLOCATE (ZSPAVG2)

IF (LLWEIGHTS) THEN
  ZWEIGHT_SUM=SUM(ZWEIGHT(1:INFCDIFFS))
  ZNDIFFS= ZWEIGHT_SUM/(ZWEIGHT_SUM**2-DOT_PRODUCT(ZWEIGHT(1:INFCDIFFS),ZWEIGHT(1:INFCDIFFS)))
  ZNDIFFS = ZNDIFFS/REAL(INFCDIFFS-1,JPRB)
ELSE
  ZNDIFFS=1.0_JPRB/REAL(INFCDIFFS-1,JPRB)
ENDIF
WRITE (NULOUT,*) 'VARIANCE RESCALING zndiffs is: ',ZNDIFFS
CALL SCALEFE(YDGEOMETRY,ZNDIFFS,YD_JB_STRUCT)
CALL SQRTFE(YDGEOMETRY,YD_JB_STRUCT)

CALL GSTATS(202,1)

!       Calculate the horizontal correlations and vertical covariances

WRITE (NULOUT,*) 'Calculate Horizontal and Vertical Correlations'

CALL GSTATS(203,0)

ILENG=0
ILENL=0
DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    ILENG=ILENG+1
    IF (NPSP==1) ILENL=ILENL+1
  ELSE
    ILENG=ILENG+NFLEVG
    ILENL=ILENL+NFLEVL
  ENDIF
ENDDO
ALLOCATE (ZFGSCNML(ILENL*(NSMAX+1)))
ALLOCATE (ZFGSCNMG(ILENG*(NSMAX+1)))
ALLOCATE (ZFGSCNM(ILENG,0:NSMAX))
ZFGSCNML(:) = 0.0_JPRB

ALLOCATE (ZGSPA3(NFLEVG,NSPEC2G,CVA_DATA%NVA3D))
ALLOCATE (ZGSPA2(NSPEC2G,CVA_DATA%NVA2D))

DO J=1,INFCDIFFS
  IFL = 1
  IF (.NOT.YD_JB_STRUCT%WJBCONF%LJBWFDMEM) THEN
    CLFILE = 'sujbwavgen_DNNN_'
    WRITE (CLFILE(13:15),'(I3.3)') J
    CALL READ_STATE_DIFF(YDMP,CLFILE)
  ELSE
    YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) = ZSP3MEM(:,:,:,J)
    IF (NPSP==1) YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)   = ZSP2MEM(:,:,J)
  ENDIF

  !YD_JB_STRUCT%JB_DATA%SPJB%SP1D(:,:)   = 0.0_JPRB

!   normalize background difference by background error standard deviation

  CALL GSTATS(209,0)
  CALL CVARGPTL(YDGEOMETRY,'G',0,YD_JB_STRUCT,YD_JB_STRUCT%JB_DATA%SPJB%SP3D,&
               & YD_JB_STRUCT%JB_DATA%SPJB%SP2D,YD_JB_STRUCT%JB_DATA%SPJB%SP1D)
  CALL GSTATS(209,1)

!   accumulate the power spectrum

  CALL GSTATS(210,0)
  IOFF=0
  DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
    IPTJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
    IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
      IF (NPSP == 1) THEN
        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
          DO JIR=0,MIN(IM,1)
            DO JN=IM,NSMAX
              INM=NASM0(IM)+(JN-IM)*2+JIR
              INOFF=IOFF+JN
              ZFGSCNML(INOFF+1) = ZFGSCNML(INOFF+1)&
               & + ZMFACT*YD_JB_STRUCT%JB_DATA%SPJB%SP2D(INM,IPTJB)**2
            ENDDO
          ENDDO
        ENDDO
        IOFF=IOFF+(NSMAX+1)
      ENDIF
    ELSE
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
        DO JIR=0,MIN(IM,1)
          DO JN=IM,NSMAX
            INM=NASM0(IM)+(JN-IM)*2+JIR
            INOFF=IOFF+JN*NFLEVL
            DO JLEV=1,NFLEVL
              ZFGSCNML(INOFF+JLEV) = ZFGSCNML(INOFF+JLEV)&
               & + ZMFACT*YD_JB_STRUCT%JB_DATA%SPJB%SP3D(JLEV,INM,IPTJB)**2
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      IOFF=IOFF+(NSMAX+1)*NFLEVL
    ENDIF
  ENDDO
  CALL GSTATS(210,1)

!   calculate the vertical covariance matrices 

  ALLOCATE (ZSPA3(NFLSUR,NSPEC2,CVA_DATA%NVA3D))
  ALLOCATE (ZSPA2(NSPEC2,CVA_DATA%NVA2D))

  ZSPA3(:,:,:) = YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:)
  IF (NPSP==1) ZSPA2(:,:) = YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:)

  DO JSCALE=1,YD_JB_STRUCT%WJBCONF%N_WAVELET_SCALES+1
    CALL GSTATS(211,0)
    YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) = ZSPA3(:,:,:)
    IF (NPSP==1) YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:) = ZSPA2(:,:)
    CALL WAVXFORM(YDGEOMETRY,JSCALE,YD_JB_STRUCT%JB_DATA%SPJB%SP3D,&
                 & YD_JB_STRUCT%JB_DATA%SPJB%SP2D,YD_JB_STRUCT)

    ZPOLE = 0._JPRB
    DO JN=0,NSMAX
      IF (JSCALE > YD_JB_STRUCT%WJBCONF%N_WAVELET_SCALES) THEN
        ZFILT = YD_JB_STRUCT%WJBDATA%WAVELET_FILTERS(JN,YD_JB_STRUCT%WJBCONF%N_WAVELET_SCALES)
      ELSEIF (JSCALE == 1) THEN
        ZFILT = 1.0_JPRB-YD_JB_STRUCT%WJBDATA%WAVELET_FILTERS(JN,JSCALE)
      ELSE
        ZFILT = (1.0_JPRB-YD_JB_STRUCT%WJBDATA%WAVELET_FILTERS(JN,JSCALE))&
         & *YD_JB_STRUCT%WJBDATA%WAVELET_FILTERS(JN,JSCALE-1)  
      ENDIF
      ZPOLE = ZPOLE + ZFILT*REAL( 2*JN +1, JPRB)
    ENDDO
    ZPOLE = 1.0_JPRB/SQRT(ZPOLE)

    YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) =&
                          & YD_JB_STRUCT%JB_DATA%SPJB%SP3D(:,:,:) * ZPOLE
    IF (NPSP==1) YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:) =&
                           & YD_JB_STRUCT%JB_DATA%SPJB%SP2D(:,:) * ZPOLE
    CALL GSTATS(211,1)

    IGPTOT = YD_JB_STRUCT%GRID_DEFINITION(JSCALE)%NGPTOT
    INGPBLKS = (IGPTOT+NPROMA-1)/NPROMA

    ALLOCATE (ZGPDIF3(NPROMA,NFLEVG*CVA_DATA%NVA3D,INGPBLKS))
    ALLOCATE (ZGPDIF2(NPROMA,CVA_DATA%NVA2D,INGPBLKS))

    CALL GSTATS(212,0)
    CALL TRANSINV_WAVELET(YDGEOMETRY,JSCALE, YD_JB_STRUCT%JB_DATA%SPJB%SP3D,&
                         & YD_JB_STRUCT%JB_DATA%SPJB%SP2D, ZGPDIF3, ZGPDIF2, YD_JB_STRUCT)
    CALL GSTATS(212,1)

    DO JKGLO=1,IGPTOT,NPROMA
      ICEND=MIN(NPROMA,IGPTOT-JKGLO+1)
      IBL=(JKGLO-1)/NPROMA+1
      IOFF=JKGLO

      CALL SUJBWAVVC(YDGEOMETRY,JSCALE,ICEND,&
       & YD_JB_STRUCT%GRID_DEFINITION(JSCALE)%GELAM(IOFF:),&
       & YD_JB_STRUCT%GRID_DEFINITION(JSCALE)%GELAT(IOFF:),&
       & ZGPDIF3(1,1,IBL), ZGPDIF2(1,1,IBL),YD_JB_STRUCT)
    ENDDO

    DEALLOCATE (ZGPDIF2)
    DEALLOCATE (ZGPDIF3)

    CALL MPL_BARRIER (CDSTRING='SUJBWAVGEN')

  ENDDO

  DEALLOCATE (ZSPA3)
  DEALLOCATE (ZSPA2)
ENDDO

DEALLOCATE (ZGSPA3)
DEALLOCATE (ZGSPA2)

CALL GSTATS(203,1)

CALL GSTATS(204,0)

!----------------------------------------------------------------------
! Gather contributions to the power spectrum
!----------------------------------------------------------------------
CALL GSTATS(213,0)
IF (NPROC > 1) THEN
!    ------------------------------------------------------------------
!     Gather counts from each task
!    ------------------------------------------------------------------
  ISEND(1)=SIZE(ZFGSCNML)
  IRECV(:)=1
  CALL MPL_GATHERV(KSENDBUF=ISEND(:),KROOT=1,&
       & KRECVBUF=IRECVCOUNTS(:),KRECVCOUNTS=IRECV(:),&
       & CDSTRING='SUJBWAVGEN: POWERSPEC COUNTS')
  IF(MYPROC == 1) THEN
    ALLOCATE(ZRECV(SUM(IRECVCOUNTS(:))))
  ELSE
    ALLOCATE(ZRECV(1))
  ENDIF

!    ------------------------------------------------------------------
!     Gather power spectrum contributions from each task on master
!    ------------------------------------------------------------------
  CALL MPL_GATHERV(PSENDBUF=ZFGSCNML(:),KROOT=1,&
       & PRECVBUF=ZRECV(:),KRECVCOUNTS=IRECVCOUNTS(:),&
       & CDSTRING='SUJBWAVGEN: POWERSPEC GATHER')

!    ------------------------------------------------------------------
!     Add up power spectrum contributions on master
!    ------------------------------------------------------------------
  ZFGSCNMG(:) = 0.0_JPRB
  IF (MYPROC == 1) THEN
    IRECVOFF=0
    DO JPROC=1,NPROC
!        --------------------------------------------------------------
!         Levels and surface fields for this task
!        --------------------------------------------------------------
      CALL PE2SET(JPROC,IDUM,IDUM,IDUM,IV)
      IRECVLEV=NUMLL(IV)
      ISTLEV=NPTRLL(IV)
      IPSP=NPSURF(IV)
!        --------------------------------------------------------------
!         Sum up
!        --------------------------------------------------------------
      IOFF=0
      IOFFG=0
      DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
        IPTJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
        IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
          IF (IPSP == 1) THEN
            DO JN=0,NSMAX
              INOFFG=IOFFG+JN
              INOFF=IRECVOFF+IOFF+JN
              ZFGSCNMG(INOFFG+1) = ZFGSCNMG(INOFFG+1) + ZRECV(INOFF+1)
            ENDDO
            IOFF=IOFF+(NSMAX+1)
          ENDIF
          IOFFG=IOFFG+(NSMAX+1)
        ELSE
          DO JN=0,NSMAX
            INOFFG=IOFFG+JN*NFLEVG
            INOFF=IRECVOFF+IOFF+JN*IRECVLEV
            DO JLEV=1,IRECVLEV
              ILEV=ISTLEV+JLEV-1
              ZFGSCNMG(INOFFG+ILEV) = ZFGSCNMG(INOFFG+ILEV) + ZRECV(INOFF+JLEV)
            ENDDO
          ENDDO
          IOFF=IOFF+(NSMAX+1)*IRECVLEV
          IOFFG=IOFFG+(NSMAX+1)*NFLEVG
        ENDIF
      ENDDO
      IRECVOFF=IRECVOFF+IRECVCOUNTS(JPROC)
    ENDDO
  ENDIF
  DEALLOCATE(ZRECV)

!    ------------------------------------------------------------------
!     Send power spectrum to all processors
!    ------------------------------------------------------------------
  ITAG=ITAG+1
  CALL MPL_BROADCAST(ZFGSCNMG,KROOT=1,KTAG=ITAG,CDSTRING='SUJBWAVGEN: POWERSPEC SEND')
ELSE
  ZFGSCNMG(:) = ZFGSCNML(:)
ENDIF

!----------------------------------------------------------------------
! Map power spectrum onto global 2D array on each task
!----------------------------------------------------------------------
IOFF=0
IOFFG=0
DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    DO JN=0,NSMAX
      INOFFG=IOFFG+JN
      ZFGSCNM(IOFF+1,JN) = ZFGSCNMG(INOFFG+1)
    ENDDO
    IOFF=IOFF+1
    IOFFG=IOFFG+(NSMAX+1)
  ELSE
    DO JN=0,NSMAX
      INOFFG=IOFFG+JN*NFLEVG
      DO JLEV=1,NFLEVG
        ZFGSCNM(IOFF+JLEV,JN) = ZFGSCNMG(INOFFG+JLEV)
      ENDDO
    ENDDO
    IOFF=IOFF+NFLEVG
    IOFFG=IOFFG+(NSMAX+1)*NFLEVG
  ENDIF
ENDDO
DEALLOCATE(ZFGSCNMG)
DEALLOCATE(ZFGSCNML)
CALL GSTATS(213,1)
!----------------------------------------------------------------------
! End power spectrum 
!----------------------------------------------------------------------

!      Normalize to get the correlation power spectrum

DO J=1,ILENG
  ZPOLE = 0._JPRB
  DO JN=0,NSMAX
    ZPOLE = ZPOLE + ZFGSCNM(J,JN)
  ENDDO
  ZFGSCNM(J,:) = ZFGSCNM(J,:) / ZPOLE
ENDDO

!       Calculate the global mean variance

CALL SUPRFFCE(YDGEOMETRY,YD_JB_STRUCT)

IFCEBO3 = HUGE(IFCEBO3)
DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
    IFCEBO3 = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE
  ENDIF
ENDDO

DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB  = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB
  IPTFCE = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTFCE

  IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    IF (MYPROC==IOMASTER) THEN
      WRITE (NULOUT,*) 'SUJBWAVGEN INPUT FCEMN2D=',YD_JB_STRUCT%JB_DATA%FCEMN2D(IPTJB)
      WRITE (NULOUT,*) 'SUJBWAVGEN ONLINE FCEMN2D=',YD_JB_STRUCT%JB_DATA%FCEIMN(IPTFCE)
    ENDIF      
    IF (YD_JB_STRUCT%WJBCONF%LHYBRID_JB) THEN
      IF (YD_JB_STRUCT%WJBCONF%LONLINEWEIGHTED_HYBRID_JB) THEN
        ! Use online JB STDEV
        YD_JB_STRUCT%JB_DATA%FCEMN2D(IPTJB) = YD_JB_STRUCT%JB_DATA%FCEIMN(IPTFCE)
      ELSE
        ! Merge input wavelet JB and online JB STDEV
        YD_JB_STRUCT%JB_DATA%FCEMN2D(IPTJB) = YD_JB_STRUCT%WJBCONF%ALPHA_HYBRID_JB  * YD_JB_STRUCT%JB_DATA%FCEIMN(IPTFCE)&
                           & + (1.0_JPRB - YD_JB_STRUCT%WJBCONF%ALPHA_HYBRID_JB) * YD_JB_STRUCT%JB_DATA%FCEMN2D(IPTJB)
      ENDIF
    ELSE
      YD_JB_STRUCT%JB_DATA%FCEMN2D(IPTJB) = YD_JB_STRUCT%JB_DATA%FCEIMN(IPTFCE)
    ENDIF
  ELSE
    IF (MYPROC==IOMASTER) THEN
      WRITE (NULOUT,*) 'SUJBWAVGEN INPUT FCEMN3D  ONLINE FCEIMN for GRIB= ', YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
      DO JLEV=1,NFLEVG
        WRITE (NULOUT,*) YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJB),&
                        & YD_JB_STRUCT%JB_DATA%FCEIMN(IPTFCE+JLEV-1)
      ENDDO
    ENDIF      
    IF (YD_JB_STRUCT%WJBCONF%LHYBRID_JB) THEN 
      IF (YD_JB_STRUCT%WJBCONF%LONLINEWEIGHTED_HYBRID_JB) THEN
        ! Use online JB STDEV tapered towards input above 1hPa
        DO JLEV=1,NFLEVG
          YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJB) =&
              &               ZALPHATAPE(JLEV)  * YD_JB_STRUCT%JB_DATA%FCEIMN(IPTFCE+JLEV-1)&
              & + (1.0_JPRB - ZALPHATAPE(JLEV)) * YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJB)
        ENDDO
      ELSE
        ! Merge input wavelet JB and online JB STDEV
        DO JLEV=1,NFLEVG
          YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJB) =&
             &               YD_JB_STRUCT%WJBCONF%ALPHA_HYBRID_JB * ZALPHATAPE(JLEV)  * YD_JB_STRUCT%JB_DATA%FCEIMN(IPTFCE+JLEV-1)&
             & + (1.0_JPRB - YD_JB_STRUCT%WJBCONF%ALPHA_HYBRID_JB * ZALPHATAPE(JLEV)) * YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJB)
        ENDDO
      ENDIF
      ! Taper ozone variance to small values above 1hPa
      IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
        DO JLEV=1,NFLEVG
          YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJB) = YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJB)*ZALPHATAPE(JLEV)
        ENDDO
      ENDIF
      ! Reduce vorticity variance to be a constant fraction of unbal divergence above 1 hPa (=JLEVBOT)
      IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBVO&
        & .AND. YD_JB_STRUCT%WJBCONF%L_TAPER_ALPHA_HYBRID_JB) THEN
        DO JLEV=1,JLEVBOT
          YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJB) = YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEVBOT,IPTJB)&
           & * YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJBD)/YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEVBOT,IPTJBD)
        ENDDO
      ENDIF
    ELSE
      YD_JB_STRUCT%JB_DATA%FCEMN3D(:,IPTJB) = YD_JB_STRUCT%JB_DATA%FCEIMN(IPTFCE:IPTFCE+NFLEVG-1)
    ENDIF
    IF (MYPROC==IOMASTER) THEN
      WRITE (NULOUT,*) 'SUJBWAVGEN FINAL FCEMN3D  for GRIB= ', YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE
      DO JLEV=1,NFLEVG
        WRITE (NULOUT,*) JLEV, YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJB)
      ENDDO
    ENDIF
  ENDIF
ENDDO

!       Convert the correlation power spectrum to a modal spectrum,
!       and take the inverse square root - as required by JGHCOR.

DO J=1,ILENG
  DO JN=0,NSMAX
    ZFGSCNM(J,JN) = SQRT( REAL(2*JN+1,JPRB) / ZFGSCNM(J,JN) )
  ENDDO
ENDDO

!       Copy ZFGSCNM to their proper places in YD_JB_STRUCT%JB_DATA%FGSCNM
!       Correct weighting must be done in terms of power spectrum,
!       pp, rather than modal spectrum pm(n)=sqrt((2n+1)/pp(n)):
!          pp_w = a*pp_day + (1-a)*pp_clim
!       => pm_w = pm_day*pm_clim/sqrt((1-a)*pm_day**2+a*pm_clim**2)
IOFF=0
DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB

  IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
     IF (MYPROC==IOMASTER) THEN
       WRITE (NULOUT,*) 'SUJBWAVGEN INPUT FGSCNM2D  ONLINE ZFGSCNM'
       DO JN=0,NSMAX 
         WRITE (NULOUT,*) YD_JB_STRUCT%JB_DATA%FGSCNM2D(JN,IPTJB),&
                         & ZFGSCNM(IOFF+1,JN)
       ENDDO
     ENDIF      
    IF (YD_JB_STRUCT%WJBCONF%LHYBRID_JB) THEN
      IF (YD_JB_STRUCT%WJBCONF%LONLINEWEIGHTED_HYBRID_JB) THEN
        ! Use online JB Correlation Power Spectra
        YD_JB_STRUCT%JB_DATA%FGSCNM2D(:,IPTJB) = ZFGSCNM(IOFF+1,:)
      ELSE
        ! Merge input wavelet JB and online JB Correlation Power Spectra
        YD_JB_STRUCT%JB_DATA%FGSCNM2D(:,IPTJB) =&
          &  ZFGSCNM(IOFF+1,:)*YD_JB_STRUCT%JB_DATA%FGSCNM2D(:,IPTJB)&
          &  /SQRT( (1.0_JPRB - YD_JB_STRUCT%WJBCONF%ALPHA_HYBRID_JB)*ZFGSCNM(IOFF+1,:)**2&
          &       +            YD_JB_STRUCT%WJBCONF%ALPHA_HYBRID_JB *YD_JB_STRUCT%JB_DATA%FGSCNM2D(:,IPTJB)**2 )
      ENDIF
    ELSE
      YD_JB_STRUCT%JB_DATA%FGSCNM2D(:,IPTJB) = ZFGSCNM(IOFF+1,:)
    ENDIF
    IOFF=IOFF+1
  ELSE
    IF (YD_JB_STRUCT%WJBCONF%LHYBRID_JB) THEN
      IF (YD_JB_STRUCT%WJBCONF%LONLINEWEIGHTED_HYBRID_JB) THEN
        ! Use online JB Correlation Power Spectra,  tapered towards input above 1hPa
        DO JLEV=1,NFLEVG
          YD_JB_STRUCT%JB_DATA%FGSCNM3D(JLEV,:,IPTJB) =&
            &  ZFGSCNM(IOFF+JLEV,:)*YD_JB_STRUCT%JB_DATA%FGSCNM3D(JLEV,:,IPTJB)&
            &  /SQRT( (1.0_JPRB-ZALPHATAPE(JLEV))*ZFGSCNM(IOFF+JLEV,:)**2&
            &       +          ZALPHATAPE(JLEV) *YD_JB_STRUCT%JB_DATA%FGSCNM3D(JLEV,:,IPTJB)**2 )
        ENDDO
      ELSE
        ! Merge input wavelet JB and online JB Correlation Power Spectra
        DO JLEV=1,NFLEVG
          YD_JB_STRUCT%JB_DATA%FGSCNM3D(JLEV,:,IPTJB) =&
            &  ZFGSCNM(IOFF+JLEV,:)*YD_JB_STRUCT%JB_DATA%FGSCNM3D(JLEV,:,IPTJB)&
            &  /SQRT( (1.0_JPRB-YD_JB_STRUCT%WJBCONF%ALPHA_HYBRID_JB*ZALPHATAPE(JLEV))*ZFGSCNM(IOFF+JLEV,:)**2&
            &      +          YD_JB_STRUCT%WJBCONF%ALPHA_HYBRID_JB*ZALPHATAPE(JLEV) *YD_JB_STRUCT%JB_DATA%FGSCNM3D(JLEV,:, &
            &      IPTJB)**2)
        ENDDO
      ENDIF
    ELSE
      YD_JB_STRUCT%JB_DATA%FGSCNM3D(1:NFLEVG,:,IPTJB) = ZFGSCNM(IOFF+1:IOFF+NFLEVG,:)
    ENDIF
    IOFF=IOFF+NFLEVG
  ENDIF
ENDDO

!       Calculate the covariance power spectrum as the product of the
!       correlation power spectrum and the global mean variance
!       We have modal spectrum pm above so power spectrum pp=(2n+1)/pm**2

ALLOCATE (ZPSPEC(SIZE(ZFGSCNM,1),0:NSMAX))

IOFF=0
DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  IPTJB = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB

  IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%L_IN_SPA2) THEN
    DO JN=0,NSMAX
      ZPSPEC(1+IOFF,JN) =   YD_JB_STRUCT%JB_DATA%FCEMN2D(IPTJB)**2&
                        & * REAL(2*JN+1,JPRB)/YD_JB_STRUCT%JB_DATA%FGSCNM2D(JN,IPTJB)**2
    ENDDO
    IOFF=IOFF+1
  ELSE
    DO JLEV=1,NFLEVG
      DO JN=0,NSMAX
        ZPSPEC(JLEV+IOFF,JN) =   YD_JB_STRUCT%JB_DATA%FCEMN3D(JLEV,IPTJB)**2&
                             & * REAL(2*JN+1,JPRB)/YD_JB_STRUCT%JB_DATA%FGSCNM3D(JLEV,JN,IPTJB)**2
      ENDDO
    ENDDO
    IOFF=IOFF+NFLEVG
  ENDIF
ENDDO

DEALLOCATE (ZFGSCNM)

CALL GSTATS(204,1)

IF (ALLOCATED(YD_JB_STRUCT%JB_DATA%BLTOP)) DEALLOCATE (YD_JB_STRUCT%JB_DATA%BLTOP)

CALL GSTATS(205,0)

!       Covariance matrices have been calculated on each PE from the
!       grid columns owned by the PE. Merge the matrices to get the
!       covariance calculated from all contributing grid points.
!       Then calculate eigenvalues and eigenvectors.

DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
  DO JSCALE=1,YD_JB_STRUCT%WJBCONF%N_WAVELET_SCALES+1
    IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE/=NGRBLNSP) THEN
      WRITE (NULOUT,*) 'BEFORE MERGE_VCOR for FIELD= ', JFIELD,YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE,' SCALE= ',JSCALE,&
                  & '  DIMENSION= ', YD_JB_STRUCT%WAVELET_VCORS(JSCALE,JFIELD)%NLEVS
      CALL MERGE_VCOR          (YD_JB_STRUCT%WAVELET_VCORS(JSCALE,JFIELD))
      WRITE (NULOUT,*) 'AFTER MERGE_VCOR for FIELD= ', JFIELD,YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE,' SCALE= ',JSCALE,&
                  & '  DIMENSION= ', YD_JB_STRUCT%WAVELET_VCORS(JSCALE,JFIELD)%NLEVS
      CALL EIGENDECOMPOSE_VCOR (YD_JB_STRUCT%WAVELET_VCORS(JSCALE,JFIELD))
    ENDIF
  ENDDO
ENDDO

CALL GSTATS(205,1)

!       Write out the background error statistics

CALL GSTATS(206,0)

CALL SUJBWAVWRI(YDGEOMETRY,ZPSPEC,YD_JB_STRUCT)

CALL GSTATS(206,1)

DEALLOCATE (ZPSPEC)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN',1,ZHOOK_HANDLE)

CONTAINS

!     ------------------------------------------------------------------

SUBROUTINE MERGE_VCOR (YD_CV)

!  MERGE_VCOR - Merges covariance matrices calculated by different PEs.

USE YOMMP0,     ONLY : NPROC, MYPROC, NPRCIDS
USE YOMMPI,     ONLY : MREALT
USE YOMTAG,     ONLY : MTAGFCE

TYPE (TYPE_WAVELETJB_VCOR_STRUCT), INTENT(INOUT) :: YD_CV

REAL(KIND=JPRB) :: ZMSG(1+YD_CV%NLEVS*(YD_CV%NLEVS+1))
INTEGER(KIND=JPIM) :: J, JPROC, ITAG, IL, INY, INX, JI, JJ
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!        Loop over all matrices.

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:MERGE_VCOR',0,ZHOOK_HANDLE)

DO J=1,YD_CV%NPTOTG
  IF (YD_CV%LPELIST(J,MYPROC)) THEN
    IF (YD_CV%MASTERPE(J)/=MYPROC) THEN
!        Send my contribution to the master.
      ITAG=MTAGFCE+J
      DO JJ=1,YD_CV%NLEVS
        DO JI=1,YD_CV%NLEVS
          ZMSG(JI+(JJ-1)*YD_CV%NLEVS) = YD_CV%MATS(JI,JJ,YD_CV%INDEXG2L(J))
        ENDDO
        ZMSG(JJ+YD_CV%NLEVS*YD_CV%NLEVS) = YD_CV%SAMPAV(JJ,YD_CV%INDEXG2L(J))
      ENDDO
      ZMSG(1+YD_CV%NLEVS*(YD_CV%NLEVS+1)) = YD_CV%NSAMPS(YD_CV%INDEXG2L(J))
      CALL MPL_SEND (ZMSG(:),KDEST=NPRCIDS(YD_CV%MASTERPE(J)),&
       & KTAG=ITAG, CDSTRING='SUJBWAVGEN:MERGE_VCOR')  
    ELSE

!        Recieve contributions and update the matrix.
      ITAG=MTAGFCE+J
      DO JPROC=1,NPROC
        IF (JPROC/=MYPROC .AND. YD_CV%LPELIST(J,JPROC)) THEN
          CALL MPL_RECV (ZMSG(:),KSOURCE=NPRCIDS(JPROC), KTAG=ITAG,&
           & CDSTRING='SUJBWAVGEN:MERGE_VCOR')  
          IL = YD_CV%INDEXG2L(J)
          INX = YD_CV%NSAMPS(IL)
          INY = NINT(ZMSG(1+YD_CV%NLEVS*(YD_CV%NLEVS+1)))
          !!WRITE (NULERR,*) 'MERGE_VCOR J= ', J,' IL= ',IL,' INX= ',INX, ' INY= ', INY
          !!CALL FLUSH(NULERR)

          IF (INY > 0) THEN
            DO JJ=1,YD_CV%NLEVS
              DO JI=1,YD_CV%NLEVS
                YD_CV%MATS (JI,JJ,IL) = (&
                 &  REAL(INX,JPRB)*YD_CV%MATS (JI,JJ,IL)&
                 &  +REAL(INY,JPRB)*ZMSG(JI+(JJ-1)*YD_CV%NLEVS)&
                 &  ) / REAL(INX+INY,JPRB)&
                 &  + (REAL(INX*INY,JPRB)/REAL((INX+INY)*(INX+INY),JPRB))&
                 &  *(YD_CV%SAMPAV(JI,IL) - ZMSG(JI+YD_CV%NLEVS*YD_CV%NLEVS))&
                 & *(YD_CV%SAMPAV(JJ,IL) - ZMSG(JJ+YD_CV%NLEVS*YD_CV%NLEVS))  
              ENDDO
            ENDDO

            DO JJ=1,YD_CV%NLEVS
              YD_CV%SAMPAV(JJ,IL) = (&
               &  REAL(INX,JPRB)*YD_CV%SAMPAV(JJ,IL)&
               &  +REAL(INY,JPRB)*ZMSG(JJ+YD_CV%NLEVS*YD_CV%NLEVS)&
               & ) / REAL(INX+INY,JPRB)  
            ENDDO

          ENDIF

          YD_CV%NSAMPS(IL) = YD_CV%NSAMPS(IL) + INY
        ENDIF
      ENDDO
    ENDIF
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:MERGE_VCOR',1,ZHOOK_HANDLE)
END SUBROUTINE MERGE_VCOR

!     ------------------------------------------------------------------

SUBROUTINE EIGENDECOMPOSE_VCOR (YD_CV)

!           Calculate the eigendecomposition of the covariance matrices.
!           Only the master PE for each matrix does this.

USE YOMMP0,      ONLY : MYPROC, NPRCIDS

TYPE (TYPE_WAVELETJB_VCOR_STRUCT), INTENT(INOUT) :: YD_CV

INTEGER(KIND=JPIM) :: JMAT, JJ, JG

REAL(KIND=JPRB) :: ZMAT(YD_CV%NLEVS,YD_CV%NLEVS),ZMODES(YD_CV%NLEVS,YD_CV%NLEVS),&
 & ZEVALS(YD_CV%NLEVS)  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "eigenmd.intfb.h"

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:EIGENDECOMPOSE_VCOR',0,ZHOOK_HANDLE)

DO JG=1,YD_CV%NPTOTG
  IF (YD_CV%MASTERPE(JG)==MYPROC) THEN
    JMAT=YD_CV%INDEXG2L(JG)

    IF (YD_CV%NSAMPS(JMAT)<YD_CV%NLEVS) THEN
      WRITE (NULOUT,*) 'SAMPLE SIZE TOO SMALL. SINGULAR COVARIANCE MATRIX'
      WRITE (NULOUT,*) 'GLOBAL MATRIX NUMBER=',JG,&
       & 'SAMPLE SIZE=',YD_CV%NSAMPS(JMAT)  
      CALL ABOR1 ('SUJBWAVGEN:EIGENDECOMPOSE_VCOR: SAMPLE SIZE TOO SMALL. SINGULAR COVARIANCE MATRIX')
    ENDIF

    ZMAT(:,:) = YD_CV%MATS(:,:,JMAT)
    CALL EIGENMD(ZMAT,ZMODES,ZEVALS,YD_CV%NLEVS,LLEVI,LLEVN,LLEVZ)

    IF (LLEVI) THEN
      WRITE(NULERR,*) ' SUJBWAVGEN:EIGENDECOMPOSE_VCOR: ZMAT has at least one not real eigenvalue.'
      WRITE(NULERR,*) ' for JG =',JG
    ENDIF
    IF (LLEVI) CALL FLUSH(NULERR)
    IF (LLEVI) CALL ABOR1(' SUJBWAVGEN:EIGENDECOMPOSE_VCOR: ABOR1 nr 1a')

    ! * case LLEVN.OR.LLEVZ:
    IF (MINVAL(ZEVALS(:)) <= 0.0_JPRB) THEN
      WRITE (NULERR,*) 'COVAR. MATRIX NOT POSITIVE DEFINITE'
      WRITE (NULERR,*) 'SCALE=',JSCALE,' GLOBAL MATRIX NUMBER=',JG,&
       & ' SAMPLE SIZE=',YD_CV%NSAMPS(JMAT), '  DIMENSION=', YD_CV%NLEVS,&
       & ' EIGENVALUES=',ZEVALS(:)  
        DO JJ=1,YD_CV%NLEVS
          WRITE (NULERR,*) JJ,YD_CV%MATS(JJ,:,JMAT)
        ENDDO
        CALL FLUSH(NULERR)
        CALL ABOR1('SUJBWAVGEN:EIGENDECOMPOSE_VCOR: COVARIANCE MATRIX NOT POSITIVE DEFINITE')
    ENDIF

    YD_CV%MATS(:,:,JMAT)=ZMODES(:,:)
    YD_CV%EVALS(:,JMAT) =ZEVALS(:)
  ENDIF
ENDDO

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:EIGENDECOMPOSE_VCOR',1,ZHOOK_HANDLE)

END SUBROUTINE EIGENDECOMPOSE_VCOR

!     ------------------------------------------------------------------

SUBROUTINE WRITE_STATE_DIFF(YDGEOMETRY,YDRIP,CDFILE)

! Write SPJB%SP3D(:,:,:) and SPJB%SP2D(:,:) to temporary files

USE YOMRIP       , ONLY : TRIP
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

TYPE(GEOMETRY)  , INTENT(IN)   :: YDGEOMETRY
TYPE(TRIP)       ,INTENT(INOUT):: YDRIP
CHARACTER(LEN=*), INTENT(IN)   :: CDFILE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:WRITE_STATE_DIFF',0,ZHOOK_HANDLE)

CALL WRITE_SPEC(YDGEOMETRY,YDRIP,TRIM(CDFILE),YD_JB_STRUCT%JB_DATA%SPJB,.TRUE.,LDGRIB=.FALSE.)

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:WRITE_STATE_DIFF',1,ZHOOK_HANDLE)
END SUBROUTINE WRITE_STATE_DIFF

!     ------------------------------------------------------------------

SUBROUTINE READ_STATE_DIFF(YDMP,CDFILE)

! Read SPJB%SP3D(:,:,:) and SPJB%SP2D(:,:) to temporary files

USE YOMMP              , ONLY : TMP
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD

TYPE(TMP)       , INTENT(IN) :: YDMP
CHARACTER(LEN=*), INTENT(IN) :: CDFILE

INTEGER(KIND=JPIM) :: ISTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:READ_STATE_DIFF',0,ZHOOK_HANDLE)

ISTEP=1
CALL READ_SPEC(YDMP,TRIM(CDFILE), YD_JB_STRUCT%JB_DATA%SPJB, ISTEP, LDGRIB=.FALSE.)

IF (LHOOK) CALL DR_HOOK('SUJBWAVGEN:READ_STATE_DIFF',1,ZHOOK_HANDLE)
END SUBROUTINE READ_STATE_DIFF

!     ------------------------------------------------------------------

END SUBROUTINE SUJBWAVGEN

