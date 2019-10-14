<<<<<<< HEAD
SUBROUTINE CVAR3INAD(YDGEOMETRY,YDGMV,YDGMV5,YDLAP,YDLEP,YDCV,YDSPEC,PGP3,PGP2,YD_BG,YD_TRAJEC,YD_JB_STRUCT,LJCNTBAL)
=======
SUBROUTINE CVAR3INAD(YDGEOMETRY,YDGMV5,YDCV,YDSPEC,PGP3,PGP2,YD_BG,YD_TRAJ,YD_JB_STRUCT)
>>>>>>> mf-CY46T1_bf.02

!     Purpose:
!     --------
!       Adjoint of "Apply SQRT(B) matrix to control vector".
!       Remark: content of this routine was in sqrtbinad.F90 until CY31.


!     Author.
!     -------
!       Y. Tremolet

!     Modifications.
!     --------------
!       05-03-03: Original
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Fisher      17-Mar-2004 Pass a control vector rather than an array
!        R.El Ouaraini 18-Feb-2004 Beta-plane balance for Aladin
!        R. El khatib  04-08-05 Simplified interface to ebalbetaad
!        G. Faure      20-Jan-2006 Non linear and omega balances for LELAM
!        Elias Holm    08-10-20   Add jbchvariad call for variable              
!                                 transform (normalized humidity etc). 
!                                 Move Jb coordinate transform besides
!                                 fc-error denormalization in cvargpad.
!        Y.Tremolet    27-Nov-2008 Option for no balance in stratosphere 
!        David Tan     07-Dec-2009 Correct zu for balance in stratosphere 
!        Elias Holm    12-01-17   jbchvariad takes trajectory/background as arguments
!        M.Fisher      15-Feb-2013 JB_CONTROL_VECTORS
!        T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!        M. Fisher       June 2015   pass background by argument
!        O. Marsden       May 2016  Remove redundant geometry arguments 
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE YOMGMV   , ONLY : TGMV
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE YOMCT0   , ONLY : LELAM, L_OOPS
USE TRAJECTORY_MOD, ONLY: GET_TRAJ_GRID, GET_TRAJ_SPEC
USE YOMTRAJ  , ONLY : TRAJ_TYPE
USE YOM_GRIB_CODES  , ONLY : NGRBO3, NGRBQ, NGRBT, NGRBVO
USE JB_CONTROL_VECTORS_MOD
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD, ALLOCATE_SPEC, DEALLOCATE_SPEC

!     ------------------------------------------------------------------

IMPLICIT NONE

<<<<<<< HEAD
TYPE(GEOMETRY),          INTENT(INOUT) :: YDGEOMETRY
TYPE(TGMV) ,             INTENT(INOUT) :: YDGMV
TYPE(TGMV),              INTENT(INOUT) :: YDGMV5
TYPE(TLEP),              INTENT(IN)    :: YDLEP
TYPE(TLAP),              INTENT(IN)    :: YDLAP
TYPE(JB_CONTROL_VECTOR), INTENT(INOUT) :: YDCV 
TYPE(SPECTRAL_FIELD),    INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB),         INTENT(INOUT) :: PGP3(:,:,:)
REAL(KIND=JPRB),         INTENT(INOUT) :: PGP2(:,:,:)
TYPE(FIELDS),            INTENT(IN)    :: YD_BG
TYPE(TRAJ_TYPE),         INTENT(IN)    :: YD_TRAJEC
TYPE(TYPE_JB_STRUCT),    INTENT(IN)    :: YD_JB_STRUCT
LOGICAL, OPTIONAL, INTENT(IN) :: LJCNTBAL

=======
TYPE(GEOMETRY)         ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)             ,INTENT(INOUT) :: YDGMV5
TYPE(JB_CONTROL_VECTOR),INTENT(INOUT) :: YDCV 
TYPE(SPECTRAL_FIELD)   ,INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB)        ,INTENT(INOUT) :: PGP3(:,:,:)
REAL(KIND=JPRB)        ,INTENT(INOUT) :: PGP2(:,:,:)
TYPE(FIELDS)           ,INTENT(IN)    :: YD_BG
TYPE(FIELDS)           ,INTENT(IN)    :: YD_TRAJ
TYPE(TYPE_JB_STRUCT)   ,INTENT(IN)    :: YD_JB_STRUCT
>>>>>>> mf-CY46T1_bf.02
!     ------------------------------------------------------------------
TYPE(SPECTRAL_FIELD) :: YLUNBAL
REAL(KIND=JPRB) :: ZZP(YDGEOMETRY%YRDIMV%NFLSUR,YDGEOMETRY%YRDIM%NSPEC2),&
     & ZDIV(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2),&
     & ZSPT(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB), ALLOCATABLE :: ZGPT(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGP7(:,:,:)
REAL(KIND=JPRB) :: ZB,ZU
INTEGER(KIND=JPIM) :: IL, JL
INTEGER(KIND=JPIM) :: JFIELD, IT, IQ, IO3, JKGLO, ICEND, IBL, IPTVOR, IPTT
INTEGER(KIND=JPIM) :: IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_NS_T, &
                    & IOFF_EW_U, IOFF_EW_V, IOFF_EW_T
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "inv_trans.h"
#include "inv_transad.h"
#include "balnonlinad.intfb.h"
#include "balomegaad.intfb.h"
#include "balstatad.intfb.h"
#include "balvertad.intfb.h"
#include "sqrtbinad.intfb.h"
#include "ecvargpad.intfb.h"
#include "ebalbetaad.intfb.h"
#include "ebalstatad.intfb.h"
#include "ebalvertad.intfb.h"
#include "ebalnonlinad.intfb.h"
#include "ebalomegaad.intfb.h"
#include "jbchvariad.intfb.h"
#include "ctvtot5.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR3INAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDLAP=>YDGEOMETRY%YRLAP, YDELAP=>YDGEOMETRY%YRELAP, &
 & YDMP=>YDGEOMETRY%YRMP,YGFL=>YD_BG%YRGFL%YGFL)
ASSOCIATE(NDIM5=>YGFL%NDIM5, YO3=>YGFL%YO3, YQ=>YGFL%YQ, &
 & NGPBLKS=>YDDIM%NGPBLKS, NMSMAX=>YDDIM%NMSMAX, NPROMA=>YDDIM%NPROMA, &
 & NRESOL=>YDDIM%NRESOL, NSMAX=>YDDIM%NSMAX, NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, NFLSUR=>YDDIMV%NFLSUR, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & YT5=>YDGMV5%YT5, &
 & MYLEVS=>YDMP%MYLEVS, NBSETLEV=>YDMP%NBSETLEV)
!     ------------------------------------------------------------------
IF (LELAM .AND. .NOT. YD_JB_STRUCT%CONFIG%LSPFCE) THEN
   CALL ECVARGPAD(YDGEOMETRY,YDSPEC,YD_JB_STRUCT)
ENDIF

!     1.    Gridpoint variable 'balance' transform and normalization
!           --------------------------------------------------------

IF (YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM .OR.&
  & YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_CVO3) THEN

!*         1.1 Offsets of gridpoint increments in PGP3

  IT  = HUGE(IT)
  IQ  = HUGE(IQ)
  IO3 = HUGE(IO3)
  DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
    IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
      IT  = 1+NFLEVG*(YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB-1)
    ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
      IQ  = 1+NFLEVG*(YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB-1)
    ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
      IO3 = 1+NFLEVG*(YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB-1)
    ENDIF
  ENDDO
 
!     *    1.2 Total T increments

ALLOCATE(ZGPT(NPROMA,NFLEVG,NGPBLKS))
ZSPT(:,:)=0._JPRB
ZGPT(:,:,:)=0._JPRB

!*         1.4 Gridpoint change of variable

  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    CALL JBCHVARIAD(YDGEOMETRY,YGFL%YO3%LACTIVE,ICEND,ZGPT(:,:,IBL),PGP3(:,IQ:IQ+NFLEVG-1,IBL),&
                  & PGP3(:,IO3:IO3+NFLEVG-1,IBL),&
                  & YD_TRAJ%YRGMV%GMV(:,:,YT5%MT,IBL),YD_TRAJ%YRGFL%GFL(:,:,YQ%MP,IBL),&
                  & YD_TRAJ%YRGFL%GFL(:,:,YO3%MP,IBL),YD_TRAJ%YRGMV%GMVS(:,YT5%MSP,IBL),&
                  & YD_BG%YRGMV%GMV(:,:,YT5%MT,IBL),YD_BG%YRGFL%GFL(:,:,YQ%MP,IBL),&
                  & YD_BG%YRGFL%GFL(:,:,YO3%MP,IBL),YD_BG%YRGMV%GMVS(:,YT5%MSP,IBL),&
                  & YD_JB_STRUCT)
    IF(.NOT.L_OOPS)THEN
      CALL CTVTOT5(YDGEOMETRY,1,ICEND,ZGPT(:,:,IBL),YD_BG%YRGFL%GFL(:,:,YQ%MP,IBL))
    ENDIF
  ENDDO
!*         1.5 Transform total T increments to spectral space

IF (LELAM) THEN
  CALL ABOR1('CVAR3INAD: HUMIDITY ANALYSIS CHANGE - CONTACT E. HOLM')
ELSE
  CALL INV_TRANSAD(PSPSCALAR=ZSPT,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
                 & PGP=ZGPT)
ENDIF

YDSPEC%T(:,:) = YDSPEC%T(:,:) + ZSPT(:,:)

!*         1.6 Deallocate

  IF (ALLOCATED(ZGPT))   DEALLOCATE(ZGPT)
ENDIF

!     ------------------------------------------------------------------

! Switch off balance in stratosphere

IF (.NOT.YD_JB_STRUCT%CONFIG%LBALSTRATO) THEN
  CALL ALLOCATE_SPEC(YLUNBAL, YDGEOMETRY, YD_JB_STRUCT%CONFIG%SPVARS)

  DO JL=1,NFLEVL
    IL=MYLEVS(JL)
    IF (IL<=YD_JB_STRUCT%CONFIG%NLEVBAL0) THEN
      YLUNBAL%SP3D(JL,:,:) = YDSPEC%SP3D(JL,:,:)
      YDSPEC%SP3D(JL,:,:) = 0.0_JPRB
    ELSEIF (IL<YD_JB_STRUCT%CONFIG%NLEVBAL1) THEN
      ZB=SQRT(REAL(IL-YD_JB_STRUCT%CONFIG%NLEVBAL0)/&
        & REAL(YD_JB_STRUCT%CONFIG%NLEVBAL1-YD_JB_STRUCT%CONFIG%NLEVBAL0))
      ZU=1.0_JPRB-ZB*ZB
      YLUNBAL%SP3D(JL,:,:) = ZU * YDSPEC%SP3D(JL,:,:)
      YDSPEC%SP3D(JL,:,:) = ZB * YDSPEC%SP3D(JL,:,:)
    ENDIF
  ENDDO
ENDIF

!     2.    P to (T,ps) and balance transforms
!           ----------------------------------

IF (.NOT.YD_JB_STRUCT%CONFIG%LJB_UNIVARIATE .AND.&
  & .NOT.(YD_JB_STRUCT%CONFIG%LJBENER.OR.(YD_JB_STRUCT%CONFIG%RAMENER >= 0))) THEN


  IPTVOR  = HUGE(IPTVOR)
  IPTT    = HUGE(IPTT)
  DO JFIELD=1,YD_JB_STRUCT%CONFIG%N_SPJB_VARS
    IF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBVO) THEN
      IPTVOR  = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPT
    ELSEIF (YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
      IPTT  = YD_JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPT
    ENDIF
  ENDDO

!         Integrated statistical balance option :
!         Infer balanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    IF (YD_JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
      ZDIV(:,:) = YDSPEC%DIV(:,:)
      CALL EBALOMEGAAD(YDGEOMETRY,YDLAP,YDELAP,YDSPEC%VOR,YDSPEC%T,YD_BG%YRSPEC%SP3D(:,:,IPTVOR),&
                      & YD_BG%YRSPEC%SP3D(:,:,IPTT),ZDIV)
    ENDIF
<<<<<<< HEAD
    IF (PRESENT(LJCNTBAL)) THEN
      CALL EBALVERTAD(YDGEOMETRY,YD_JB_STRUCT,YDLAP,YDLEP,ZZP,YDSPEC,LXCNTBAL=LJCNTBAL)
    ELSE
      CALL EBALVERTAD(YDGEOMETRY,YD_JB_STRUCT,YDLAP,YDLEP,ZZP,YDSPEC)
    ENDIF
=======
    CALL EBALVERTAD(YDGEOMETRY,YD_JB_STRUCT,YDLAP,YDELAP,ZZP,YDSPEC)
>>>>>>> mf-CY46T1_bf.02
    IF (YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE) THEN
      CALL EBALNONLINAD(YDGEOMETRY,YDLAP,YDELAP,YDSPEC%VOR,YD_BG%YRSPEC%SP3D(:,:,IPTVOR),ZZP)
    ELSEIF (YD_JB_STRUCT%CONFIG%LJBBALBETA) THEN
      CALL EBALBETAAD(YDGEOMETRY,YDLAP,YDELAP,YDSPEC%VOR,ZZP)
    ELSE
      CALL EBALSTATAD(YDGEOMETRY,NMSMAX,YDLAP%MYMS,YDELAP%NCPL4M,YDELAP%NESM0,NSPEC2,YDSPEC%VOR,ZZP,&
                    & YD_JB_STRUCT%JB_DATA%BFACT)
    ENDIF
  ELSE
!         Transform background to grid space and compute its horizontal derivatives

    IF (YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE .OR. YD_JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
      ALLOCATE(ZGP7(NPROMA, 9*NFLEVG, (NGPTOT+NPROMA-1)/NPROMA))
      ZDIV(:,:) = 0.0_JPRB
      CALL INV_TRANS (PSPVOR=YD_BG%YRSPEC%SP3D(:,:,IPTVOR), PSPDIV=ZDIV,&
                    & PSPSCALAR=YD_BG%YRSPEC%SP3D(:,:,IPTT),&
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

!         Apply the omega-equation balance operator

    IF (YD_JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
      ZDIV(:,:) = YDSPEC%DIV(:,:)
      CALL BALOMEGAAD(YDGEOMETRY,YDSPEC%VOR,YDSPEC%T,ZDIV,ZGP7,&
                    & IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_NS_T,&
                    & IOFF_EW_U, IOFF_EW_V, IOFF_EW_T)
    ENDIF

!         Apply the vertical balance operator

    CALL BALVERTAD(YDGEOMETRY,YD_JB_STRUCT,ZZP,YDSPEC)

!         Apply the horizontal balance operator

    IF (YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE) THEN
      CALL BALNONLINAD(YDGEOMETRY,YDSPEC%VOR,ZZP,ZGP7,&
                     & IOFF_VOR, IOFF_DIV, IOFF_U, IOFF_V, IOFF_EW_U, IOFF_EW_V)
    ELSE
      CALL BALSTATAD(YDGEOMETRY,YDSPEC%VOR,YDSPEC%DIV,&
                    & ZZP,YD_JB_STRUCT%JB_DATA%BFACT1,YD_JB_STRUCT%JB_DATA%BFACT2)
    ENDIF

    IF (YD_JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE .OR. YD_JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
      DEALLOCATE(ZGP7)
    ENDIF
  ENDIF

ENDIF

! Switch off balance in stratosphere
 
IF (.NOT.YD_JB_STRUCT%CONFIG%LBALSTRATO) THEN
  DO JL=1,NFLEVL
    IL=MYLEVS(JL)
    IF (IL<=YD_JB_STRUCT%CONFIG%NLEVBAL0) THEN
      YDSPEC%SP3D(JL,:,:) = 0.0_JPRB
    ELSEIF (IL<YD_JB_STRUCT%CONFIG%NLEVBAL1) THEN
      ZB=SQRT(REAL(IL-YD_JB_STRUCT%CONFIG%NLEVBAL0)/&
        & REAL(YD_JB_STRUCT%CONFIG%NLEVBAL1-YD_JB_STRUCT%CONFIG%NLEVBAL0))
      YDSPEC%SP3D(JL,:,:) = ZB*YDSPEC%SP3D(JL,:,:)
    ENDIF
  ENDDO

  DO JL=1,NFLEVL
    IL=MYLEVS(JL)
    IF (IL<=YD_JB_STRUCT%CONFIG%NLEVBAL1) THEN
      YDSPEC%SP3D(JL,:,:) = YDSPEC%SP3D(JL,:,:) + YLUNBAL%SP3D(JL,:,:)
    ENDIF
  ENDDO

  CALL DEALLOCATE_SPEC(YLUNBAL)
ENDIF

!     ------------------------------------------------------------------

!     3.    Square root of correlation operator
!           -----------------------------------

CALL SQRTBINAD(YDGEOMETRY,YDCV,YDSPEC,PGP3,PGP2,YD_JB_STRUCT)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CVAR3INAD',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR3INAD
