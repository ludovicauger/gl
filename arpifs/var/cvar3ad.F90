SUBROUTINE CVAR3AD(YDGMV,YDGMV5,YDLAP,YDLEP,YDSPEC,YDCV,PGP3,PGP2)

!     CVAR3AD : Transformation of model fields
!             Remark: content of this routine was in sqrtbad.F90 until CY31.


!     Purpose: Transform from model variables
!     --------           to Jb-normalized departures w.r.t. background

!     Externals: see below.
!     ----------

!     Author.    W. HECKLEY    *ECMWF*
!     -------

!     Modifications.
!     --------------
!      Mike Fisher 2001-12-03   Omega-equation balance operator
!      Y.Tremolet  2002-08-05   Use control_vectors.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Fisher      17-Mar-2004 Pass a control vector rather than an array
!      R.El Ouaraini 18-Feb-2004 Beta-plane balance for Aladin
!      R. El Khatib  04-08-05   simplified interface to ebalbetaad
!      G. Faure      20-Jan-2006 Non linear and omega balances for LELAM
!      Elias Holm    08-10-20   Add jbchvarad call for variable         
!                               transform (normalized humidity etc).
!                               Move Jb coordinate transform besides
!                               fc-error normalization in cvargpad
!      Y.Tremolet    27-Nov-2008 Option for no balance in stratosphere 
!      David Tan     07-Dec-2009 Correct zu for balance in stratosphere 
!      Elias Holm    12-01-17   jbchvarad takes trajectory/background as arguments
!      M.Fisher      15-Feb-2013 JB_CONTROL_VECTORS
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMGMV   , ONLY : TGMV
USE YOMGMV5  , ONLY : TGMV5
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMJG    , ONLY : JB_STRUCT
USE YOMSPJB  , ONLY : SPA7
USE YOMCT0   , ONLY : LELAM
USE YEMLAP   , ONLY : TLEP
USE YOMLAP   , ONLY : TLAP
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMGRIB  , ONLY : NGRBO3, NGRBQ, NGRBT
USE YOMMP    , ONLY : YRMP
USE YOM_YGFL , ONLY : YGFL
USE YOMGEM   , ONLY : YRGEM
USE TRAJECTORY_MOD, ONLY: GET_TRAJ_GRID
USE JB_CONTROL_VECTORS_MOD
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD, DEALLOCATE_SPEC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGMV) , INTENT(INOUT) :: YDGMV
TYPE(TGMV5), INTENT(INOUT) :: YDGMV5
TYPE(TLEP),              INTENT(IN)    :: YDLEP
TYPE(TLAP),              INTENT(IN)    :: YDLAP
TYPE(JB_CONTROL_VECTOR), INTENT(INOUT) :: YDCV 
TYPE(SPECTRAL_FIELD),    INTENT(INOUT) :: YDSPEC
REAL(KIND=JPRB),         INTENT(INOUT) :: PGP3(:,:,:),PGP2(:,:,:)
!     ------------------------------------------------------------------
TYPE(SPECTRAL_FIELD) :: YLUNBAL
REAL(KIND=JPRB) :: ZZP(YRDIMV%NFLSUR,YRDIM%NSPEC2), ZDIV(YRDIMV%NFLEVL,YRDIM%NSPEC2), ZSPT(YRDIMV%NFLEVL,YRDIM%NSPEC2)
REAL(KIND=JPRB), ALLOCATABLE :: ZGPT(:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV5(:,:,:,:), ZGMV5S(:,:,:), ZGFL5(:,:,:,:)
REAL(KIND=JPRB), ALLOCATABLE :: ZGMV7(:,:,:,:), ZGMV7S(:,:,:), ZGFL7(:,:,:,:)
REAL(KIND=JPRB) :: ZB,ZU
INTEGER(KIND=JPIM) :: IL, JL
INTEGER(KIND=JPIM) :: JFIELD, IT, IQ, IO3, JKGLO, ICEND, IBL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "inv_transad.h"
#include "balnonlinad.intfb.h"
#include "balomegaad.intfb.h"
#include "balstatad.intfb.h"
#include "balvertiad.intfb.h"
#include "sqrtbad.intfb.h"
#include "ebalbetaad.intfb.h"
#include "ebalstatad.intfb.h"
#include "ebalvertiad.intfb.h"
#include "ebalnonlinad.intfb.h"
#include "ebalomegaad.intfb.h"
#include "jbchvarad.intfb.h"
#include "sualspajb.intfb.h"
!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CVAR3AD',0,ZHOOK_HANDLE)
ASSOCIATE(NDIM5=>YGFL%NDIM5, YO3=>YGFL%YO3, YQ=>YGFL%YQ, &
 & NGPBLKS=>YRDIM%NGPBLKS, NMSMAX=>YRDIM%NMSMAX, NPROMA=>YRDIM%NPROMA, &
 & NRESOL=>YRDIM%NRESOL, NSMAX=>YRDIM%NSMAX, NSPEC2=>YRDIM%NSPEC2, &
 & NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, NFLSUR=>YRDIMV%NFLSUR, &
 & NGPTOT=>YRGEM%NGPTOT, &
 & YT5=>YDGMV5%YT5, &
 & MYLEVS=>YRMP%MYLEVS, NBSETLEV=>YRMP%NBSETLEV)

!     ------------------------------------------------------------------

!     3.    Square root of correlation operator
!           -----------------------------------

CALL SQRTBAD(YDLAP,YDLEP,YDSPEC,YDCV)

!     ------------------------------------------------------------------

!     2.    (T,ps) to P and balance transforms
!           ----------------------------------

! Switch off balance in stratosphere
IF (.NOT.JB_STRUCT%CONFIG%LBALSTRATO) THEN
  CALL SUALSPAJB(YLUNBAL)

  DO JL=1,NFLEVL
    IL=MYLEVS(JL)
    IF (IL<=JB_STRUCT%CONFIG%NLEVBAL0) THEN
      YLUNBAL%SP3D(JL,:,:) = YDSPEC%SP3D(JL,:,:)
      YDSPEC%SP3D(JL,:,:) = 0.0_JPRB
    ELSEIF (IL<JB_STRUCT%CONFIG%NLEVBAL1) THEN
      ZB=SQRT(REAL(IL-JB_STRUCT%CONFIG%NLEVBAL0)/ &
        & REAL(JB_STRUCT%CONFIG%NLEVBAL1-JB_STRUCT%CONFIG%NLEVBAL0))
      ZU=1.0_JPRB-ZB*ZB
      YLUNBAL%SP3D(JL,:,:) = ZU * YDSPEC%SP3D(JL,:,:)
      YDSPEC%SP3D(JL,:,:) = ZB * YDSPEC%SP3D(JL,:,:)
    ENDIF
  ENDDO
ENDIF

!     2.    (T,ps) to P and balance transforms
!           ----------------------------------

IF (.NOT.JB_STRUCT%CONFIG%LJB_UNIVARIATE .AND. &
  & .NOT.(JB_STRUCT%CONFIG%LJBENER.OR.(JB_STRUCT%CONFIG%RAMENER >= 0))) THEN
!         Integrated inverse statistical balance option :
!         Infer unbalanced part of (T,ps) and divergence from vorticity
  IF (LELAM) THEN
    CALL EBALVERTIAD(YDLAP,YDLEP,ZZP,YDSPEC)
    IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE) THEN
      CALL EBALNONLINAD (YDLAP,YDLEP,YDSPEC%VOR,SPA7%VOR,ZZP)
    ELSEIF (JB_STRUCT%CONFIG%LJBBALBETA) THEN
      CALL EBALBETAAD(YDLAP,YDLEP,YDSPEC%VOR,ZZP)
    ELSE
      CALL EBALSTATAD(NMSMAX,YDLAP%MYMS,YDLEP%NCPL4M,YDLEP%NESM0,NSPEC2,YDSPEC%VOR,ZZP, &
                    & JB_STRUCT%JB_DATA%BFACT)
    ENDIF
    IF (JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
      ZDIV(:,:) = -YDSPEC%DIV(:,:)
      CALL EBALOMEGAAD (YDLAP,YDLEP,YDSPEC%VOR,YDSPEC%T,SPA7%VOR,SPA7%T,ZDIV)
    ENDIF
  ELSE
    CALL BALVERTIAD(YDLAP,ZZP,YDSPEC)
    IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_BALANCE) THEN
      CALL BALNONLINAD (YDLAP,YDSPEC%VOR,SPA7%VOR,ZZP)
    ELSE
      CALL BALSTATAD(NFLEVL,NSMAX,YDLAP%MYMS,YDLAP%NASM0,NSPEC2,YDSPEC%VOR,YDSPEC%DIV,&
                   & ZZP,JB_STRUCT%JB_DATA%BFACT1,JB_STRUCT%JB_DATA%BFACT2)
    ENDIF
    IF (JB_STRUCT%CONFIG%LJB_OMEGA_BALANCE) THEN
      ZDIV(:,:) = -YDSPEC%DIV(:,:)
      CALL BALOMEGAAD (YDLAP,YDSPEC%VOR,YDSPEC%T,SPA7%VOR,SPA7%T,ZDIV)
    ENDIF
  ENDIF
ENDIF

! Switch off balance in stratosphere
IF (.NOT.JB_STRUCT%CONFIG%LBALSTRATO) THEN
  DO JL=1,NFLEVL
    IL=MYLEVS(JL)
    IF (IL<=JB_STRUCT%CONFIG%NLEVBAL0) THEN
      YDSPEC%SP3D(JL,:,:) = 0.0_JPRB
    ELSEIF (IL<JB_STRUCT%CONFIG%NLEVBAL1) THEN
      ZB=SQRT(REAL(IL-JB_STRUCT%CONFIG%NLEVBAL0)/ &
        & REAL(JB_STRUCT%CONFIG%NLEVBAL1-JB_STRUCT%CONFIG%NLEVBAL0))
      YDSPEC%SP3D(JL,:,:) = ZB*YDSPEC%SP3D(JL,:,:)
    ENDIF
  ENDDO

  DO JL=1,NFLEVL
    IL=MYLEVS(JL)
    IF (IL<=JB_STRUCT%CONFIG%NLEVBAL1) THEN
      YDSPEC%SP3D(JL,:,:) = YDSPEC%SP3D(JL,:,:) + YLUNBAL%SP3D(JL,:,:)
    ENDIF
  ENDDO

  CALL DEALLOCATE_SPEC(YLUNBAL)
ENDIF

!     ------------------------------------------------------------------

!     1.    Gridpoint variable 'balance' transform and normalization
!           --------------------------------------------------------

IF (JB_STRUCT%CONFIG%LJB_NONLINEAR_CVHUM .OR. &
  & JB_STRUCT%CONFIG%LJB_NONLINEAR_CVO3) THEN

!*         1.1 Offsets of gridpoint increments in PGP3

  IT  = HUGE(IT)
  IQ  = HUGE(IQ)
  IO3 = HUGE(IO3)
  DO JFIELD=1,JB_STRUCT%CONFIG%N_SPJB_VARS
    IF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBT) THEN
      IT  = 1+NFLEVG*(JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB-1)
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBQ) THEN
      IQ  = 1+NFLEVG*(JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB-1)
    ELSEIF (JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IGRIBCODE==NGRBO3) THEN
      IO3 = 1+NFLEVG*(JB_STRUCT%SPJB_VARS_INFO(JFIELD)%IPTJB-1)
    ENDIF
  ENDDO

!     *    1.2  Total T increments

  ALLOCATE(ZGPT(NPROMA,NFLEVG,NGPBLKS))
  ZSPT(:,:)=0._JPRB
  ZGPT(:,:,:)=0._JPRB

!*         1.3 Retrieve gridpoint trajectory/background

  ALLOCATE (ZGMV5(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
  ALLOCATE (ZGMV5S(NPROMA,YT5%NDIMS,NGPBLKS))
  ALLOCATE (ZGFL5(NPROMA,NFLEVG,NDIM5,NGPBLKS))
  CALL GET_TRAJ_GRID(YDGMV,YDGMV5,ZGMV5,ZGMV5S,ZGFL5,KSTEP=0)

  ALLOCATE (ZGMV7(NPROMA,NFLEVG,YT5%NDIM,NGPBLKS))
  ALLOCATE (ZGMV7S(NPROMA,YT5%NDIMS,NGPBLKS))
  ALLOCATE (ZGFL7(NPROMA,NFLEVG,NDIM5,NGPBLKS))
  CALL GET_TRAJ_GRID(YDGMV,YDGMV5,ZGMV7,ZGMV7S,ZGFL7,KSTEP=0,LDBACKGR=.TRUE.)

!*         1.4 Gridpoint change of variable

  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    CALL JBCHVARAD(ICEND,ZGPT(:,:,IBL),PGP3(1,IQ:IQ+NFLEVG-1,IBL),&
                 & PGP3(:,IO3:IO3+NFLEVG-1,IBL),                  &
                 & ZGMV5(:,:,YT5%MT, IBL),ZGFL5 (:,:,YQ%MP5, IBL),&
                 & ZGFL5(:,:,YO3%MP5,IBL),ZGMV5S(:,  YT5%MSP,IBL),&
                 & ZGMV7(:,:,YT5%MT, IBL),ZGFL7 (:,:,YQ%MP5, IBL),&
                 & ZGFL7(:,:,YO3%MP5,IBL),ZGMV7S(:,  YT5%MSP,IBL))
  ENDDO 

!*         1.5 Transform total T increments to spectral space

IF (LELAM) THEN
  CALL ABOR1('CVAR3AD: HUMIDITY ANALYSIS CHANGE - CONTACT E. HOLM')
ELSE
  CALL INV_TRANSAD(PSPSCALAR=ZSPT,KVSETSC=NBSETLEV,KRESOL=NRESOL,KPROMA=NPROMA,&
                 & PGP=ZGPT)
ENDIF

YDSPEC%T(:,:) = YDSPEC%T(:,:) + ZSPT(:,:)

!*         1.6 Deallocate

  IF (ALLOCATED(ZGPT))   DEALLOCATE(ZGPT)
  IF (ALLOCATED(ZGMV5))  DEALLOCATE(ZGMV5)
  IF (ALLOCATED(ZGMV5S)) DEALLOCATE(ZGMV5S)
  IF (ALLOCATED(ZGFL5))  DEALLOCATE(ZGFL5)
  IF (ALLOCATED(ZGMV7))  DEALLOCATE(ZGMV7)
  IF (ALLOCATED(ZGMV7S)) DEALLOCATE(ZGMV7S)
  IF (ALLOCATED(ZGFL7))  DEALLOCATE(ZGFL7)

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CVAR3AD',1,ZHOOK_HANDLE)
END SUBROUTINE CVAR3AD
