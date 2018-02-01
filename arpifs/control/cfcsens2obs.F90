SUBROUTINE CFCSENS2OBS(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YD_BG,YD_TRAJEC,YDJOT,YDVARBC,YDTCV5,YDGOM,YDGOM5,YDTCV,YDTCV_BGC,YDODB)

!     *cfcsens2obs*  - Controls the forcast sensitivity to observation at 1 level.

!     Purpose.
!     --------
!          Controls the forcast sensitivity to observation at 1 level 

!     Interface.
!     ----------
!        *CALL* *cfcsens2obs
!     Reference.
!     ----------

!     Author.
!     -------
!        Carla Cardinali
!     15-Feb-2013 M. Fisher : Introduce CVA_STRUCT, SCALP_STRUCT, CVA_DATA
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC encapsulated in an object
!      O. Marsden    August 2016 Removed use of SPA3

!     ------------------------------------------------------------------

USE GEOMETRY_MOD  , ONLY : GEOMETRY
USE FIELDS_MOD    , ONLY : FIELDS
USE MTRAJ_MOD     , ONLY : MTRAJ
USE TYPE_MODEL    , ONLY : MODEL
USE PARKIND1      , ONLY : JPIM, JPRB
USE YOMHOOK       , ONLY : LHOOK, DR_HOOK
USE YOMVAR        , ONLY : NSIM4D, EVBCGL, LWRIEVEC, RCVGE, NITER, LJCDFI,&
 &                         LFCOBS, NITER_MIN
USE JO_TABLE_MOD  , ONLY : JO_TABLE
USE YOMCVA        , ONLY : CVA_STRUCT, SCALP_STRUCT, CVA_DATA
USE YOMCT0        , ONLY : LOBS
USE YOMLUN        , ONLY : NULOUT, NULERR 
USE YOMVRTL       , ONLY : LTLINT
USE YOMJG         , ONLY : JB_STRUCT
USE YOMTRAJ       , ONLY : TRAJ_TYPE
USE VARBC_CLASS   , ONLY : CLASS_VARBC
USE TOVSCV_MOD    , ONLY : TOVSCV
USE TOVSCV_BGC_MOD, ONLY : TOVSCV_BGC
USE SUPERGOM_CLASS, ONLY : CLASS_SUPERGOM
USE DBASE_MOD     , ONLY : DBASE
USE CONTROL_VECTORS_MOD
USE SPECTRAL_FIELDS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(INOUT) :: YDGEOMETRY  !! INOUT needed for call to SIM4D
TYPE(FIELDS)        ,INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)         ,INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)         ,INTENT(INOUT) :: YDMODEL
TYPE(TRAJ_TYPE)     ,INTENT(IN)    :: YD_BG
TYPE(TRAJ_TYPE)     ,INTENT(IN)    :: YD_TRAJEC
TYPE(JO_TABLE)      ,INTENT(INOUT) :: YDJOT
TYPE(CLASS_VARBC)   ,INTENT(INOUT) :: YDVARBC
TYPE(TOVSCV)        ,INTENT(INOUT) :: YDTCV5
TYPE(TOVSCV_BGC)    ,INTENT(IN)    :: YDTCV_BGC
TYPE(CLASS_SUPERGOM),INTENT(INOUT) :: YDGOM, YDGOM5
TYPE(TOVSCV)        ,INTENT(INOUT) :: YDTCV
CLASS(DBASE)        ,INTENT(INOUT) :: YDODB

INTEGER(KIND=JPIM) :: INEVECS

CHARACTER(LEN=20) :: CL_CFILE, CL_CFILE1

TYPE(CONTROL_VECTOR) :: YL_ZLANCZOS, YL_ZVAZGTLS, YL_ZVAZG, YL_ZVAZG2,&
    & YL_YVAZX_SAVE
TYPE(CONTROL_VECTOR) :: YLCGLWK(NITER+1)
TYPE(SPECTRAL_FIELD) :: YLSP_X

REAL(KIND=JPRB) :: ZWORK(NITER+1,4)

INTEGER(KIND=JPIM) :: IDUM, ITER, JJ

REAL(KIND=JPRB) :: ZEPS, ZF, ZSAVELANCZOS, ZFI, ZVAZGNO, ZGI, ZGOLUBL_INV, ZGOLUBU_INV,&
 & ZGOLUBL_LOG, ZGOLUBU_LOG  

LOGICAL :: LLGOLUB, LLSGTOBSS, LLASG, LLBASG
REAL(KIND=JPRB) :: ZHOOK_HANDLE
REAL(KIND=JPRB) :: ZZ1, ZZ1SAVE

!     ------------------------------------------------------------------

#include "readvec.intfb.h"
#include "cnt3tl.intfb.h"
#include "congrad.intfb.h"
#include "prosca.intfb.h"
#include "sim4d.intfb.h"
#include "spnorm.intfb.h"
#include "write_spec_grib.intfb.h"
#include "writeoba.intfb.h"
#include "chavarinad.intfb.h"
#include "chavarin.intfb.h"
#include "caininad.intfb.h"
#include "state2spec.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CFCSENS2OBS',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDLAP=>YDGEOMETRY%YRLAP)
ASSOCIATE(NMSMAX=>YDDIM%NMSMAX, NSMAX=>YDDIM%NSMAX, NSPEC2=>YDDIM%NSPEC2, &
 & NUMP=>YDDIM%NUMP, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & MYMS=>YDLAP%MYMS, &
 & NALLMS=>YDMP%NALLMS, NPSURF=>YDMP%NPSURF, NPTRLL=>YDMP%NPTRLL, &
 & NPTRMS=>YDMP%NPTRMS, NUMLL=>YDMP%NUMLL)
!     ------------------------------------------------------------------

!        1.  Compute initial cost-function and gradient.
!            -------------------------------------------

WRITE(NULOUT,*) '--- Variational job : initial call to ',&
 & 'simulator ----------------------------'  
IDUM=-999
ZF=0.0_JPRB
NSIM4D=0
LFCOBS=.FALSE.
!JB_STRUCT%JB_DATA%LSUBBG=.false.

WRITE(NULOUT,*) '-@@------cfcsen2obs----0'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)
WRITE(NULOUT,*) '1)before SIM4D  LSUBBG=',JB_STRUCT%JB_DATA%LSUBBG
CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,4,IDUM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,NSIM4D,YDJOT,YDVARBC,YDTCV5,YDGOM,YDTCV,YDTCV_BGC,YDGOM5,YDODB)
WRITE(NULOUT,*) '-@@------cfcsen2obs----1'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)
ZVAZGNO=0.0_JPRB
ZFI=ZF
CALL PROSCA(IDUM,CVA_STRUCT%YVAZG,CVA_STRUCT%YVAZG,ZVAZGNO)
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)
WRITE(NULOUT,*) '-@@------cfcsen2obs----2'
ZGI=ZVAZGNO
WRITE(UNIT=NULOUT,FMT='('' INITIAL GRADIENT NORM SQUARED : ''&
 & ,E14.7,'' COST FUNCTION : '',E14.7)')&
 & ZGI,ZFI  
!     ------------------------------------------------------------------

!        2.    Solve a linerar system equations

!        2.1   Initialize and Read the Sensitivity Gradient.

CALL ALLOCATE_CTLVEC(YL_ZLANCZOS)
CALL ALLOCATE_SPEC(YLSP_X,NFLEVL,NFLEVG,NUMP,MYMS,NSMAX,NMSMAX,NALLMS,NPTRMS,&
 & NUMLL,NPTRLL,NPSURF,CVA_DATA%NVA3D,CVA_DATA%NVA2D,CVA_DATA%NGRBVAR)

ZEPS=RCVGE
ITER=NITER

WRITE(NULOUT,*) '-@@------cfcsen2obs----3---'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)
!ALLOCATE(ZSPA3(NFLSUR,NSPEC2,NS3D))
!ALLOCATE(ZSPA2(NSPEC2,NS2D))
!IF(NPSP == 1) then
!  ZSPA2(:,1:NFD2D) = SPA3%SP2D(:,1:NFD2D)
!  SPA3%SP2D(:,1:NFD2D) = 0.0_JPRB
!ENDIF
!ZSPA3(:,:,:)=SPA3%SP3D(:,:,:)
!SPA3%SP3D(:,:,:)=0.0_JPRB

LFCOBS=.TRUE.
CALL READVEC(YDGEOMETRY,'sensgrad',LDJB=.FALSE.,YDSP3=YDFIELDS%YRSPEC)
LFCOBS=.FALSE.

!SPQ(:,:)=0.0_JPRB
!SPO3(:,:)=0.0_JPRB
!IF(NPSP==1) SPSP(:)=0.0_JPRB
!SPT(:,:)=0.0_JPRB
!SPVOR(:,:)=0.0_JPRB
!SPDIV(:,:)=0.0_JPRB

!dot product computation valid from spectral to grid point 
YLSP_X=0.0_JPRB
CALL STATE2SPEC(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC,YLSP_X)
ZZ1 = DOT_PRODUCT(YLSP_X,YLSP_X,.TRUE.)
WRITE(NULOUT,*) '-@@------cfcsen2obs----3.5---'
WRITE(NULOUT,*) 'Consistent dot product <dx,dx>= ', ZZ1
WRITE(NULERR,*) 'Consistent dot product <dx,dx>= ', ZZ1



WRITE(NULOUT,*) '-@@------cfcsen2obs----4---'
CALL SPNORM(YDGEOMETRY,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC)




!============= trasform SPA3 in ZLANCZOS control vector

YL_ZLANCZOS%DATA = 0.0_JPRB

JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
CALL CHAVARINAD(YDGEOMETRY,YDMTRAJ,YDFIELDS,YDMODEL,YL_ZLANCZOS,&
              & YD_BG,YD_TRAJEC,YDVARBC,JB_STRUCT,YDTCV,YDTCV_BGC)
JB_STRUCT%JB_DATA%LSUBBG=.TRUE.

!No projection on B 

!===================================interpolate  Spectral Field   dj/dxa in Observation Space=======
LLSGTOBSS=.FALSE.
IF(LLSGTOBSS) THEN

  CALL ALLOCATE_CTLVEC(YL_ZVAZG)
  YL_ZVAZG%DATA=YL_ZLANCZOS%DATA
  CALL CAININAD(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YL_ZVAZG,YDVARBC)
  CL_CFILE(1:20)='ldsolBLCSgrad'

  CALL WRITE_SPEC_GRIB(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,CL_CFILE,YDFIELDS%YRSPEC)
  CALL DEALLOCATE_CTLVEC(YL_ZVAZG)

ENDIF

!=================================== SG  Norm Test with ZLANCZOS =======
CALL ALLOCATE_CTLVEC(YL_ZVAZG)
YL_ZVAZG%DATA=YL_ZLANCZOS%DATA*SCALP_STRUCT%YSCALPSQRT%DATA
ZF = SQRT(DOT_PRODUCT (YL_ZVAZG,YL_ZVAZG))
ZSAVELANCZOS=ZF
WRITE (NULOUT,*) 'ZLANCZOS--> SG Norm=   ',ZF
WRITE (NULOUT,*) 'Compare SPA3', ZZ1,' versus ZLANCZOS Norm',ZF
CALL DEALLOCATE_CTLVEC(YL_ZVAZG)

!================= Test linear equation solver version of congrad:    code block 1

!--- save starting gradient for the test in block 2
CALL ALLOCATE_CTLVEC (YL_ZVAZGTLS)
CALL ALLOCATE_CTLVEC(YL_ZVAZG)
YL_ZVAZGTLS%DATA = CVA_STRUCT%YVAZG%DATA

!================ END test code block 1 =============

!        2.2   Solve the linear system

DO JJ=1,NITER+1
  CALL ALLOCATE_CTLVEC(YLCGLWK(JJ))
ENDDO

INEVECS=ITER+1
LLGOLUB = .FALSE.
CALL CONGRAD(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,CVA_STRUCT%YVAZX,CVA_STRUCT%YVAZG,YL_ZLANCZOS,ZEPS,EVBCGL,ITER,INEVECS,&
 & NITER_MIN,&
 & ZGOLUBU_INV,ZGOLUBL_INV,ZGOLUBU_LOG,ZGOLUBL_LOG,&
 & YLCGLWK,ZWORK,&
 & LDEVECS=LWRIEVEC,LDSOLVE=.TRUE.,LD_LGOLUB=LLGOLUB,&
 & LD_INFO_CONVERGENCE=.FALSE.,YDJOT=YDJOT,YDVARBC=YDVARBC,YDGOM=YDGOM,YDGOM5=YDGOM5,YDODB=YDODB)

!save the solution
CALL ALLOCATE_CTLVEC (YL_YVAZX_SAVE)
YL_YVAZX_SAVE%DATA = CVA_STRUCT%YVAZX%DATA
 
DO JJ=1,NITER+1
  CALL DEALLOCATE_CTLVEC(YLCGLWK(JJ))
ENDDO

WRITE(NULOUT,*) '-@@------cfcsens2obs--check the CONGRAD X'
YL_ZVAZG%DATA=CVA_STRUCT%YVAZX%DATA*SCALP_STRUCT%YSCALPSQRT%DATA
ZF = SQRT(DOT_PRODUCT (YL_ZVAZG,YL_ZVAZG))
WRITE (NULOUT,*) 'Norm after CONGRAD=',ZF

!===================================WRITE Spectral Field   Adj/dxa=======
LLASG=.FALSE.
IF(LLASG) THEN

  CALL ALLOCATE_CTLVEC(YL_ZVAZG2)
  YL_ZVAZG2%DATA=CVA_STRUCT%YVAZX%DATA
  CALL CAININAD(YDGEOMETRY,YDFIELDS,YDMODEL%YRML_GCONF,YL_ZVAZG2,YDVARBC)
  CL_CFILE1(1:20)='ldsolASgrad'

  CALL WRITE_SPEC_GRIB(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,CL_CFILE1,YDFIELDS%YRSPEC)
  CALL DEALLOCATE_CTLVEC(YL_ZVAZG2)

ENDIF

!================= Test linear equation solver version of congrad:    code block 2

!--- CONGRAD returns x such that J"(x-x_0) = ZLANCZOS
!--- check the solution. First calculate J"(x-x_0) = grad(J(x))-grad(J(x_0))


ZF=0.0_JPRB
CALL SIM4D(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,4,IDUM,CVA_STRUCT%YVAZX,ZF,CVA_STRUCT%YVAZG,NSIM4D,YDJOT,YDVARBC,YDTCV5,YDGOM,YDTCV,YDTCV_BGC,YDGOM5,YDODB)
YL_ZVAZG%DATA = CVA_STRUCT%YVAZG%DATA - YL_ZVAZGTLS%DATA

!--- subtract ZLANCZOS and calculate the norm -- it should be small, and
!--- roughly equal to the final "Estimated gradient norm" from congrad

YL_ZVAZG%DATA=(YL_ZVAZG%DATA-YL_ZLANCZOS%DATA)*SCALP_STRUCT%YSCALPSQRT%DATA
ZF = SQRT(DOT_PRODUCT (YL_ZVAZG,YL_ZVAZG))
WRITE (NULOUT,*) 'equation solver test: norm of residual=',ZF
WRITE (NULOUT,*) 'roughly equal to the final Estimated gradient norm from congrad'

!--- calculate with norm of right hand side
YL_ZLANCZOS%DATA=YL_ZLANCZOS%DATA*SCALP_STRUCT%YSCALPSQRT%DATA
ZF = SQRT(DOT_PRODUCT (YL_ZLANCZOS,YL_ZLANCZOS))
WRITE (NULOUT,*) 'norm right-hand-side =',ZF, ' should be the same of norm of YL_ZLANCZOS =', ZSAVELANCZOS
CALL DEALLOCATE_CTLVEC(YL_ZVAZGTLS)
CALL DEALLOCATE_CTLVEC(YL_ZVAZG)
!=============================================================== END test =============


! when A=I
!CVA_STRUCT%YVAZX%data=YL_ZLANCZOS%data

CVA_STRUCT%YVAZX%DATA = YL_YVAZX_SAVE%DATA
CALL DEALLOCATE_CTLVEC(YL_YVAZX_SAVE)

! apply the back square root B trasformation before the interpolation

JB_STRUCT%JB_DATA%LSUBBG=.FALSE.
CALL CHAVARIN(YDGEOMETRY,YDMTRAJ,YDFIELDS,YDMODEL,CVA_STRUCT%YVAZX,&
            & YD_BG,YD_TRAJEC,YDVARBC,JB_STRUCT,YDTCV,YDTCV_BGC)
JB_STRUCT%JB_DATA%LSUBBG=.TRUE.

! NO projection on the B matrix 

!SPQ(:,:)=0.0_JPRB
!SPO3(:,:)=0.0_JPRB
!IF(NPSP==1) SPSP(:)=0.0_JPRB
!SPT(:,:)=0.0_JPRB
!SPVOR(:,:)=0.0_JPRB
!SPDIV(:,:)=0.0_JPRB

!dot product computation valid from spectral to grid point 
ZZ1SAVE=ZZ1  !save the first spa3 norm
YLSP_X=0.0_JPRB
CALL STATE2SPEC(YDGEOMETRY,YDFIELDS%YRGFL,YDMODEL%YRML_GCONF,YDFIELDS%YRSPEC,YLSP_X)
ZZ1 = DOT_PRODUCT(YLSP_X,YLSP_X,.TRUE.)
WRITE(NULOUT,*) '-@@------cfcsen2obs----5---'
WRITE (NULOUT,*)'        after readvec                 befor CNT3TL'
WRITE (NULOUT,*)'SPA3-norm at the start = ', ZZ1SAVE, ' and at the end = ', ZZ1

WRITE (NULERR,*)'        after readvec                 befor CNT3TL'
WRITE (NULERR,*)'SPA3-norm at the start = ', ZZ1SAVE, ' and at the end = ', ZZ1

CALL DEALLOCATE_CTLVEC(YL_ZLANCZOS)
CALL DEALLOCATE_SPEC(YLSP_X)

!===================================WRITE Spectral Field   BAdj/dxa=======
LLBASG=.FALSE.
IF(LLBASG) THEN
  CL_CFILE1(1:20)='ldsolBASgrad'
  CALL WRITE_SPEC_GRIB(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,CL_CFILE1,YDFIELDS%YRSPEC)
ENDIF
!=========================================================================

! LIDMODEL=.true.  to test the single obs experiment
! LIDMODEL=.true. works only if in var/sualltl GVM_DEPART are allocated by taking out LFD3GAT from the if
!LIDMODEL=.true. 


!        2.3   Interpolate to the Observation space

LFCOBS=.TRUE.
LTLINT=.TRUE.
LJCDFI=.FALSE.
CALL CNT3TL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YDJOT,YDVARBC,YDTCV5,YDGOM,YDTCV,YDGOM5,YDODB)

CALL FLUSH(NULOUT)

!      3.2 Save observation files with feed-back diagnostics.

IF (LOBS ) THEN
  CALL GSTATS(47,0)
  WRITE(NULOUT,*) '--- Variational job : write final obs ',&
   & 'files -------------------------------'
  WRITE(NULOUT,'('' ** WRITE-OUT OBS.  '')')
  CALL WRITEOBA(YDODB,YDGEOMETRY)
  CALL GSTATS(47,1)
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CFCSENS2OBS',1,ZHOOK_HANDLE)
END SUBROUTINE CFCSENS2OBS
