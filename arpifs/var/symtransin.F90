SUBROUTINE SYMTRANSIN(PST7,PGFLT7,PSPS7)

!     SYMTRANSIN - Nonlinear inverse transform from the control
!                  variable to the analysis increments using
!                  a "symmetrizing transform". 
!                  Only for humidity so far.

!     Purpose:     Inclusion of nonlinear effects (asymmetry) in
!     --------     the background error statistics.

!     Arguments :
!     -----------
!     Input: 
!       PST7       Background temperature
!       PSPS7      Background surface pressure

!     Method:      The symmetrizing control variable transform
!     -------      normalizes the control variable dx with 
!                  a state-dependent standard deviation which 
!                  depends on the average of analysis and background
!
!                    dx_n = dx/sigma_bg{[f(x_an)+f(x_bg)]/2}
!
!                  For relative humidity this reduces to
!
!                    dRH_n = dRH/sigma_bg(RH_bg+dRH/2)
!
!                  This formulation maps asymmetric background errors
!                  to symmetric ones. The inverse transform solved here
!                  updates the initial estimate of dRH from the linear
!                  inner loops in the outer loop by solving
!
!                    dRH_n - dRH/sigma_bg(RH_bg+dRH/2) = 0
!
!                  One iteration of the secant method is performed,
!                  which gives enough accuracy.

!     Externals:   SPEREE - spectral to grid-point transform
!     ----------

!     Reference.
!     ----------
!        E. Holm et al., 2002: "Assimilation and Modelling of the
!        Hydrological Cycle: ECMWF's Status and Plans." Chapter 6.
!        ECMWF Technical Memorandum 383.

!     Author.
!     -------
!        Elias Holm, using parts of SUGPLIMDM.

!     Modifications.
!     --------------
!        Original  : 03-04-15.
!        M.Hamrud  : 03-08-01  GFL introduction
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NDLSM    ,NFLEVL   ,NFLEVG   ,&
            &NPROMA   ,NFLSUR   ,NSPEC2  ,NGPBLKS
USE YOMSP    , ONLY : SPT      ,SPSP
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
            &RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
            &RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
            &RALPD    ,RBETD    ,RGAMD
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RTWAT_RTICE_R      ,RTWAT_RTICECU_R,&
            &RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU
USE YOMGEM   , ONLY : VBH      ,VAH      ,NGPTOT
USE YOMMP    , ONLY : NBSETLEV
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YGFL     ,YQ

IMPLICIT NONE

REAL_B, INTENT(IN)  :: PST7(NFLEVL,NSPEC2), PSPS7(NSPEC2)
REAL_B, INTENT(IN)  :: PGFLT7(NPROMA,NFLEVG,YGFL%NDIM0,NGPBLKS)
! * LOCAL REAL ARRAYS:
REAL_B :: ZPRSH0(NPROMA,0:NFLEVG),ZPRSH7(NPROMA,0:NFLEVG)
REAL_B :: ZPRSF0(NPROMA,NFLEVG),ZPRSF7(NPROMA,NFLEVG)
REAL_B :: ZTT0(NPROMA,NFLEVG,(NGPTOT-1)/NPROMA+1),ZZT(NGPTOT,NFLEVG)
REAL_B :: ZTT7(NPROMA,NFLEVG,(NGPTOT-1)/NPROMA+1)
REAL_B :: ZPS0(NPROMA,(NGPTOT-1)/NPROMA+1)
REAL_B :: ZPS7(NPROMA,(NGPTOT-1)/NPROMA+1)
REAL_B :: ZRHCV,ZDRH0,ZDRH1
REAL_B :: ZFRH0,ZFRH1
REAL_B :: ZES0(NPROMA,NFLEVG),ZRH0(NPROMA,NFLEVG)
REAL_B :: ZES7(NPROMA,NFLEVG),ZRH7(NPROMA,NFLEVG)

! * LOCAL REAL SCALARS:
REAL_B :: ZDUM,ZRHM0

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IBL, IBLOCK, ICOUNT, IEND, IKBEG, IKEND,&
             &IPCT, IROF, IST, JK, JK1, JKGLO, JROF, JLEV


#include "fcttrm.h"
#include "fcttre.h"
#include "fqchvar.h"

INTERFACE
#include "inv_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.  CONVERT T AND PS TO GRIDPOINT SPACE.
!            ------------------------------------
!     SPECRTSM/DM is normally not called because LSPRT is set false
!     locally inside RDFPINC. Note, SPECRT is not exactly invertible.

!*       1.1   BAKGROUND

CALL INV_TRANS(PSPSCALAR=PST7,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZTT7)
CALL SPEREE(1,1,PSPS7,ZPS7)

!*       1.2   ANALYSIS

CALL INV_TRANS(PSPSCALAR=SPT,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZTT0)
CALL SPEREE(1,1,SPSP,ZPS0)

!*       1.3   UNCORRELATED Q CONTROL VARIABLE IN THE STRATOSPHERE
!*             This statement will be redundant when the humidity
!*             control variable is extended to include 
!*             temperature-humidity correlations.

DO JLEV=1,21
  ZTT0(:,JLEV,:)=ZTT7(:,JLEV,:)
ENDDO

!     ------------------------------------------------------------------

!*       2.  GET Q, AND CALCULATE PRESSURE AND RH
!            ------------------------------------

IPCT=1
DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
  IST  = 1
  IEND = MIN(NPROMA,NGPTOT-JKGLO+1)

!*       2.1   GET ANALYSIS 
!              Q
!              PS
  DO JROF=IST,IEND
    ZPRSH0(JROF,NFLEVG)= EXP(ZPS0(JROF,IBL))
  ENDDO
!              P(ETA)
  CALL GPPRE(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRSH0,ZPRSF0)
!              RH
  CALL QNEGLIM (GFL(1,1,YQ%MP,IBL),1,NPROMA,1,NFLEVG,IST,IEND,1,NFLEVG)
  CALL GPRH(.FALSE.,NPROMA,IST,IEND,NFLEVG,_ONE_,_ZERO_,&
            &GFL(1,1,YQ%MP,IBL),ZTT0(1,1,IBL),ZPRSF0,ZES0,ZRH0)

!*       2.2   GET BACKGROUND 

!              PS
  DO JROF=IST,IEND
    ZPRSH7(JROF,NFLEVG)= EXP(ZPS7(JROF,IBL))
  ENDDO
!              P(ETA)
  CALL GPPRE(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRSH7,ZPRSF7)
!              RH
! CALL QNEGLIM (PGFLT7(1,1,YQ%MP,IBL),1,NPROMA,1,NFLEVG,IST,IEND,1,NFLEVG)
  CALL GPRH(.FALSE.,NPROMA,IST,IEND,NFLEVG,_ONE_,_ZERO_,&
            &PGFLT7(1,1,YQ%MP,IBL),ZTT7(1,1,IBL),ZPRSF7,ZES7,ZRH7)

!*       2.3   NONLINEAR ADJUSTMENT OF RH 
!*             Here we solve the nonlinear change of control
!*             variable at full resolution and adjust specific
!*             humidity as a result. This takes into account
!*             the assymmetric behaviour of the background error
!*             pdf.

  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      ZRHCV = (ZRH0(JROF,JLEV)-ZRH7(JROF,JLEV))&
                  &/FQSIGMA(JLEV,ZRH7(JROF,JLEV))
      ZRHCV = MIN( ZRHCV,(_ONE_-ZRH7(JROF,JLEV))&
                      &/FQSIGMA(JLEV,_HALF_*(_ONE_+ZRH7(JROF,JLEV))))
      ZRHCV = MAX( ZRHCV,-ZRH7(JROF,JLEV)&
                      & /FQSIGMA(JLEV,_HALF_*ZRH7(JROF,JLEV)))
      ZDRH0 = ZRHCV*FQSIGMA(JLEV,ZRH7(JROF,JLEV))
      ZDRH0 = MIN(ZDRH0,_ONE_-ZRH7(JROF,JLEV))
      ZDRH0 = MAX(ZDRH0,-ZRH7(JROF,JLEV))

      ZFRH0 = ZDRH0/FQSIGMA(JLEV,ZRH7(JROF,JLEV)+_HALF_*ZDRH0)-ZRHCV
      ZDRH1 = ZRHCV*FQSIGMA(JLEV,ZRH7(JROF,JLEV)+_HALF_*ZDRH0)
      ZFRH1 = ZDRH1/FQSIGMA(JLEV,ZRH7(JROF,JLEV)+_HALF_*ZDRH1)-ZRHCV

      ZRHM0=ZRH7(JROF,JLEV)+ZDRH1-ZFRH1*(ZDRH1-ZDRH0)*(ZFRH1-ZFRH0)&
                      & /(ABS(ZFRH1-ZFRH0)+1.E-15)**2
      ZRHM0 = MIN(_TWO_,MAX(_ZERO_,ZRHM0))
      

!*       2.4   INVERT ANALYSIS MODIFICATION OF RH TO Q MODIFICATION

      GFL(JROF,JLEV,YQ%MP,IBL)= ZES0(JROF,JLEV)*ZRHM0 &
       & *    (ZPRSF0(JROF,JLEV)*(_ONE_+RETV)-ZES0(JROF,JLEV)*ZRHM0*RETV) &
       & /(ABS(ZPRSF0(JROF,JLEV)*(_ONE_+RETV)-ZES0(JROF,JLEV)*ZRHM0*RETV) &
       & +1.E-15)**2 
    ENDDO
  ENDDO


ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SYMTRANSIN
