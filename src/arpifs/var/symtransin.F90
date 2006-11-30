SUBROUTINE SYMTRANSIN(PST7,PGFLT7,PSPS7)

!     SYMTRANSIN - Nonlinear inverse transform from the control
!                  variable to the analysis increments using
!                  a "symmetrizing transform". 
!                  Only for humidity and ozone so far.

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

!                    dx_n = dx/sigma_bg{[f(x_an)+f(x_bg)]/2}

!                  For relative humidity this reduces to

!                    dRH_n = dRH/sigma_bg(RH_bg+dRH/2)

!                  This formulation maps asymmetric background errors
!                  to symmetric ones. The inverse transform solved here
!                  updates the initial estimate of dRH from the linear
!                  inner loops in the outer loop by solving

!                    dRH_n - dRH/sigma_bg(RH_bg+dRH/2) = 0

!                  One iteration of the secant method is performed,
!                  which gives enough accuracy.

!     Externals:   CUANCAPE - estimate CAPE
!     ----------   GPPRE    - calculate pressure
!                  GPRH     - calculate relative humidity
!                  SPEREE   - spectral to grid-point transform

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Elias Holm: 04-01-23 Added ozone
!        Elias Holm: 04-12-21 Change between RH (trop) and q(strat)
!                             vertical geometry independent 
!        Elias Holm: 05-04-04 Spindown reduction via capping of positive
!                             RH increments for RH_b>0.8 and CAPE>125,
!                             CAPE calucaleted in CUANCAPE.
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY :     NFLEVL   ,NFLEVG   ,&
 & NPROMA   ,NSPEC2  ,NGPBLKS  
USE YOMSP    , ONLY : SPT      ,SPSP
USE YOMCST   , ONLY : RV       ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
 & RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
 & RALPD    ,RBETD    ,RGAMD    ,RD       ,RG    ,RKAPPA
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R,&
 & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  
USE YOMGEM   , ONLY : VBH      ,VAH      ,NGPTOT
USE YOMMP    , ONLY : NBSETLEV
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YGFL     ,YQ       ,YO3
USE YOMJBCHVAR , ONLY : RQT, RHMIN, RHSTD, O3MIN, O3STD
USE YOMJG    , ONLY : LJB_NONLINEAR_CVHUM, LJB_NONLINEAR_CVO3,&
 & LJB_SPINDOWN

IMPLICIT NONE

REAL(KIND=JPRB)   ,INTENT(IN)    :: PST7(NFLEVL,NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFLT7(NPROMA,NFLEVG,YGFL%NDIM0,NGPBLKS) 
REAL(KIND=JPRB)                  :: PSPS7(NSPEC2) ! Argument NOT used
REAL(KIND=JPRB) :: ZPRSH0(NPROMA,0:NFLEVG),ZPRSH7(NPROMA,0:NFLEVG)
REAL(KIND=JPRB) :: ZPRSF0(NPROMA,NFLEVG),ZPRSF7(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZTT0(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB) :: ZTT7(NPROMA,NFLEVG,NGPBLKS)
REAL(KIND=JPRB) :: ZPS0(NPROMA,NGPBLKS)
REAL(KIND=JPRB) :: ZPS7(NPROMA,NGPBLKS)
REAL(KIND=JPRB) :: ZES0(NPROMA,NFLEVG),ZRH0(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZES7(NPROMA,NFLEVG),ZRH7(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZCAPE(NPROMA)
REAL(KIND=JPRB) :: ZRHCV,ZDRH0,ZDRH1,ZFRH0,ZFRH1,ZRHSEC
REAL(KIND=JPRB) :: ZO3CV,ZDO30,ZDO31,ZFO30,ZFO31,ZO3SEC

INTEGER(KIND=JPIM) :: IBL, IEND,&
 & IPCT, IST, JKGLO, JROF, JLEV  
INTEGER(KIND=JPIM) :: ILTROP(NPROMA), ILEVM2
REAL(KIND=JPRB) :: ZSTAB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttrm.h"
#include "fcttre.h"
#include "fjbchvar.h"

INTERFACE
#include "inv_trans.h"
END INTERFACE

#include "gppre.intfb.h"
#include "gprh.intfb.h"
#include "speree.intfb.h"
#include "cuancape.intfb.h"

!     ------------------------------------------------------------------

!*       1.  CONVERT T AND PS TO GRIDPOINT SPACE.
!            ------------------------------------
!     SPECRTSM/DM is normally not called because LSPRT is set false
!     locally inside RDFPINC. Note, SPECRT is not exactly invertible.

!*       1.1   BAKGROUND

IF (LHOOK) CALL DR_HOOK('SYMTRANSIN',0,ZHOOK_HANDLE)
CALL INV_TRANS(PSPSCALAR=PST7,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZTT7)
CALL SPEREE(1,1,PSPS7,ZPS7)

!*       1.2   ANALYSIS

CALL INV_TRANS(PSPSCALAR=SPT,KVSETSC=NBSETLEV,KPROMA=NPROMA,PGP=ZTT0)
CALL SPEREE(1,1,SPSP,ZPS0)

!     ------------------------------------------------------------------

!*       2.  CALCULATE PRESSURE AND RH
!            -------------------------

IPCT=1
DO JKGLO=1,NGPTOT,NPROMA
  IBL=(JKGLO-1)/NPROMA+1
  IST  = 1
  IEND = MIN(NPROMA,NGPTOT-JKGLO+1)

!*       2.1   BACKGROUND 

!              PS
  DO JROF=IST,IEND
    ZPRSH7(JROF,NFLEVG)= EXP(ZPS7(JROF,IBL))
  ENDDO
!              P(ETA)
  CALL GPPRE(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRSH7,ZPRSF7)
!              RH
!  CALL QNEGLIM (GFL(1,1,YQ%MP,IBL),1,NPROMA,1,NFLEVG,IST,IEND,1,NFLEVG)
  CALL GPRH(.FALSE.,NPROMA,IST,IEND,NFLEVG,2.0_JPRB,0.0_JPRB,&
   & PGFLT7(1,1,YQ%MP,IBL),ZTT7(1,1,IBL),ZPRSF7,ZES7,ZRH7)  

!*       2.2   ANALYSIS 

!              PS
  DO JROF=IST,IEND
    ZPRSH0(JROF,NFLEVG)= EXP(ZPS0(JROF,IBL))
  ENDDO
!              P(ETA)
  CALL GPPRE(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRSH0,ZPRSF0)
!              RH
!*       2.2.1   UNCORRELATED Q CONTROL VARIABLE IN THE STRATOSPHERE
!*               This statement will be redundant when the humidity
!*               control variable is extended to include 
!*               temperature-humidity correlations.

!*       2.2.1.1   Compute tropopause height from lapse rate definition

  ILEVM2=NFLEVG-2
  DO JROF=IST,IEND
    ILTROP(JROF)=ILEVM2
  ENDDO

  DO JLEV=1,ILEVM2
    DO JROF=IST,IEND
      IF (ZPRSF0(JROF,JLEV) >= 7.E3_JPRB .AND.&
         & ZPRSF0(JROF,JLEV) <= 5.E4_JPRB) THEN
        ZSTAB=ZPRSF0(JROF,JLEV+1)*(ZTT0(JROF,JLEV+2,IBL)-ZTT0(JROF,JLEV,IBL))/&
         & (ZTT0(JROF,JLEV+1,IBL)*(ZPRSF0(JROF,JLEV+2)-ZPRSF0(JROF,JLEV)))+&
         & RD*ZTT0(JROF,JLEV+1,IBL)*2.5E-4_JPRB/(RG*RG)
        IF (ILTROP(JROF) == ILEVM2 .AND. ZSTAB > RKAPPA) THEN
          ILTROP(JROF)=JLEV
        ENDIF
      ELSEIF (ZPRSF0(JROF,JLEV) > 5.E4_JPRB .AND. ILTROP(JROF) == ILEVM2)THEN
        ILTROP(JROF)=JLEV-1
      ENDIF
    ENDDO
  ENDDO

!*       2.2.1.2   Remove temperature dependence above tropopause level

  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      IF (JLEV <= ILTROP(JROF)) THEN
        ZTT0(JROF,JLEV,IBL)=ZTT7(JROF,JLEV,IBL) 
      ELSEIF (JLEV == ILTROP(JROF)+1) THEN
        ZTT0(JROF,JLEV,IBL)=ZTT7(JROF,JLEV,IBL)&
         &+0.1_JPRB*(ZTT0(JROF,JLEV,IBL)-ZTT7(JROF,JLEV,IBL)) 
      ELSEIF (JLEV == ILTROP(JROF)+2) THEN
        ZTT0(JROF,JLEV,IBL)=ZTT7(JROF,JLEV,IBL)&
         &+0.2_JPRB*(ZTT0(JROF,JLEV,IBL)-ZTT7(JROF,JLEV,IBL)) 
      ELSEIF (JLEV == ILTROP(JROF)+3) THEN
        ZTT0(JROF,JLEV,IBL)=ZTT7(JROF,JLEV,IBL)&
         &+0.5_JPRB*(ZTT0(JROF,JLEV,IBL)-ZTT7(JROF,JLEV,IBL)) 
      ELSEIF (JLEV == ILTROP(JROF)+4) THEN
        ZTT0(JROF,JLEV,IBL)=ZTT7(JROF,JLEV,IBL)&
         &+0.8_JPRB*(ZTT0(JROF,JLEV,IBL)-ZTT7(JROF,JLEV,IBL)) 
      ELSEIF (JLEV == ILTROP(JROF)+5) THEN
        ZTT0(JROF,JLEV,IBL)=ZTT7(JROF,JLEV,IBL)&
         &+0.9_JPRB*(ZTT0(JROF,JLEV,IBL)-ZTT7(JROF,JLEV,IBL)) 
      ENDIF
    ENDDO
  ENDDO

!*       2.2.2  Limit Q so condensation does not increase in clouds (approx)  
!               Use analysis CAPE (approx)
  IF (LJB_SPINDOWN) THEN
    CALL CUANCAPE(IST,IEND,NPROMA,1,NFLEVG,ZPRSF0,ZPRSH0,&
                 &ZTT0(1,1,IBL),GFL(1,1,YQ%MP,IBL),ZCAPE)
    DO JROF=IST,IEND
      DO JLEV=ILTROP(JROF),NFLEVG
        IF( ZCAPE(JROF) > 125. .AND. ZRH7(JROF,JLEV) > 0.8_JPRB)THEN
          GFL(JROF,JLEV,YQ%MP,IBL)=MIN(GFL(JROF,JLEV,YQ%MP,IBL),             &
       &     PGFLT7(JROF,JLEV,YQ%MP,IBL)                                     &
       &    + 0.622_JPRB*ZES7(JROF,JLEV)/(ZPRSF7(JROF,JLEV)-ZES7(JROF,JLEV)) &
       &     *(RLVTT/RV)*(ZTT0(JROF,JLEV,IBL)-ZTT7(JROF,JLEV,IBL))           &
       &     /ZTT7(JROF,JLEV,IBL)**2                                       )
        ENDIF
      ENDDO
    ENDDO
  ENDIF
!*       2.3   RH ANALYSIS

  CALL GPRH(.FALSE.,NPROMA,IST,IEND,NFLEVG,2.0_JPRB,0.0_JPRB,&
   & GFL(1,1,YQ%MP,IBL),ZTT0(1,1,IBL),ZPRSF0,ZES0,ZRH0)

!     ------------------------------------------------------------------

!*       3.  NONLINEAR ADJUSTMENT
!            --------------------
!*           Here we solve the nonlinear change of control
!*           variable at full resolution. This takes into account
!*           the assymmetric behaviour of the background error
!*           pdf.

  IF (LJB_NONLINEAR_CVHUM) THEN

!*       3.1   NONLINEAR ADJUSTMENT OF RH 

    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
      IF (JLEV > ILTROP(JROF)) THEN
        ZRHCV = (ZRH0(JROF,JLEV)-ZRH7(JROF,JLEV))&
         & /FQSIGMA(JLEV,ZRH7(JROF,JLEV))  
        ZRHCV = MIN( ZRHCV,(1.0_JPRB-ZRH7(JROF,JLEV))&
         & /FQSIGMA(JLEV,0.5_JPRB*(1.0_JPRB+ZRH7(JROF,JLEV))))  
        ZRHCV = MAX( ZRHCV,-ZRH7(JROF,JLEV)&
         & /FQSIGMA(JLEV,0.5_JPRB*ZRH7(JROF,JLEV)))  
        ZDRH0 = ZRHCV*FQSIGMA(JLEV,ZRH7(JROF,JLEV))
        ZDRH0 = MIN(ZDRH0,1.0_JPRB-ZRH7(JROF,JLEV))
        ZDRH0 = MAX(ZDRH0,-ZRH7(JROF,JLEV))
  
        ZFRH0 = ZDRH0/FQSIGMA(JLEV,ZRH7(JROF,JLEV)+0.5_JPRB*ZDRH0)-ZRHCV
        ZDRH1 = ZRHCV*FQSIGMA(JLEV,ZRH7(JROF,JLEV)+0.5_JPRB*ZDRH0)
        ZFRH1 = ZDRH1/FQSIGMA(JLEV,ZRH7(JROF,JLEV)+0.5_JPRB*ZDRH1)-ZRHCV
  
        ZRHSEC=ZRH7(JROF,JLEV)+ZDRH1-ZFRH1*(ZDRH1-ZDRH0)*(ZFRH1-ZFRH0)&
         & /(ABS(ZFRH1-ZFRH0)+1.E-15)**2  
        ZRHSEC = MIN(2.0_JPRB,MAX(0.0_JPRB,ZRHSEC))
        
!*       3.1.1   INVERT ANALYSIS MODIFICATION OF RH TO Q MODIFICATION

        GFL(JROF,JLEV,YQ%MP,IBL)= ZES0(JROF,JLEV)*ZRHSEC &
         & *    (ZPRSF0(JROF,JLEV)*(1.0_JPRB+RETV)-ZES0(JROF,JLEV)*ZRHSEC*RETV)&
         & /(ABS(ZPRSF0(JROF,JLEV)*(1.0_JPRB+RETV)-ZES0(JROF,JLEV)*ZRHSEC*RETV)&
         & +1.E-15)**2   
      ENDIF
      ENDDO
    ENDDO

  ENDIF

  IF (YO3%LACTIVE .AND. LJB_NONLINEAR_CVO3) THEN

!*       3.2   NONLINEAR ADJUSTMENT OF O3

    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        ZO3CV = (GFL(JROF,JLEV,YO3%MP,IBL)-PGFLT7(JROF,JLEV,YO3%MP,IBL))&
         & /FO3SIGMA(JLEV,PGFLT7(JROF,JLEV,YO3%MP,IBL))  
        ZO3CV = MAX( ZO3CV,-PGFLT7(JROF,JLEV,YO3%MP,IBL)&
         & /FO3SIGMA(JLEV,0.5_JPRB*PGFLT7(JROF,JLEV,YO3%MP,IBL)))  
        ZDO30 = ZO3CV*FO3SIGMA(JLEV,PGFLT7(JROF,JLEV,YO3%MP,IBL))
        ZDO30 = MAX(ZDO30,-PGFLT7(JROF,JLEV,YO3%MP,IBL))
  
        ZFO30 = ZDO30/FO3SIGMA(JLEV,PGFLT7(JROF,JLEV,YO3%MP,IBL)+0.5_JPRB*ZDO30)&
         & -ZO3CV
        ZDO31 = ZO3CV*FO3SIGMA(JLEV,PGFLT7(JROF,JLEV,YO3%MP,IBL)+0.5_JPRB*ZDO30)
        ZFO31 = ZDO31/FO3SIGMA(JLEV,PGFLT7(JROF,JLEV,YO3%MP,IBL)+0.5_JPRB*ZDO31)&
         & -ZO3CV
  
        ZO3SEC=PGFLT7(JROF,JLEV,YO3%MP,IBL)+ZDO31-ZFO31*(ZDO31-ZDO30)*(ZFO31-ZFO30)&
         & /(ABS(ZFO31-ZFO30)+1.E-15)**2  
        ZO3SEC = MIN(10.0_JPRB*PGFLT7(JROF,JLEV,YO3%MP,IBL),MAX(0.0_JPRB,ZO3SEC))
      
        GFL(JROF,JLEV,YO3%MP,IBL)= ZO3SEC
      ENDDO
    ENDDO

  ENDIF

ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SYMTRANSIN',1,ZHOOK_HANDLE)
END SUBROUTINE SYMTRANSIN
