SUBROUTINE JGNRAD(CDCONF,KNUMB,KSTGLO,&
 & PT5,PGFL5,PSP5,&
 & PVOR,PDIV,PT,PQ,PO3,PSP)

!      JGNRAD - Adjoint of JGNR
!               Adjoint of change of variable from (un)balanced model 
!               variables to the control variables in gridpoint space, 
!               including normalization by forecast error standard 
!               deviations.

!     Arguments :
!     -----------
!     Input:
!       CDCONF - configuration of work
!       KNUMB - number of grid point columns for which computations
!               are performed
!       KSTGLO - global offset
!     Input:
!       PT5      - trajectory temperature
!       PGFL5    - trajectory GFL
!       PSP5     - trajectory surface pressure
!     Input and output:
!       PVOR     - vorticity
!       PDIV     - divergence
!       PT       - temperature
!       PQ       - humidity
!       PO3      - ozone
!       PSP      - surface pressure

!     Author:  W. HECKLEY    *ECMWF*
!     -------

!     Modifications:
!     --------------
!     ORIGINAL 90-03-09.
!     MODIFIED W HECKLEY 91-01-20
!     Modified : 91-10-15 Bill Heckley and Mats Hamrud ECMWF
!                         Use of MIOLIB for IO on forecast error files
!     Bill Heckley 04:02:92 - Provision for use of either P or T as
!                             mass variable
!     Bill Heckley 10:03:92 - Projection onto vertical eigenvectors
!     Bill Heckley 30:03:92 - IO scheme
!     E Andersson  09:03:94 - Avoid IO if LNONSEP, u,v,P
!     M Fisher     20:09:95 - Univariate tropics
!     Mats Hamrud  95-12-15   Remove NFGM .ne. 1, cleaning
!     Mats Hamrud  96-03-15   Preparation for message passing
!     F. Bouttier  96-04-17   Modification of vertical correlations
!     J. Derber    96-07-17   Implement LJGBAL option
!     F. Bouttier  96-07-17   Correct comments
!     M. Fisher    01:08:96 - Normalize vorticity and divergence with
!                             vorticity errors instead of wind errors
!     E. Andersson 96-10-15   Re-introduce LCFCE (=const bg errors)
!     M.Fisher     96-12-05   LCFCE now done by setting ZFCE constant
!     E.Holm       98-01-12   Included ozone
!     E.Holm       01-10-02   Include gridpoint change of humidity variable
!                             and rewrite comments
!     E.Holm       05-06-03   Temporary reduction of stratospheric
!                             humidity errors and pure q analysis in
!                             stratosphere
!     M.Hamrud     03-08-01   GFL introduction
!     M.Hamrud     01-Oct-2003 CY28 Cleaning
!     M.Hamrud     01-Dec-2003 CY28R1 Cleaning
!     E.Holm       04-01-23   Include gridpoint change of ozone variable
!     L.Isaksen    29-06-04   Moved from scan2mtl to cvargptl; simplified
!     E.Holm       05-04-04   Smooth transition from tropospheric RH
!                             to stratospheric q control variable
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
USE YOMCST   , ONLY :       RV       ,RCPV     ,RETV     ,RCW      ,&
 & RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
 & RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
 & RALPD    ,RBETD    ,RGAMD    ,RD       ,RG    ,RKAPPA  
USE YOMJG    , ONLY : LJGNRSGP ,LJB_NONLINEAR_CVHUM,&
 & LJB_NONLINEAR_CVO3 ,NOFCEF
USE YOMFCEB  , ONLY : NFCEBVO  ,NFCEBQ   ,&
 & NFCEBO3  ,NFCEBTU  ,NFCEBD   ,NFCEBSPU ,FCEBUF  
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES   ,&
 & R5LES    ,R5IES   ,R5ALVCP  ,R5ALSCP  ,RALVDCP  ,RALSDCP ,&
 & RTWAT    ,RTICE   ,RTICECU  ,RTWAT_RTICE_R, RTWAT_RTICECU_R  
USE YOM_YGFL , ONLY : YGFL     ,YQ       ,YO3
USE YOMJBCHVAR , ONLY : RQT, RHMIN, RHSTD, O3MIN, O3STD

IMPLICIT NONE


CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTGLO 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT5(NPROMA,NFLEVG)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL5(NPROMA,NFLEVG,YGFL%NDIM5)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSP5(NPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVOR(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PDIV(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PT(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQ(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PO3(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSP(NPROMA) 
REAL(KIND=JPRB) :: ZPRE5 (NPROMA,0:NFLEVG  ),ZPRE5F (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZDELP5(NPROMA,0:NFLEVG+1),ZRDELP5(NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZLNPR5(NPROMA,  NFLEVG  ),ZALPH5 (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZRTGR5(NPROMA,  NFLEVG  )
REAL(KIND=JPRB) :: ZRPRE5(NPROMA,  NFLEVG  ),ZRPP5  (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZES5  (NPROMA,  NFLEVG  ),ZRH5   (NPROMA,NFLEVG)
REAL(KIND=JPRB) :: ZQTBAL(NPROMA), ZQSIGMA(NPROMA)
REAL(KIND=JPRB) :: ZQ5(NPROMA,NFLEVG)

REAL(KIND=JPRB),TARGET  :: ZFCE   (NPROMA,NOFCEF)
REAL(KIND=JPRB),POINTER :: ZFCEVO (:,:)
REAL(KIND=JPRB),POINTER :: ZFCEQ  (:,:)
REAL(KIND=JPRB),POINTER :: ZFCEO3 (:,:)
REAL(KIND=JPRB),POINTER :: ZFCETU (:,:)
REAL(KIND=JPRB),POINTER :: ZFCED  (:,:)
REAL(KIND=JPRB),POINTER :: ZFCESPU(:)

INTEGER(KIND=JPIM) :: ILTROP(NPROMA), ILEVM2

INTEGER(KIND=JPIM) :: IEND, IENDC, IPCT, IST, ISTC, JROF, JLEV

REAL(KIND=JPRB) :: ZSTAB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttre.h"
#include "fcttrm.h"
#include "fjbchvar.h"

#include "abor1.intfb.h"
#include "gppref.intfb.h"
#include "gppreh.intfb.h"
#include "gprh.intfb.h"
#include "gpxyb.intfb.h"
#include "qneglim.intfb.h"
#include "sc2rdg.intfb.h"
! -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGNRAD',0,ZHOOK_HANDLE)
IF (CDCONF /= 'G' .AND. CDCONF /= 'W') THEN
  WRITE(*,'('' INVALID CDCONF, IN JGNRAD:'',A)') CDCONF
  CALL ABOR1('JGNRAD: ABOR1 CALLED')
ENDIF

IST   = 1
IEND  = KNUMB
ISTC  = 1
IENDC = KNUMB

IPCT = 1
CALL SC2RDG(FCEBUF,IPCT,KSTGLO,ISTC,IENDC,ZFCE)

ZFCEVO  => ZFCE(:,NFCEBVO+1:NFCEBVO+NFLEVG)
ZFCED   => ZFCE(:,NFCEBD +1:NFCEBD +NFLEVG)
ZFCEQ   => ZFCE(:,NFCEBQ +1:NFCEBQ +NFLEVG)
IF (YO3%LACTIVE) ZFCEO3  => ZFCE(:,NFCEBO3+1:NFCEBO3+NFLEVG)
ZFCETU  => ZFCE(:,NFCEBTU+1:NFCEBTU+NFLEVG)
ZFCESPU => ZFCE(:,NFCEBSPU+1)

! -------------------------------------------------------------------

!*    2.   NORMALIZATION BY FORECAST ERRORS

!                          Surface Pressure
DO JROF=IST,IEND
  PSP(JROF) = PSP(JROF)/ZFCESPU(JROF)
ENDDO
!                          Ozone 
IF (YO3%LACTIVE) THEN
  IF (.NOT.LJGNRSGP) THEN
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PO3(JROF,JLEV) = PO3(JROF,JLEV)/ZFCEO3(JROF,JLEV)
      ENDDO
    ENDDO
  ENDIF
ENDIF
!                          Specific humidity
IF (CDCONF == 'G' .AND. .NOT.LJGNRSGP) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PQ(JROF,JLEV) = PQ(JROF,JLEV) / ZFCEQ(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF
!                          Mass or Temperature
DO JLEV=1,NFLEVG
  DO JROF=IST,IEND
    PT(JROF,JLEV) = PT(JROF,JLEV)/ZFCETU(JROF,JLEV)
  ENDDO
ENDDO

!                          Divergence
DO JLEV=1,NFLEVG
  DO JROF=IST,IEND
    PDIV(JROF,JLEV) = PDIV(JROF,JLEV)/ZFCED(JROF,JLEV)
  ENDDO
ENDDO
!                         Vorticity
DO JLEV=1,NFLEVG
  DO JROF=IST,IEND
    PVOR(JROF,JLEV) = PVOR(JROF,JLEV)/ZFCEVO(JROF,JLEV)
  ENDDO
ENDDO


!     *    1.   CHANGE OF VARIABLE

IF(LJB_NONLINEAR_CVHUM) THEN

!*         1.1  Humidity (q' --> RH'/sigma(RH_b))

!*         1.1.0  Initialize auxiliary arrays (from trajectory)

!*         1.1.0.1   Compute pressure at full levels

  DO JROF=IST,IEND
    ZPRE5(JROF,NFLEVG)=EXP(PSP5(JROF))
  ENDDO

  CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE5)

  CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC,&
   & ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5,&
   & ZRPRE5,ZRPP5)  

  CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH5,ZPRE5,ZPRE5F)

!*         1.1.0.2   Compute relative humidity

  ZQ5(:,:)=PGFL5(:,:,YQ%MP5)
  CALL QNEGLIM (ZQ5,1,NPROMA,1,NFLEVG,IST,IEND,1,NFLEVG)
  CALL GPRH(.FALSE.,NPROMA,IST,IEND,NFLEVG,1.0_JPRB,0.0_JPRB,&
   & ZQ5,PT5,ZPRE5F,ZES5,ZRH5)  

!*         1.1.0.3   Compute tropopause height from lapse rate definition

  ILEVM2=NFLEVG-2
  DO JROF=IST,IEND
    ILTROP(JROF)=ILEVM2
  ENDDO

  DO JLEV=1,ILEVM2
    DO JROF=IST,IEND
      IF (ZPRE5F(JROF,JLEV) >= 7.E3_JPRB .AND.&
         & ZPRE5F(JROF,JLEV) <= 5.E4_JPRB) THEN  
        ZSTAB=ZPRE5F(JROF,JLEV+1)*(PT5(JROF,JLEV+2)-PT5(JROF,JLEV))/&
         & (PT5(JROF,JLEV+1)*(ZPRE5F(JROF,JLEV+2)-ZPRE5F(JROF,JLEV)))+&
         & RD*PT5(JROF,JLEV+1)*2.5E-4_JPRB/(RG*RG)  
        IF (ILTROP(JROF) == ILEVM2 .AND. ZSTAB > RKAPPA) THEN
          ILTROP(JROF)=JLEV
        ENDIF
      ELSEIF (ZPRE5F(JROF,JLEV) > 5.E4_JPRB .AND. ILTROP(JROF) == ILEVM2)THEN
        ILTROP(JROF)=JLEV-1
      ENDIF
    ENDDO
  ENDDO

!*         1.1.1  Adjoint of relative humidity transform

  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      ZQSIGMA(JROF)=FQSIGMA(JLEV,ZRH5(JROF,JLEV))
      ZQTBAL(JROF)=1.0_JPRB
      IF (JLEV <= ILTROP(JROF)) THEN
        ZQTBAL(JROF)=0.0_JPRB
        ZQSIGMA(JROF)=0.000000001_JPRB*ZQSIGMA(JROF)
      ELSEIF (JLEV == ILTROP(JROF)+1) THEN
        ZQTBAL(JROF)=0.1_JPRB
        ZQSIGMA(JROF)=0.1_JPRB*ZQSIGMA(JROF)
      ELSEIF (JLEV == ILTROP(JROF)+2) THEN
        ZQTBAL(JROF)=0.2_JPRB
        ZQSIGMA(JROF)=0.2_JPRB*ZQSIGMA(JROF)
      ELSEIF (JLEV == ILTROP(JROF)+3) THEN
        ZQTBAL(JROF)=0.5_JPRB
        ZQSIGMA(JROF)=0.5_JPRB*ZQSIGMA(JROF)
      ELSEIF (JLEV == ILTROP(JROF)+4) THEN
        ZQTBAL(JROF)=0.8_JPRB
        ZQSIGMA(JROF)=0.8_JPRB*ZQSIGMA(JROF)
      ELSEIF (JLEV == ILTROP(JROF)+5) THEN
        ZQTBAL(JROF)=0.9_JPRB
        ZQSIGMA(JROF)=0.9_JPRB*ZQSIGMA(JROF)
      ENDIF
    ENDDO

    DO JROF=IST,IEND
      PT  (JROF,JLEV) = PT(JROF,JLEV)&
       & -PQ(JROF,JLEV)*ZRH5(JROF,JLEV)*FOETB(PT5(JROF,JLEV))&
       & *ZQTBAL(JROF)/ZQSIGMA(JROF)  
      PQ(JROF,JLEV) = PQ(JROF,JLEV)*&
       & (ZRH5(JROF,JLEV)/ZQ5(JROF,JLEV))&
       & /ZQSIGMA(JROF)  
    ENDDO
  ENDDO

ENDIF

IF (YO3%LACTIVE) THEN

!*         1.2  Ozone (o3' --> o3'/sigma(o3_b))

  IF(LJB_NONLINEAR_CVO3) THEN

!*         1.2.1  Adjoint of ozone transform

    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PO3(JROF,JLEV) = PO3(JROF,JLEV)&
         & /FO3SIGMA(JLEV,PGFL5(JROF,JLEV,YO3%MP5))
      ENDDO
    ENDDO

  ENDIF

ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('JGNRAD',1,ZHOOK_HANDLE)
END SUBROUTINE JGNRAD
