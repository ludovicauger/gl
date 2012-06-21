SUBROUTINE JGNRIAD(KNUMB,KSTGLO,&
                 &PUT0,PVT0,PVORT0,PDIVT0,PTT0,PGFL,&
                 &PSPT0,&
                 &PUT5,PVT5,PVORT5,PDIVT5,PTT5,PGFL5,&
                 &PSPT5,&
                 &PVORT1,PDIVT1,PTT1,PGFLT1,PSPT1)

!      JGNRIAD - Adjoint of JGNRI
!                Adjoint of the inverse change of variable from the control variables
!                to the (un)balanced model variables in gridpoint space,
!                including multiplication by forecast error standard deviations.

!     Arguments :
!     -----------
!     Input:
!       KNUMB - number of elements for which computations
!               are performed (used in message passing version)
!       KSTGLO - global offset
!     Output:
!       PUT0     - adjoint zonal wind
!       PVT0     - adjoint meridional wind
!       PVORT0   - adjoint vorticity
!       PDIVT0   - adjoint divergence
!       PTT0     - adjoint temperature
!       PGFL     - GFL
!       PSPT0    - adjoint surface pressure
!     Input:
!       PUT5     - trajectory zonal wind
!       PVT5     - trajectory meridional wind
!       PVORT5   - trajectory vorticity
!       PDIVT5   - trajectory divergence
!       PTT5     - trajectory temperature
!       PGFL5    - trajectory GFL
!       PSPT5    - trajectory surface pressure
!     Input:
!       PVORT1   - control variable vorticity
!       PDIVT1   - control variable divergence
!       PTT1     - control variable temperature
!       PGFLT1   - control variable GFL
!       PSPT1    - control variable surface pressure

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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMGEM   , ONLY : VBH      ,VAH      ,VC       ,VDELB
USE YOMCST   , ONLY : RPI      ,RV       ,RCPV     ,RETV     ,RCW      ,&
            &RCS      ,RLVTT    ,RLSTT    ,RTT      ,RALPW    ,&
            &RBETW    ,RGAMW    ,RALPS    ,RBETS    ,RGAMS    ,&
            &RALPD    ,RBETD    ,RGAMD    ,RD       ,RG    ,RKAPPA
USE YOMJG    , ONLY : LJGNRSGP ,LJB_NONLINEAR_CVHUM,NOFCEF
USE YOMFCEB  , ONLY : NFCEBVO  ,NFCEBZ   ,NFCEBQ   ,&
            &NFCEBO3  ,NFCEBTU  ,NFCEBD   ,NFCEBSPU ,FCEBUF
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,R4IES   ,&
            &R5LES    ,R5IES   ,R5ALVCP  ,R5ALSCP  ,RALVDCP  ,RALSDCP ,&
            &RTWAT    ,RTICE   ,RTICECU  ,RTWAT_RTICE_R, RTWAT_RTICECU_R
USE YOM_YGFL , ONLY : YGFL     ,YQ       ,YO3

IMPLICIT NONE


!     DUMMY INTEGER SCALARS

INTEGER_M, INTENT(IN) :: KNUMB, KSTGLO


REAL_B, INTENT(OUT)  :: PUT0  (NPROMA,NFLEVG), PVT0  (NPROMA,NFLEVG)
REAL_B, INTENT(OUT)  :: PVORT0(NPROMA,NFLEVG), PDIVT0(NPROMA,NFLEVG)
REAL_B, INTENT(OUT)  :: PTT0  (NPROMA,NFLEVG), PGFL  (NPROMA,NFLEVG,YGFL%NDIM)
REAL_B, INTENT(OUT)  :: PSPT0 (NPROMA)

REAL_B, INTENT(IN)  :: PUT5  (NPROMA,NFLEVG), PVT5  (NPROMA,NFLEVG)
REAL_B, INTENT(IN)  :: PVORT5(NPROMA,NFLEVG), PDIVT5(NPROMA,NFLEVG)
REAL_B, INTENT(IN)  :: PTT5  (NPROMA,NFLEVG), PGFL5 (NPROMA,NFLEVG,YGFL%NDIM5)
REAL_B, INTENT(IN)  :: PSPT5 (NPROMA)

REAL_B, INTENT(IN) :: PVORT1(NPROMA,NFLEVG), PDIVT1(NPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PTT1  (NPROMA,NFLEVG), PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1)
REAL_B, INTENT(IN) :: PSPT1 (NPROMA)

REAL_B :: ZPRE5 (NPROMA,0:NFLEVG  ),ZPRE5F (NPROMA,NFLEVG)
REAL_B :: ZDELP5(NPROMA,0:NFLEVG+1),ZRDELP5(NPROMA,NFLEVG)
REAL_B :: ZLNPR5(NPROMA,  NFLEVG  ),ZALPH5 (NPROMA,NFLEVG)
REAL_B :: ZRTGR5(NPROMA,  NFLEVG  )
REAL_B :: ZRPRE5(NPROMA,  NFLEVG  ),ZRPP5  (NPROMA,NFLEVG)
REAL_B :: ZES5  (NPROMA,  NFLEVG  ),ZRH5   (NPROMA,NFLEVG)
REAL_B :: ZQTBAL(NPROMA), ZQSIGMA(NPROMA)
REAL_B :: ZQ5(NPROMA,NFLEVG)

REAL_B,TARGET  :: ZFCE   (NPROMA,NOFCEF)
REAL_B,POINTER :: ZFCEVO (:,:)
REAL_B,POINTER :: ZFCEQ  (:,:)
REAL_B,POINTER :: ZFCEO3 (:,:)
REAL_B,POINTER :: ZFCETU (:,:)
REAL_B,POINTER :: ZFCED  (:,:)
REAL_B,POINTER :: ZFCESPU(:)

INTEGER_B :: ILTROP(NPROMA), ILEVM2

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IENDC, IPCT, IST, ISTC, JROF, JLEV

!     LOCAL REAL SCALARS
REAL_B :: ZSTAB

INTERFACE
#include "sc2rdg.h"
END INTERFACE
#include "fcttre.h"
#include "fcttrm.h"
#include "fqchvar.h"
! -------------------------------------------------------------------

iST   = 1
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

IF(LJB_NONLINEAR_CVHUM) THEN

!     *    1.   INVERSE CHANGE OF VARIABLE

!*         1.1  Humidity (RH'/sigma(RH_b) --> q')

!*         1.1.0  Initialize auxiliary (from trajectory) and local arrays

!*         1.1.0.1   Compute pressure at full levels

  DO JROF=IST,IEND
    ZPRE5(JROF,NFLEVG)=EXP(PSPT5(JROF))
  ENDDO

  CALL GPPREH(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZPRE5)

  CALL GPXYB(NPROMA,IST,IEND,NFLEVG,VDELB,VC &
            &,ZPRE5,ZDELP5(1,1),ZRDELP5,ZLNPR5,ZALPH5,ZRTGR5 &
            &,ZRPRE5,ZRPP5)

  CALL GPPREF(NPROMA,IST,IEND,NFLEVG,VAH,VBH,ZALPH5,ZPRE5,ZPRE5F)

!*         1.1.0.2   Compute relative humidity

  ZQ5(:,:)=PGFL5(:,:,YQ%MP5)
  CALL QNEGLIM (ZQ5,1,NPROMA,1,NFLEVG,IST,IEND,1,NFLEVG)
  CALL GPRH(.FALSE.,NPROMA,IST,IEND,NFLEVG,_ONE_,_ZERO_,&
            &ZQ5,PTT5,ZPRE5F,ZES5,ZRH5)

!*         1.1.0.3   Compute tropopause height from lapse rate definition

  ILEVM2=NFLEVG-2
  DO JROF=IST,IEND
    ILTROP(JROF)=ILEVM2
  ENDDO

  DO JLEV=1,ILEVM2
     DO JROF=IST,IEND
       IF (ZPRE5F(JROF,JLEV) >= 7.E3_JPRB .AND.&
         &    ZPRE5F(JROF,JLEV) <= 5.E4_JPRB) THEN
              ZSTAB=ZPRE5F(JROF,JLEV+1)*(PTT5(JROF,JLEV+2)-PTT5(JROF,JLEV))/&
         &   (PTT5(JROF,JLEV+1)*(ZPRE5F(JROF,JLEV+2)-ZPRE5F(JROF,JLEV)))+&
         &    RD*PTT5(JROF,JLEV+1)*2.5E-4_JPRB/(RG*RG)
          IF (ILTROP(JROF) == ILEVM2 .AND. ZSTAB > RKAPPA) THEN
            ILTROP(JROF)=JLEV
          ENDIF
       ELSE IF (ZPRE5F(JROF,JLEV) > 5.E4_JPRB .AND. ILTROP(JROF) == ILEVM2)THEN
        ILTROP(JROF)=JLEV-1
       ENDIF
     ENDDO
  ENDDO

!*         1.1.1  Adjoint of inverse humidity transform

  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      ZQTBAL(JROF)=FQT(JLEV)
      ZQSIGMA(JROF)=FQSIGMA(JLEV,ZRH5(JROF,JLEV))
      IF (JLEV <= ILTROP(JROF)) THEN
        ZQTBAL(JROF)=_ZERO_
        ZQSIGMA(JROF)=0.005_JPRB*ZQSIGMA(JROF)
      ENDIF
    ENDDO

    DO JROF=IST,IEND
      PTT0  (JROF,JLEV) = PTT1(JROF,JLEV)&
                        &+PGFLT1(JROF,JLEV,YQ%MP1)*ZQ5(JROF,JLEV)&
                        & *ZQTBAL(JROF)*FOETB(PTT5(JROF,JLEV))
      PGFL(JROF,JLEV,YQ%MP) = PGFLT1(JROF,JLEV,YQ%MP1)&
                        &*(ZQ5(JROF,JLEV)/ZRH5(JROF,JLEV))&
                        &*ZQSIGMA(JROF)
    ENDDO
  ENDDO

ENDIF

!*      2.  MULTIPLICATION BY FORECAST ERRORS


!                  Surface Pressure
DO JROF=IST,IEND
  PSPT0(JROF) = PSPT1(JROF)*ZFCESPU(JROF)
ENDDO
!                  Ozone
IF (YO3%LACTIVE) THEN
  IF (.NOT.LJGNRSGP) THEN
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PGFL(JROF,JLEV,YO3%MP) = PGFLT1(JROF,JLEV,YO3%MP1)*ZFCEO3(JROF,JLEV)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PGFL(JROF,JLEV,YO3%MP) = PGFLT1(JROF,JLEV,YO3%MP1)
      ENDDO
    ENDDO
  ENDIF
ENDIF
!                  Specific humidity
!                  (Note: has been operated on if LJB_NONLINEAR_CVHUM, 
!                         therefore PGFL)
IF (LJB_NONLINEAR_CVHUM) THEN
  IF (.NOT.LJGNRSGP) THEN
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PGFL(JROF,JLEV,YQ%MP)=PGFL(JROF,JLEV,YQ%MP)*ZFCEQ(JROF,JLEV)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PGFL(JROF,JLEV,YQ%MP)=PGFL(JROF,JLEV,YQ%MP)
      ENDDO
    ENDDO
  ENDIF
ELSE
  IF (.NOT.LJGNRSGP) THEN
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PGFL(JROF,JLEV,YQ%MP)=PGFLT1(JROF,JLEV,YQ%MP1)*ZFCEQ(JROF,JLEV)
      ENDDO
    ENDDO
  ELSE
    DO JLEV=1,NFLEVG
      DO JROF=IST,IEND
        PGFL(JROF,JLEV,YQ%MP)=PGFLT1(JROF,JLEV,YQ%MP1)
      ENDDO
    ENDDO
  ENDIF
ENDIF
!                  Mass
!                  (Note: has been operated on if LJB_NONLINEAR_CVHUM, 
!                         therefore PTT0)
IF (LJB_NONLINEAR_CVHUM) THEN
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PTT0(JROF,JLEV) = PTT0(JROF,JLEV)*ZFCETU(JROF,JLEV)
    ENDDO
  ENDDO
ELSE
  DO JLEV=1,NFLEVG
    DO JROF=IST,IEND
      PTT0(JROF,JLEV) = PTT1(JROF,JLEV)*ZFCETU(JROF,JLEV)
    ENDDO
  ENDDO
ENDIF

!                  Divergence
DO JLEV=1,NFLEVG
  DO JROF=IST,IEND
    PDIVT0(JROF,JLEV) = PDIVT1(JROF,JLEV)*ZFCED(JROF,JLEV)
  ENDDO
ENDDO

!                  Vorticity
DO JLEV=1,NFLEVG
  DO JROF=IST,IEND
    PVORT0(JROF,JLEV) = PVORT1(JROF,JLEV)*ZFCEVO(JROF,JLEV)
  ENDDO
ENDDO



!     ------------------------------------------------------------------

RETURN
END SUBROUTINE JGNRIAD

