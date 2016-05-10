SUBROUTINE GNH_CONV_NHVAR(&
 ! ----- INPUT ---------------------------------------------------------------
 & YDGEOMETRY, LDMODEL_TO_FILE,&
 ! ----- INPUT-OUTPUT --------------------------------------------------------
 & PU,PV,PT,PTL,PTM,PSPD,PSPDL,PSPDM,PSVD,PSP,PSPL,PSPM,&
 & PQ,PQL,PQM,PL,PLL,PLM,PI,PIL,PIM,PR,PS,PG,&
 ! ----- OUTPUT --------------------------------------------------------------
 & PSNHX&
 &)

!* GNH_CONV_NHVAR - Conversion of NH variables (model to file and vice-versa)
!                   Grid-point part.

! Purpose
! -------
!   Converts NH pressure departure and vertical divergence
!   between model and file.
!   Files contain "pre-prehyd" and "-G.dw". 
!   Modifies spectral buffers:
!     SPSPD
!     SPSVD
!     SPNHX (only for d4 + file ---> model conversion)

!   Remark:
!    If LRWSDLR=T, replace "prehyd" by "presim" in comments, and note that
!     horizontal gradients are semi-reduced ones (i.e. (r/a)*nabla).

! Interface
! ---------
!  * INPUT:
!     LDMODEL_TO_FILE - switch for model to file / file to model conversion

!  * INPUT-OUTPUT:
!     PU     : U-wind
!     PV     : V-wind
!     PT     : temperature
!     PTL    : zonal comp of grad(temperature)
!     PTM    : merid comp of grad(temperature)
!     PSPD   : NH pressure departure variable "spd"
!     PSPDL  : zonal comp of grad(spd)
!     PSPDM  : merid comp of grad(spd)
!     PSVD   : NH vertical divergence variable "svd"
!     PSP    : log(prehyd)
!     PSPL   : zonal comp of grad(log(prehyd))
!     PSPM   : merid comp of grad(log(prehyd))
!     PQ     : moisture
!     PQL    : zonal comp of grad(moisture)
!     PQM    : merid comp of grad(moisture)
!     PL     : liquid water
!     PLL    : zonal comp of grad(liquid water)
!     PLM    : merid comp of grad(liquid water)
!     PI     : ice
!     PIL    : zonal comp of grad(ice)
!     PIM    : merid comp of grad(ice)
!     PR     : rain
!     PS     : snow
!     PG     : graupels

!  * OUTPUT:
!     PSNHX: "X" divergence variable for case nvdvar=4.


! Externals
! ---------

! Method
! ------
!   See documentation

! Reference
! ---------

! Author
! ------
!   07-Feb-2005 K. Yessad (after the old routine GNHPDVDCONV)

! Modifications
! -------------
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   K. Yessad (Dec 2009): Finalise NH-deep layer model + bug corrections.
!   G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TGSGEOM and TOROG
!   K. Yessad (Dec 2011): Use GPHPRE.
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RD
USE YOMCVER  , ONLY : LVFE_GW
USE YOMDYNA  , ONLY : NVDVAR, NPDVAR, LRWSDLR, LRWSDLR2, RC_PD1
USE YOMOROG  , ONLY : YROROG
USE YOM_YGFL , ONLY : YGFL
USE PAR_RDLR , ONLY : JP_DIMR, JP_RSAF, JP_ASRF, JP_RSAH, JP_ASRH
USE INTDYN_MOD,ONLY : YYTXYB

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)    :: YDGEOMETRY
LOGICAL,INTENT(IN)            :: LDMODEL_TO_FILE 
REAL(KIND=JPRB),INTENT(INOUT) :: PU   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PV   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PT   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTL  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTM  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PSPD (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PSPDL(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PSPDM(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PSVD (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PSP  (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB),INTENT(INOUT) :: PSPL (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB),INTENT(INOUT) :: PSPM (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB),INTENT(INOUT) :: PQ   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PQL  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PQM  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PL   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PLL  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PLM  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PI   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PIL  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PIM  (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PR   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PS   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PG   (YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(OUT)   :: PSNHX(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)

!------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JIST,JLEV
INTEGER(KIND=JPIM) :: IST,IEND,IPROMA,IBL
LOGICAL            :: LLDER,LLGWF,LLGDWI

REAL(KIND=JPRB) :: ZOROGL(YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZOROGM(YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZPDEP (YDGEOMETRY%YRDIM%NPROMA,  YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZXYB  (YDGEOMETRY%YRDIM%NPROMA,  YDGEOMETRY%YRDIMV%NFLEVG,YYTXYB%NDIM)
REAL(KIND=JPRB) :: ZPREH (YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPREF (YDGEOMETRY%YRDIM%NPROMA,  YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZX    (YDGEOMETRY%YRDIM%NPROMA,  YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZR    (YDGEOMETRY%YRDIM%NPROMA,  YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRNHPPI(YDGEOMETRY%YRDIM%NPROMA,  YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZUS   (YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZVS   (YDGEOMETRY%YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZGWH  (YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZGWF  (YDGEOMETRY%YRDIM%NPROMA,  YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRDLR (YDGEOMETRY%YRDIM%NPROMA,0:YDGEOMETRY%YRDIMV%NFLEVG,JP_DIMR)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gnhdlr.intfb.h"
#include "gnhx.intfb.h"
#include "gpgw.intfb.h"
#include "gphpre.intfb.h"
#include "gprcp.intfb.h"
#include "gpuvs.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNH_CONV_NHVAR',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP,  &
 & YDSPGEOM=>YDGEOMETRY%YSPGEOM, YDCSGEOM=>YDGEOMETRY%YRCSGEOM, YDCSGEOM_NB=>YDGEOMETRY%YRCSGEOM_NB,  &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM, YDGSGEOM_NB=>YDGEOMETRY%YRGSGEOM_NB, YDHSLMER=>YDGEOMETRY%YRHSLMER,  &
 & YDLAP=>YDGEOMETRY%YRLAP, YDCSGLEG=>YDGEOMETRY%YRCSGLEG, YDSTADLR=>YDGEOMETRY%YRSTADLR,  &
 & YDVAB=>YDGEOMETRY%YRVAB, &
  & YDVETA=>YDGEOMETRY%YRVETA, YDVFE=>YDGEOMETRY%YRVFE, YDVSLETA=>YDGEOMETRY%YRVSLETA, YDVSPLIP=>YDGEOMETRY%YRVSPLIP)
ASSOCIATE(YI=>YGFL%YI, YL=>YGFL%YL, YQ=>YGFL%YQ, &
 & NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT)

!------------------------------------------------------------------------------

IF (LRWSDLR2.AND.LVFE_GW) THEN
  ! Conversions between G(Delta w) and "dver" not yet coded in this case.
  CALL ABOR1(' GNH_CONV_NHVAR: LRWSDLR2=T not yet coded for LVFE_GW')
ENDIF

!* 1. GRID POINT COMPUTATIONS
!     -----------------------

!* 1.0 MULTIPLICATION BY MAP FACTOR

! orography
DO JIST=1,NGPTOT,NPROMA
  IST    = JIST                      ! first element
  IEND   = MIN(IST+NPROMA-1,NGPTOT)  ! last element
  IPROMA = IEND-IST+1                ! actual number of elements
  IBL=(JIST-1)/NPROMA+1
  ZOROGL(IST:IEND)=YROROG(IBL)%OROGL(1:IPROMA)*YDGSGEOM(IBL)%GM(1:IPROMA)
  ZOROGM(IST:IEND)=YROROG(IBL)%OROGM(1:IPROMA)*YDGSGEOM(IBL)%GM(1:IPROMA)
ENDDO

! horizontal wind:
DO JLEV=1,NFLEVG
  PU(1:NGPTOT,JLEV)=PU(1:NGPTOT,JLEV)*YDGSGEOM_NB%GM(1:NGPTOT)
  PV(1:NGPTOT,JLEV)=PV(1:NGPTOT,JLEV)*YDGSGEOM_NB%GM(1:NGPTOT)
ENDDO

IF (NVDVAR == 4) THEN

  ! surface pressure (GMVS)
  PSPL(1:NGPTOT)=PSPL(1:NGPTOT)*YDGSGEOM_NB%GM(1:NGPTOT)
  PSPM(1:NGPTOT)=PSPM(1:NGPTOT)*YDGSGEOM_NB%GM(1:NGPTOT)

  ! GMV:
  DO JLEV = 1,NFLEVG
    PTL  (1:NGPTOT,JLEV)=PTL  (1:NGPTOT,JLEV)*YDGSGEOM_NB%GM(1:NGPTOT)
    PTM  (1:NGPTOT,JLEV)=PTM  (1:NGPTOT,JLEV)*YDGSGEOM_NB%GM(1:NGPTOT)
    PSPDL(1:NGPTOT,JLEV)=PSPDL(1:NGPTOT,JLEV)*YDGSGEOM_NB%GM(1:NGPTOT)
    PSPDM(1:NGPTOT,JLEV)=PSPDM(1:NGPTOT,JLEV)*YDGSGEOM_NB%GM(1:NGPTOT)
  ENDDO ! JLEV

  ! GFL:
  DO JLEV = 1,NFLEVG
    IF (YQ%LSP) THEN
      PQM(1:NGPTOT,JLEV)=PQM(1:NGPTOT,JLEV)*YDGSGEOM_NB%GM(1:NGPTOT)
      PQL(1:NGPTOT,JLEV)=PQL(1:NGPTOT,JLEV)*YDGSGEOM_NB%GM(1:NGPTOT)
    ENDIF
    IF (YL%LSP) THEN
      PLM(1:NGPTOT,JLEV)=PLM(1:NGPTOT,JLEV)*YDGSGEOM_NB%GM(1:NGPTOT)
      PLL(1:NGPTOT,JLEV)=PLL(1:NGPTOT,JLEV)*YDGSGEOM_NB%GM(1:NGPTOT)
    ENDIF
    IF (YI%LSP) THEN
      PIM(1:NGPTOT,JLEV)=PIM(1:NGPTOT,JLEV)*YDGSGEOM_NB%GM(1:NGPTOT)
      PIL(1:NGPTOT,JLEV)=PIL(1:NGPTOT,JLEV)*YDGSGEOM_NB%GM(1:NGPTOT)
    ENDIF
  ENDDO ! JLEV

ENDIF

IF ( LDMODEL_TO_FILE ) THEN

  !* 1.1 TRANSFORM FROM MODEL TO FILE

  ! loop through sections of length NPROMA
  DO JIST=1,NGPTOT,NPROMA

    IST    = JIST                      ! first element
    IEND   = MIN(IST+NPROMA-1,NGPTOT)  ! last element
    IPROMA = IEND-IST+1                ! actual number of elements
    IBL=(JIST-1)/NPROMA+1

    !* 1.1.1 COMPUTE PRESSURES

    ZPREH(1:IPROMA,NFLEVG)=EXP(PSP(IST:IEND))
    CALL GPHPRE(IPROMA,NFLEVG,1,IPROMA,YDVAB,ZPREH(1:IPROMA,:),PXYB=ZXYB(1:IPROMA,:,:),PRESF=ZPREF(1:IPROMA,:))

    !* 1.1.2 COMPUTE TERM X (IF NVDVAR=4)

    IF (NVDVAR == 4) THEN

      CALL GNHX(YDGEOMETRY,IPROMA,1,IPROMA,YROROG(IBL)%OROG,&
       & ZOROGL(IST:IEND),ZOROGM(IST:IEND),&
       & PSP(IST:IEND),PSPL(IST:IEND),PSPM(IST:IEND),&
       & PT(IST:IEND,:),PTL(IST:IEND,:),PTM(IST:IEND,:),&
       & PQ(IST:IEND,:),PQL(IST:IEND,:),PQM(IST:IEND,:),&
       & PL(IST:IEND,:),PLL(IST:IEND,:),PLM(IST:IEND,:),&
       & PI(IST:IEND,:),PIL(IST:IEND,:),PIM(IST:IEND,:),&
       & PR(IST:IEND,:),PS(IST:IEND,:),PG(IST:IEND,:),&
       & PU(IST:IEND,:),PV(IST:IEND,:),&
       & PSPD(IST:IEND,:),PSPDL(IST:IEND,:),PSPDM(IST:IEND,:),&
       & ZX(1:IPROMA,:)&
       & )

    ENDIF

    !* 1.1.4 Compute "r/a", "a/r" when useful. 

    IF (LRWSDLR) THEN

      ! Compute presim/pre:
      !  log(pre/presim) + rc_pd1*rcorpdf -> presim/pre
      IF ( NPDVAR == 2 ) THEN
        DO JLEV=1,NFLEVG
          ZRNHPPI(1:IPROMA,JLEV)=&
           & 1.0_JPRB/EXP(PSPD(IST:IEND,JLEV)-RC_PD1*YDSTADLR%RCORPDF(JLEV))
        ENDDO
      ENDIF

      ! Compute R:
      CALL GPRCP(IPROMA,1,IPROMA,NFLEVG,&
       & PQ=PQ(IST:IEND,:),PQI=PI(IST:IEND,:),PQL=PL(IST:IEND,:),&
       & PQR=PR(IST:IEND,:),PQS=PS(IST:IEND,:),PQG=PG(IST:IEND,:),&
       & PR=ZR(1:IPROMA,:))

      ! Compute "r/a", "a/r":
      CALL GNHDLR(YDGEOMETRY,IPROMA,NFLEVG,1,IPROMA,PT(IST:IEND,:),ZR(1:IPROMA,:),&
       & ZRNHPPI(1:IPROMA,:),ZXYB(1:IPROMA,:,YYTXYB%M_LNPR),ZXYB(1:IPROMA,:,YYTXYB%M_ALPH),&
       & YROROG(IBL)%OROG,ZRDLR(1:IPROMA,0:NFLEVG,1:JP_DIMR))

    ENDIF

    !* 1.1.5 TRANSFORM PD

    DO JLEV=1,NFLEVG

      IF ( NPDVAR == 2 ) THEN
        IF (LRWSDLR) THEN
          ! LRWSDLR=T: log(pre/presim) + rc_pd1*rcorpdf -> pre-presim
          PSPD(IST:IEND,JLEV) =&
           & ( EXP(PSPD(IST:IEND,JLEV)-RC_PD1*YDSTADLR%RCORPDF(JLEV))-1.0_JPRB )*&
           & ZPREF(1:IPROMA,JLEV)
        ELSE
          ! LRWSDLR=F: log(pre/prehyd) -> pre-prehyd
          PSPD(IST:IEND,JLEV) = ( EXP(PSPD(IST:IEND,JLEV))-1.0_JPRB )*&
           & ZPREF(1:IPROMA,JLEV)
        ENDIF
      ENDIF

    ENDDO  ! JLEV = 1,NFLEVG

    !* 1.1.6 TRANSFORM VD

    DO JLEV=1,NFLEVG

      IF ( NVDVAR == 3 ) THEN
        ! dver -> -G(r**2/a**2)(dw) or -G*(d(r**2/a**2)w)
        PSVD(IST:IEND,JLEV) = RD*PT(IST:IEND,JLEV)*&
         & ZXYB(1:IPROMA,JLEV,YYTXYB%M_LNPR)*PSVD(IST:IEND,JLEV)/&
         & ( PSPD(IST:IEND,JLEV)/ZPREF(1:IPROMA,JLEV)+1.0_JPRB )  
      ELSEIF ( NVDVAR == 4 ) THEN
        ! d4 -> -G(r**2/a**2)(dw) or -G*(d(r**2/a**2)w)
        PSVD(IST:IEND,JLEV) = (PSVD(IST:IEND,JLEV)-ZX(1:IPROMA,JLEV))*&
         & RD*PT(IST:IEND,JLEV)*ZXYB(1:IPROMA,JLEV,YYTXYB%M_LNPR)/&
         & ( PSPD(IST:IEND,JLEV)/ZPREF(1:IPROMA,JLEV)+1.0_JPRB)  
      ENDIF

    ENDDO  ! JLEV = 1,NFLEVG

    IF (LRWSDLR) THEN
      IF (LRWSDLR2) THEN
        ! -G*(d(r**2/a**2)w) -> -G(dw)
        IF (LVFE_GW) THEN
          CALL ABOR1('GNH_CONV_NHVAR 1.1.6: case not yet coded!') 
          ! integral and derivative must be applied to (r**2/a**2 -1)w
        ELSE
          ! Compute surface wind:
          LLDER=.FALSE.
          CALL GPUVS(NFLEVG,IPROMA,1,IPROMA,LLDER,&
           & PU(IST:IEND,:),PV(IST:IEND,:),ZUS(1:IPROMA),ZVS(1:IPROMA))
          ! Compute G(r**2/a**2)w:
          LLGWF=.FALSE.
          LLGDWI=.TRUE.
          CALL GPGW(YDGEOMETRY,NFLEVG,IPROMA,1,IPROMA,LLGWF,LLGDWI,&
           & ZOROGL(IST:IEND),ZOROGM(IST:IEND),&
           & ZXYB(1:IPROMA,:,YYTXYB%M_LNPR),ZXYB(1:IPROMA,:,YYTXYB%M_ALPH),&
           & ZUS(1:IPROMA),ZVS(1:IPROMA),&
           & PT(IST:IEND,:),PSVD(IST:IEND,:),ZRNHPPI(1:IPROMA,:),&
           & ZGWH(1:IPROMA,:),ZGWF(1:IPROMA,:),LDRWSDLR=LRWSDLR,&
           & LDRWSDLR2=LRWSDLR2,PRDLR=ZRDLR(1:IPROMA,:,1:JP_DIMR))
          ! Compute Gw:
          DO JLEV=0,NFLEVG
            ZGWH(1:IPROMA,JLEV)=ZGWH(1:IPROMA,JLEV)*&
             & ZRDLR(1:IPROMA,JLEV,JP_ASRH)*ZRDLR(1:IPROMA,JLEV,JP_ASRH)
          ENDDO
          ! Compute -G(dw):
          DO JLEV=1,NFLEVG
            PSVD(IST:IEND,JLEV)=ZGWH(1:IPROMA,JLEV-1)-ZGWH(1:IPROMA,JLEV)
          ENDDO
        ENDIF
      ELSE
        ! -G(r**2/a**2)(dw) -> -G(dw)
        DO JLEV=1,NFLEVG
          PSVD(IST:IEND,JLEV) = PSVD(IST:IEND,JLEV)*&
           & ZRDLR(1:IPROMA,JLEV,JP_ASRF)*ZRDLR(1:IPROMA,JLEV,JP_ASRF)
        ENDDO
      ENDIF
    ENDIF

  ENDDO  ! JIST = 1,NGPTOT,NPROMA

ELSE

  !* 1.2 TRANSFORM FROM FILE TO MODEL

  ! loop through sections of length NPROMA
  DO JIST=1,NGPTOT,NPROMA

    IST    = JIST                      ! first element
    IEND   = MIN(IST+NPROMA-1,NGPTOT)  ! last element
    IPROMA = IEND-IST+1                ! actual number of elements
    IBL=(JIST-1)/NPROMA+1

    !* 1.2.1 COMPUTE PRESSURES

    ZPREH(1:IPROMA,NFLEVG)=EXP(PSP(IST:IEND))
    CALL GPHPRE(IPROMA,NFLEVG,1,IPROMA,YDVAB,ZPREH(1:IPROMA,:),PXYB=ZXYB(1:IPROMA,:,:),PRESF=ZPREF(1:IPROMA,:))

    !* 1.2.2 Transform PD

    DO JLEV=1,NFLEVG

      IF ( NPDVAR == 2 ) THEN
        ! LRWSDLR=F: save "pre-prehyd" in ZPDEP 
        ! LRWSDLR=T: save "pre-presim" in ZPDEP 
        ZPDEP(1:IPROMA,JLEV)=PSPD(IST:IEND,JLEV)
        PSPD(IST:IEND,JLEV) = LOG( PSPD(IST:IEND,JLEV)/ZPREF(1:IPROMA,JLEV)+1.0_JPRB )  
        IF (LRWSDLR) PSPD(IST:IEND,JLEV)=PSPD(IST:IEND,JLEV)+RC_PD1*YDSTADLR%RCORPDF(JLEV)
      ENDIF

      ! For the horizontal derivatives of "spd" the formula used is:
      !  dQcha = [d(pre-prehyd) - (pre-prehyd) (dprehyd/prehyd)]
      !          /[(pre-prehyd)+prehyd]
      !  (if LRWSDLR, read "presim" instead of "prehyd")
      IF ( NVDVAR == 4 ) THEN
        IF ( NPDVAR == 2 ) THEN
          PSPDL(IST:IEND,JLEV)=&
           & ( PSPDL(IST:IEND,JLEV)&
           & - ZPDEP(1:IPROMA,JLEV)*ZXYB(1:IPROMA,JLEV,YYTXYB%M_RTGR)*PSPL(IST:IEND) )&
           & /(ZPDEP(1:IPROMA,JLEV)+ZPREF(1:IPROMA,JLEV))
          PSPDM(IST:IEND,JLEV)=&
           & ( PSPDM(IST:IEND,JLEV)&
           & - ZPDEP(1:IPROMA,JLEV)*ZXYB(1:IPROMA,JLEV,YYTXYB%M_RTGR)*PSPM(IST:IEND) )&
           & /(ZPDEP(1:IPROMA,JLEV)+ZPREF(1:IPROMA,JLEV))
        ENDIF
      ENDIF

    ENDDO ! JLEV

    !* 1.2.3 Compute "r/a", "a/r" when useful. 

    IF (LRWSDLR) THEN

      ! Compute presim/pre:
      DO JLEV=1,NFLEVG
        ZRNHPPI(1:IPROMA,JLEV)=ZPREF(1:IPROMA,JLEV)&
         & /(ZPDEP(1:IPROMA,JLEV)+ZPREF(1:IPROMA,JLEV))
      ENDDO

      ! Compute R:
      CALL GPRCP(IPROMA,1,IPROMA,NFLEVG,&
       & PQ=PQ(IST:IEND,:),PQI=PI(IST:IEND,:),PQL=PL(IST:IEND,:),&
       & PQR=PR(IST:IEND,:),PQS=PS(IST:IEND,:),PQG=PG(IST:IEND,:),&
       & PR=ZR(1:IPROMA,:))

      ! Compute "r/a", "a/r":
      CALL GNHDLR(YDGEOMETRY,IPROMA,NFLEVG,1,IPROMA,PT(IST:IEND,:),ZR(1:IPROMA,:),&
       & ZRNHPPI(1:IPROMA,:),ZXYB(1:IPROMA,:,YYTXYB%M_LNPR),ZXYB(1:IPROMA,:,YYTXYB%M_ALPH),&
       & YROROG(IBL)%OROG,ZRDLR(1:IPROMA,0:NFLEVG,1:JP_DIMR))

    ENDIF

    !* 1.2.4 Transform VD (first part without X-term (NVDVAR=4))

    IF (LRWSDLR) THEN
      IF (LRWSDLR2) THEN
        ! -G(dw) -> -G(d(r**2/a**2)w)
        IF (LVFE_GW) THEN
          CALL ABOR1('GNH_CONV_NHVAR 1.2.4: case not yet coded!') 
          ! integral and derivative must be applied to (r**2/a**2 -1)w
        ELSE
          ! Compute surface wind:
          LLDER=.FALSE.
          CALL GPUVS(NFLEVG,IPROMA,1,IPROMA,LLDER,&
           & PU(IST:IEND,:),PV(IST:IEND,:),ZUS(1:IPROMA),ZVS(1:IPROMA))
          ! Compute Gw:
          LLGWF=.FALSE.
          LLGDWI=.TRUE.
          CALL GPGW(YDGEOMETRY,NFLEVG,IPROMA,1,IPROMA,LLGWF,LLGDWI,&
           & ZOROGL(IST:IEND),ZOROGM(IST:IEND),&
           & ZXYB(1:IPROMA,:,YYTXYB%M_LNPR),ZXYB(1:IPROMA,:,YYTXYB%M_ALPH),&
           & ZUS(1:IPROMA),ZVS(1:IPROMA),&
           & PT(IST:IEND,:),PSVD(IST:IEND,:),ZRNHPPI(1:IPROMA,:),&
           & ZGWH(1:IPROMA,:),ZGWF(1:IPROMA,:),LDRWSDLR=LRWSDLR,&
           & LDRWSDLR2=.FALSE.,PRDLR=ZRDLR(1:IPROMA,:,1:JP_DIMR))
          ! Compute G(r**2/a**2)w:
          DO JLEV=0,NFLEVG
            ZGWH(1:IPROMA,JLEV)=ZGWH(1:IPROMA,JLEV)*&
             & ZRDLR(1:IPROMA,JLEV,JP_RSAH)*ZRDLR(1:IPROMA,JLEV,JP_RSAH)
          ENDDO
          ! Compute -G(d(r**2/a**2)w):
          DO JLEV=1,NFLEVG
            PSVD(IST:IEND,JLEV)=ZGWH(1:IPROMA,JLEV-1)-ZGWH(1:IPROMA,JLEV)
          ENDDO
        ENDIF
      ELSE
        ! -G(dw) -> -G(r**2/a**2)(dw)
        DO JLEV=1,NFLEVG
          PSVD(IST:IEND,JLEV) = PSVD(IST:IEND,JLEV)*&
           & ZRDLR(1:IPROMA,JLEV,JP_RSAF)*ZRDLR(1:IPROMA,JLEV,JP_RSAF)
        ENDDO
      ENDIF
    ENDIF
    ! Provides "dver".
    DO JLEV=1,NFLEVG
      PSVD(IST:IEND,JLEV) = PSVD(IST:IEND,JLEV)/&
       & ( RD*PT(IST:IEND,JLEV)*ZXYB(1:IPROMA,JLEV,YYTXYB%M_LNPR) )*&
       & ( ZPDEP(1:IPROMA,JLEV)/ZPREF(1:IPROMA,JLEV)+1.0_JPRB )  
    ENDDO

    !* 1.2.5 COMPUTE TERM X (IF NVDVAR=4) THEN ADD IT TO d3

    IF (NVDVAR == 4) THEN

      CALL GNHX(YDGEOMETRY,IPROMA,1,IPROMA,YROROG(IBL)%OROG,&
       & ZOROGL(IST:IEND),ZOROGM(IST:IEND),&
       & PSP(IST:IEND),PSPL(IST:IEND),PSPM(IST:IEND),&
       & PT(IST:IEND,:),PTL(IST:IEND,:),PTM(IST:IEND,:),&
       & PQ(IST:IEND,:),PQL(IST:IEND,:),PQM(IST:IEND,:),&
       & PL(IST:IEND,:),PLL(IST:IEND,:),PLM(IST:IEND,:),&
       & PI(IST:IEND,:),PIL(IST:IEND,:),PIM(IST:IEND,:),&
       & PR(IST:IEND,:),PS(IST:IEND,:),PG(IST:IEND,:),&
       & PU(IST:IEND,:),PV(IST:IEND,:),&
       & PSPD(IST:IEND,:),PSPDL(IST:IEND,:),PSPDM(IST:IEND,:),&
       & ZX(1:IPROMA,:)&
       & )

      DO JLEV=1,NFLEVG
        PSVD(IST:IEND,JLEV)=PSVD(IST:IEND,JLEV)+ZX(1:IPROMA,JLEV)
        PSNHX(IST:IEND,JLEV) = ZX(1:IPROMA,JLEV)
      ENDDO ! JLEV

    ENDIF

  ENDDO ! JIST

ENDIF  ! LDMODEL_TO_FILE

!------------------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GNH_CONV_NHVAR',1,ZHOOK_HANDLE)

END SUBROUTINE GNH_CONV_NHVAR

