SUBROUTINE GNH_CONV_NHVAR_GEOGW( &
 ! ----- INPUT ---------------------------------------------------------------
 & LDMODEL_TO_FILE, &
 ! ----- INPUT-OUTPUT --------------------------------------------------------
 & PU,PV,PT,PTL,PTM,PSPD,PSVD,PSP,PQ,PQL,PQM,PL,PI,PR,PS,PG)

!* GNH_CONV_NHVAR_GEOGW - Conversion of NH variables
!                         (model to file and vice-versa)
!                         for the Phi-Gw NH model.
!                         Grid-point part.

! Purpose
! -------
!   Converts NH geopotential and "Gw" variables between model and file.
!   Files contain "pre-prehyd" and -G.dw.
!   Modifies spectral buffers:
!     SPSPD
!     SPSVD

!   Wood and Staniforth deep-layer formulation of the equations (LRWSDLR=T)
!    is not coded for the Phi-Gw NH model.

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
!     PSVD   : NH vertical divergence variable "svd"
!     PSP    : log(prehyd)
!     PQ     : moisture
!     PQL    : zonal comp of grad(moisture)
!     PQM    : merid comp of grad(moisture)
!     PL     : liquid water
!     PI     : ice
!     PR     : rain
!     PS     : snow
!     PG     : graupels

! Externals
! ---------

! Method
! ------
!   See documentation

! Reference
! ---------

! Author
! ------
!   17-Apr-2008 K. Yessad

! Modifications
! -------------
!   K. Yessad (Dec 2011): Use GPHPRE.
!   T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RD, RV
USE YOMCT0   , ONLY : LSPRT
USE YOMCVER  , ONLY : LVERTFE, LVFE_DERIB
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYNA  , ONLY : NVDVAR, NPDVAR, LNH_GEOGW
USE YOMVERT  , ONLY : YRVAB, YRVETA, YRVFE
USE YOMGEM   , ONLY : YRGEM
USE YOMGSGEOM, ONLY : YRGSGEOM, YRGSGEOM_NB
USE YOMOROG  , ONLY : YROROG
USE YOM_YGFL , ONLY : YGFL
USE INTDYN_MOD,ONLY : YYTXYB

!------------------------------------------------------------------------------

IMPLICIT NONE

LOGICAL,INTENT(IN)            :: LDMODEL_TO_FILE 
REAL(KIND=JPRB),INTENT(INOUT) :: PU   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PV   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PT   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTL  (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PTM  (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PSPD (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PSVD (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PSP  (YRGEM%NGPTOT)
REAL(KIND=JPRB),INTENT(INOUT) :: PQ   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PQL  (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PQM  (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PL   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PI   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PR   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PS   (YRGEM%NGPTOT,YRDIMV%NFLEVG)
REAL(KIND=JPRB),INTENT(INOUT) :: PG   (YRGEM%NGPTOT,YRDIMV%NFLEVG)

!------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JIST,JLEV
INTEGER(KIND=JPIM) :: IST,IEND,IPROMA,IBL
LOGICAL            :: LLDER,LLGWF,LLGDWI

REAL(KIND=JPRB) :: ZOROGL(YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZOROGM(YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZPDEP (YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZXYB  (YRDIM%NPROMA,  YRDIMV%NFLEVG,YYTXYB%NDIM)
REAL(KIND=JPRB) :: ZPREH (YRDIM%NPROMA,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPREF (YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZR    (YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRT   (YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRTL  (YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRTM  (YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZNHPREF(YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZNHPPI(YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRNHPPI(YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZSVD  (YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZRRED (YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPHIH (YRDIM%NPROMA,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPHIHYDH(YRDIM%NPROMA,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPHIHYD(YRDIM%NPROMA, YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZUS   (YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZVS   (YRDIM%NPROMA)
REAL(KIND=JPRB) :: ZGWH  (YRDIM%NPROMA,0:YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZGWF  (YRDIM%NPROMA,  YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZIN   (YRDIM%NPROMA,0:YRDIMV%NFLEVG+1)
REAL(KIND=JPRB) :: ZOU   (YRDIM%NPROMA,YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "abor1.intfb.h"
#include "gnhpre.intfb.h"
#include "gpgeo.intfb.h"
#include "gpgw.intfb.h"
#include "gphpre.intfb.h"
#include "gprcp.intfb.h"
#include "gprt.intfb.h"
#include "gpuvs.intfb.h"
#include "verder.intfb.h"

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GNH_CONV_NHVAR_GEOGW',0,ZHOOK_HANDLE)
ASSOCIATE(YQ=>YGFL%YQ, &
 & NPROMA=>YRDIM%NPROMA, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NGPTOT=>YRGEM%NGPTOT)

!------------------------------------------------------------------------------

IF (.NOT.LNH_GEOGW) THEN
  CALL ABOR1(' GNH_CONV_NHVAR_GEOGW: should not be called if LNH_GEOGW=F!')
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
  ZOROGL(IST:IEND)=YROROG(IBL)%OROGL(1:IPROMA)*YRGSGEOM(IBL)%GM(1:IPROMA)
  ZOROGM(IST:IEND)=YROROG(IBL)%OROGM(1:IPROMA)*YRGSGEOM(IBL)%GM(1:IPROMA)
ENDDO

! GMV:
DO JLEV = 1,NFLEVG
  PU   (1:NGPTOT,JLEV)=PU   (1:NGPTOT,JLEV)*YRGSGEOM_NB%GM(1:NGPTOT)
  PV   (1:NGPTOT,JLEV)=PV   (1:NGPTOT,JLEV)*YRGSGEOM_NB%GM(1:NGPTOT)
  PTL  (1:NGPTOT,JLEV)=PTL  (1:NGPTOT,JLEV)*YRGSGEOM_NB%GM(1:NGPTOT)
  PTM  (1:NGPTOT,JLEV)=PTM  (1:NGPTOT,JLEV)*YRGSGEOM_NB%GM(1:NGPTOT)
ENDDO ! JLEV

! GFL:
DO JLEV = 1,NFLEVG
  IF (YQ%LSP) THEN
    PQM(1:NGPTOT,JLEV)=PQM(1:NGPTOT,JLEV)*YRGSGEOM_NB%GM(1:NGPTOT)
    PQL(1:NGPTOT,JLEV)=PQL(1:NGPTOT,JLEV)*YRGSGEOM_NB%GM(1:NGPTOT)
  ENDIF
ENDDO ! JLEV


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
    CALL GPHPRE(IPROMA,NFLEVG,1,IPROMA,YRVAB,ZPREH(1:IPROMA,:),PXYB=ZXYB(1:IPROMA,:,:),PRESF=ZPREF(1:IPROMA,:))

    !* 1.1.2 COMPUTE "RT", "pre-prehyd"; fill PSPD.

    ! Compute RT:
    CALL GPRCP(IPROMA,1,IPROMA,NFLEVG, &
     & PQ=PQ(IST:IEND,:),PQI=PI(IST:IEND,:),PQL=PL(IST:IEND,:), &
     & PQR=PR(IST:IEND,:),PQS=PS(IST:IEND,:),PQG=PG(IST:IEND,:), &
     & PR=ZR(1:IPROMA,:))
    CALL GPRT(LSPRT,IPROMA,1,IPROMA,NFLEVG,RD,RV, &
     & ZR(1:IPROMA,:),PT(IST:IEND,:),PTL(IST:IEND,:),PTM(IST:IEND,:), &
     & PQL(IST:IEND,:),PQM(IST:IEND,:), &
     & ZRT(1:IPROMA,:),ZRTL(1:IPROMA,:),ZRTM(1:IPROMA,:))
    ! Compute the hydrostatic part of Phi:
    ZPHIHYDH(1:IPROMA,NFLEVG)=YROROG(IBL)%OROG(1:IPROMA)
    CALL GPGEO(IPROMA,1,IPROMA,NFLEVG, &
     & ZPHIHYDH(1:IPROMA,:),ZPHIHYD(1:IPROMA,:),PT(IST:IEND,:),&
     & ZR(1:IPROMA,:),ZXYB(1:IPROMA,:,YYTXYB%M_LNPR),ZXYB(1:IPROMA,:,YYTXYB%M_ALPH))
    ! Compute "pre-prehyd":
    CALL GNHPRE(IPROMA,NFLEVG,1,IPROMA,PSPD(IST:IEND,:),ZPREF(1:IPROMA,:),&
     & ZNHPREF(1:IPROMA,:),ZNHPPI(1:IPROMA,:),ZRNHPPI(1:IPROMA,:),&
     & ZPDEP(1:IPROMA,:),PLNPR=ZXYB(1:IPROMA,:,YYTXYB%M_LNPR),PRT=ZRT(1:IPROMA,:),&
     & POROG=YROROG(IBL)%OROG,PHIHYD=ZPHIHYD(1:IPROMA,:))
    PSPD(IST:IEND,1:NFLEVG)=ZPDEP(1:IPROMA,1:NFLEVG)

    !* 1.1.3 COMPUTE "Gw"; fill PSVD.

    ! Remark: the code computes (-G dw) from Gw, but the question to apply
    !  the derivative to the pseudo NH departure of 'Gw' (cf. option
    !  LGWOPT1=T in CPG_GP) is also relevant here (currently not coded).
    ! Compute surface wind, then Gw_s:
    LLDER=.FALSE.
    CALL GPUVS(NFLEVG,IPROMA,1,IPROMA,LLDER, &
     & PU(IST:IEND,:),PV(IST:IEND,:),ZUS(1:IPROMA),ZVS(1:IPROMA))
    ZGWH(1:IPROMA,NFLEVG)= &
     & ZUS(1:IPROMA)*ZOROGL(IST:IEND)+ZVS(1:IPROMA)*ZOROGM(IST:IEND)
    ! Compute -G dw from Gw:
    IF (LVERTFE) THEN
      IF (NVDVAR == 5) THEN
        DO JLEV = 1,NFLEVG
          PSVD(IST:IEND,JLEV)=PSVD(IST:IEND,JLEV)+YRVAB%VBF(JLEV)*ZGWH(1:IPROMA,NFLEVG)
        ENDDO
      ENDIF
      ZIN(1:IPROMA,1:NFLEVG)=PSVD(IST:IEND,1:NFLEVG)
      ! Constant upper BC.
      ZIN(1:IPROMA,0)=ZIN(1:IPROMA,1)
      ! Lower BC: (Gw)_surf = Gw_s.
      ZIN(1:IPROMA,NFLEVG+1)=ZGWH(1:IPROMA,NFLEVG)
      IF (LVFE_DERIB) THEN
        CALL VERDER(IPROMA,1,IPROMA,NFLEVG+2,NFLEVG,YRVFE%RDERB,ZIN(1:IPROMA,0),ZOU(1:IPROMA,1))
      ELSE
        CALL VERDER(IPROMA,1,IPROMA,NFLEVG,NFLEVG,YRVFE%RDERI,ZIN(1:IPROMA,1),ZOU(1:IPROMA,1))
      ENDIF
      DO JLEV = 1,NFLEVG
        ZSVD(1:IPROMA,JLEV)=-ZOU(1:IPROMA,JLEV)/YRVETA%VFE_RDETAH(JLEV) 
      ENDDO
    ELSE
      CALL ABOR1('GNH_CONV_NHVAR_GEOGW: NVDVAR=5 or 6 is coded only for VFE!') 
    ENDIF
    PSVD(IST:IEND,1:NFLEVG)=ZSVD(1:IPROMA,1:NFLEVG)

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
    CALL GPHPRE(IPROMA,NFLEVG,1,IPROMA,YRVAB,ZPREH(1:IPROMA,:),PXYB=ZXYB(1:IPROMA,:,:),PRESF=ZPREF(1:IPROMA,:))

    !* 1.2.2 COMPUTE Phi FROM "pre-prehyd"; fill PSPD.

    IF ( LNH_GEOGW .AND. (NPDVAR==3 .OR. NPDVAR==4)) THEN
      ! Compute R:
      CALL GPRCP(IPROMA,1,IPROMA,NFLEVG, &
       & PQ=PQ(IST:IEND,:),PQI=PI(IST:IEND,:),PQL=PL(IST:IEND,:), &
       & PQR=PR(IST:IEND,:),PQS=PS(IST:IEND,:),PQG=PG(IST:IEND,:), &
       & PR=ZR(1:IPROMA,:))
      ! Compute prehyd/pre and R*(prehyd/pre):
      DO JLEV=1,NFLEVG
        ZRNHPPI(1:IPROMA,JLEV)= &
         & ZPREF(1:IPROMA,JLEV)/(PSPD(IST:IEND,JLEV)+ZPREF(1:IPROMA,JLEV))
        ZRRED(1:IPROMA,JLEV)=ZR(1:IPROMA,JLEV)*ZRNHPPI(1:IPROMA,JLEV)
      ENDDO
      ! Compute Phi at full levels, put it in PSPD:
      ZPHIH(1:IPROMA,NFLEVG)=YROROG(IBL)%OROG(1:IPROMA)
      CALL GPGEO(IPROMA,1,IPROMA,NFLEVG, &
       & ZPHIH(1:IPROMA,:),PSPD(IST:IEND,:),PT(IST:IEND,:),&
       & ZRRED(1:IPROMA,:),ZXYB(1:IPROMA,:,YYTXYB%M_LNPR),ZXYB(1:IPROMA,:,YYTXYB%M_ALPH))
      IF (NPDVAR == 3) THEN
        ! Substract B*Phi_s for NPDVAR=3:
        IF (LVERTFE) THEN
          DO JLEV=1,NFLEVG
            PSPD(IST:IEND,JLEV)=PSPD(IST:IEND,JLEV)-YRVAB%VBF(JLEV)*YROROG(IBL)%OROG(1:IPROMA)
          ENDDO
        ELSE
          CALL ABOR1('GNH_CONV_NHVAR_GEOGW: NPDVAR=3 is coded only for VFE!') 
        ENDIF
      ENDIF
    ENDIF

    !* 1.2.3 COMPUTE Gw FROM "-G dw"; fill PSVD.

    IF ( LNH_GEOGW .AND. (NVDVAR==5 .OR. NVDVAR==6)) THEN
      ! Compute surface wind:
      LLDER=.FALSE.
      CALL GPUVS(NFLEVG,IPROMA,1,IPROMA,LLDER, &
       & PU(IST:IEND,:),PV(IST:IEND,:),ZUS(1:IPROMA),ZVS(1:IPROMA))
      ! Compute Gw:
      LLGWF=.FALSE.
      LLGDWI=.TRUE.
      CALL GPGW(NFLEVG,IPROMA,1,IPROMA,LLGWF,LLGDWI, &
       & ZOROGL(IST:IEND),ZOROGM(IST:IEND), &
       & ZXYB(1:IPROMA,:,YYTXYB%M_LNPR),ZXYB(1:IPROMA,:,YYTXYB%M_ALPH),&
       & ZUS(1:IPROMA),ZVS(1:IPROMA), &
       & PT(IST:IEND,:),PSVD(IST:IEND,:),ZRNHPPI(1:IPROMA,:), &
       & ZGWH(1:IPROMA,:),ZGWF(1:IPROMA,:))
      IF (LVERTFE) THEN
        IF (NVDVAR==5) THEN
          DO JLEV=1,NFLEVG
            PSVD(IST:IEND,JLEV)=ZGWF(1:IPROMA,JLEV) &
             & -YRVAB%VBF(JLEV)*ZGWH(1:IPROMA,NFLEVG)
          ENDDO
        ELSEIF (NVDVAR==6) THEN
          PSVD(IST:IEND,1:NFLEVG)=ZGWF(1:IPROMA,1:NFLEVG)
        ENDIF
      ELSE
        CALL ABOR1('GNH_CONV_NHVAR_GEOGW: NVDVAR=5 or 6 is coded only for VFE!')
      ENDIF
    ENDIF

  ENDDO ! JIST

ENDIF  ! LDMODEL_TO_FILE

!------------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GNH_CONV_NHVAR_GEOGW',1,ZHOOK_HANDLE)

END SUBROUTINE GNH_CONV_NHVAR_GEOGW

