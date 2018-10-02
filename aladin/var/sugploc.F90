SUBROUTINE SUGPLOC(YDGEOMETRY,NMEMBERS)
  !
  !**** *SUGPLOC*
  !
  !     Purpose. Set up the localization
  !     --------
  !
  !     Interface. CALL SUGPLOC
  !     ----------
  !
  !   Explicit arguments : 
  !   --------------------   
  !      YDGEOMETRY : geometry type  
  ! 
  !   Author:
  !   -------
  !      Y. Michel, MF, June 2018
  !
  !     ------------------------------------------------------------------
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMLUN   , ONLY : NULOUT
  USE YOMCVA   , ONLY : CVA_DATA
  USE YOMENSCOV , ONLY : GP_LOC,LAPPLY_LOC_VERT,LAPPLY_LOC_HORZ,&
       & HORZ_LOC,VERT_LOC
  USE YOMCST   , ONLY : RATM,RPI
  USE YOMVERT, ONLY : VP00
  USE YOM_PLL_RECF, ONLY : MPI3D
  USE GEOMETRY_MOD , ONLY : GEOMETRY
  !     ------------------------------------------------------------------
  IMPLICIT NONE
  !     ------------------------------------------------------------------
  !* arguments
  TYPE(GEOMETRY),          INTENT(INOUT) :: YDGEOMETRY
  INTEGER(KIND=JPIM),          INTENT(IN) :: NMEMBERS
  !     ------------------------------------------------------------------
  !* variables
  INTEGER(KIND=JPIM) :: JLEV, NFLEVGP1
  REAL(KIND=JPRB) :: ZHOOK_HANDLE
  REAL(KIND=JPRB) :: ZLENH, ZLENV
  REAL(KIND=JPRB), ALLOCATABLE :: ZLOGP(:)
  !-----------------------------------------------------------------------
#include "calc_rf_alpha.intfb.h"
#include "esetup_pll_recf.intfb.h"
  !-----------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('SUGPLOC',0,ZHOOK_HANDLE)
  ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDSTA=>YDGEOMETRY%YRSTA)
  ASSOCIATE(NPROMA=>YDDIM%NPROMA,NGPBLKS=>YDDIM%NGPBLKS,&
       & NVA3D=>CVA_DATA%NVA3D,NVA2D=>CVA_DATA%NVA2D,&
       & NFLEVG=>YDDIMV%NFLEVG,YDVAB=>YDGEOMETRY%YRVAB,&
       & EDELX=>YDGEOMETRY%YREGEO%EDELX, EDELY=>YDGEOMETRY%YREGEO%EDELY, &
       & NDGLG=>YDDIM%NDGLG,NDLON=>YDDIM%NDLON,STPRE=>YDSTA%STPRE)
    !     ------------------------------------------------------------------
  WRITE(NULOUT,*) "====> SUGPLOC"
  !     ------------------------------------------------------------------
  !* Setup order and passes
  GP_LOC%NORDERH=3
  GP_LOC%NPASSESH=1
  GP_LOC%NORDERV=2
  GP_LOC%NPASSESV=1
  !     ------------------------------------------------------------------
  ! 1. Horizontal
  ! ----------------
  NFLEVGP1=NFLEVG+1

  !* Allocate
  ALLOCATE(GP_LOC%NORM(NFLEVGP1)) 
  ALLOCATE(GP_LOC%ALPHAH(GP_LOC%NORDERH,NFLEVGP1))
  ALLOCATE(GP_LOC%MATGH(GP_LOC%NORDERH,GP_LOC%NORDERH,NFLEVGP1))

  !* Convert to gridpoints, take into account sqrt formulation
  ZLENH=1000.0_JPRB*HORZ_LOC/SQRT(0.5_JPRB*(EDELX**2+EDELY**2))/SQRT(2.0_JPRB)
  WRITE(NULOUT,FMT=*) "SUGPLOC: ZLENH=",ZLENH

  !* Compute coefficients from lengthscale
  CALL CALC_RF_ALPHA(ZLENH/SQRT(REAL(GP_LOC%NPASSESH,JPRB)),GP_LOC%ALPHAH(:,1),GP_LOC%MATGH(:,:,1))
  WRITE(NULOUT,FMT=*) "SUGPLOC: ALPHAH=",GP_LOC%ALPHAH(:,1)
  DO JLEV=2,NFLEVGP1
     GP_LOC%ALPHAH(:,JLEV)=GP_LOC%ALPHAH(:,1)
     GP_LOC%MATGH(:,:,JLEV)=GP_LOC%MATGH(:,:,1)
  ENDDO

  !* Analytical normalization
  IF (LAPPLY_LOC_HORZ) THEN
     DO JLEV=1,NFLEVGP1
        GP_LOC%NORM(JLEV)=SQRT(4.0_JPRB*RPI*ZLENH*ZLENH)
     ENDDO
     WRITE(NULOUT,FMT=*) "SUGPLOC:  Analytical amplitude for horz. is ",1.0_JPRB/(4.0*RPI*ZLENH*ZLENH)
  ENDIF

  !* MPI structure
  CALL ESETUP_PLL_RECF(YDGEOMETRY,MPI3D,NFLEVGP1)

  !     ------------------------------------------------------------------
  ! 2. Vertical
  ! ----------------

  !* Allocate
  ALLOCATE(GP_LOC%ALPHAV(GP_LOC%NORDERV))
  ALLOCATE(GP_LOC%MATGV(GP_LOC%NORDERV,GP_LOC%NORDERV))
  ALLOCATE(GP_LOC%DEFV(NFLEVGP1))
  ALLOCATE(ZLOGP(NFLEVGP1))

  !* Convert to gridpoints, take into account global scaling and sqrt formulation
  ZLENV=VERT_LOC*NFLEVG/LOG(RATM)/SQRT(2.0_JPRB)
  WRITE(NULOUT,FMT=*) "SUGPLOC: ZLENV=",ZLENV

  !* Compute coefficients from lengthscale
  CALL CALC_RF_ALPHA(ZLENV/SQRT(REAL(GP_LOC%NPASSESV,JPRB)),GP_LOC%ALPHAV,GP_LOC%MATGV)
  WRITE(NULOUT,FMT=*) "SUGPLOC: ALPHAV=",GP_LOC%ALPHAV

  !* Analytical normalization
  IF (LAPPLY_LOC_VERT) THEN
     GP_LOC%NORM(:)=GP_LOC%NORM(:)*SQRT(2.0*SQRT(RPI)*ZLENV)
     WRITE(NULOUT,FMT=*) "SUGPLOC:  Analytical amplitude for vert. is ",1.0_JPRB/(2.0*SQRT(RPI)*ZLENV)
  ENDIF

  !* Specify deformation levels
  DO JLEV=1,NFLEVGP1-1
     ZLOGP(JLEV) = LOG(STPRE(JLEV))
  ENDDO
  ZLOGP(NFLEVGP1)=LOG(VP00)
  DO JLEV=1,NFLEVGP1
     GP_LOC%DEFV(JLEV)=(ZLOGP(JLEV)-ZLOGP(1))/(ZLOGP(NFLEVGP1)-ZLOGP(1))
  ENDDO
  WRITE(NULOUT,*) "SUGPLOC: DEFORMATION USES LOGP LEVELS"
  DO JLEV=1,NFLEVGP1
     WRITE(NULOUT,FMT=*) "JLEV ",JLEV," DEF ",GP_LOC%DEFV(JLEV)
  ENDDO

  WRITE(NULOUT,*) "SUGPLOC: Analytical normalization"
  DO JLEV=1,NFLEVGP1
     WRITE(NULOUT,FMT=*) "JLEV ",JLEV," NORM ",GP_LOC%NORM(JLEV)
  ENDDO

  WRITE(NULOUT,*) "SUGPLOC: horz.domain normalization"
  DO JLEV=1,NFLEVGP1
     GP_LOC%NORM(JLEV)=GP_LOC%NORM(JLEV)/SQRT(REAL(NDLON*NDGLG,JPRB))
  ENDDO

  WRITE(NULOUT,*) "<==== SUGPLOC"
  !     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGPLOC',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE SUGPLOC
