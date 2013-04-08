SUBROUTINE RELAXGP(CDCONF)

!**** *RELAXGP * - Perform relaxation in grib point space

!     Purpose.  
!     --------

!**   Interface.  CALL RELAXGP(CDCONF)
!     ---------- 

!     Explicit arguments : CDCONF - configuration of work
!     --------------------
!        Called by STEPO/STEPOTL.

!     Externals.
!     ----------
!     INV_TRANS

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Linus Magnusson  *ECMWF*
!        The subroutine was splitted from TRANSINH

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPSP     ,&
  & SPT  
USE YOMDIM   , ONLY : NPROMA   ,NGPBLKS, &
  & NSPEC2 
USE YOMDIMV  , ONLY : NFLSUR, NFLEVG
USE YOMGMV   , ONLY : GMV,GMVS, &
  & YT0            
USE YOMGFL   , ONLY : GFL
USE YOM_YGFL , ONLY : YQ, YI, YL, YA
USE YOMCT3   , ONLY : NSTEP
USE YOMRLX   , ONLY : LRLXG   ,NFRLXG   ,&
  & LRLXVO   ,LRLXDI   ,LRLXTE ,LRLXQ   ,LRLXLP  ,&
  & LRLXQL   ,LRLXQI   ,LRLXQC ,&
  & XRLXVO   ,XRLXTE   ,XRLXQ  ,XRLXLP  ,&
  & ALATRLX1 ,ALATRLX2 ,ALONRLX1 ,ALONRLX2 ,&
  & NRLXLMIN ,NRLXLMAX ,AXRLX ,AYRLX, AZRLX
USE YOMSRLX  , ONLY : TRLXVO   ,TRLXDI   ,TRLXTE ,TRLXQ   ,TRLXLP   ,&
  & XPRLXG,TRLXQI,TRLXQL,TRLXQC
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NBSETLEV   ,NBSETSP
USE YOMGC    , ONLY : YRGSGEOM_NB
USE YOMGEM   , ONLY : NGPTOT
USE YOMCST   , ONLY : RPI

!     ------------------------------------------------------------------

IMPLICIT NONE

!  CDCONF(2:2) Definition for INVERSE LEGENDRE TRANSFORM 

!                      Spectral data 
!                  SPA3    SPA5    SPA7
!                 ------------------------
!   Derivatives  |Yes No |Yes No |Yes No | 
! ----------------------------------------
!                |       |       |       |
!    F       T0  | A  G  | B  H  | C  I  |
!    o D         |       |       |       |
!    u a         |-----------------------|
!    r t         |       |       |       |
!    i a     T5  | D  J  | E  K  | F  L  |
!    e           |       |       |       |
!    r           |-----------------------|

!     ------------------------------------------------------------------

CHARACTER(LEN=9)  ,INTENT(IN)    :: CDCONF

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JSTEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

REAL(KIND=JPRB) :: ZPRLXVO(NFLSUR,NSPEC2), ZPRLXDI(NFLSUR,NSPEC2) ,&
  & ZPRLXTE(NFLSUR,NSPEC2,1), ZPRLXLP(1,NSPEC2)
REAL(KIND=JPRB) :: ZUSRLX

REAL(KIND=JPRB) :: ZGPRLXUV(NPROMA,NFLEVG,4,NGPBLKS)
REAL(KIND=JPRB) :: ZGPRLXTE(NPROMA,NFLEVG,1,NGPBLKS)
REAL(KIND=JPRB) :: ZGPRLXLP(NPROMA,1,NGPBLKS)
REAL(KIND=JPRB) :: ZMASK
REAL(KIND=JPRB) :: ZALPHA
REAL(KIND=JPRB) :: ZPRLXQ,ZPRLXTV
REAL(KIND=JPRB) :: ZAX, ZAY, ZAZ
REAL(KIND=JPRB) :: ZFLON1,ZFLON2,ZFLAT1,ZFLAT2
REAL(KIND=JPRB) :: ZDELTA_MIN,ZDELTA_MAX,ZFAC1,ZFAC2
REAL(KIND=JPRB) :: ZRR
LOGICAL :: LLSCDERS,LLVORGP,LLDIVGP,LLUVDER
INTEGER(KIND=JPIM) :: IVSETSC(1)
INTEGER(KIND=JPIM) :: JKGLO, ICEND, IBL, IOFF, JLEV, JROF

!     ------------------------------------------------------------------

INTERFACE
#include "inv_trans.h"
END INTERFACE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RELAXGP',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------


ZRR=1.61_JPRB


! Relaxation
IF (LRLXG .AND. NSTEP > 1) THEN
  WRITE(NULOUT,*)' Relaxation in relaxgp at step ',NSTEP,XPRLXG(1),XPRLXG(2)

  ! Time interpolation for spectral field before transform
  ZPRLXVO(:,:)=0.0_JPRB
  ZPRLXDI(:,:)=0.0_JPRB
  ZPRLXTE(:,:,:)=0.0_JPRB
  ZPRLXLP(:,:)=0.0_JPRB

  ! reference temperature
  IF (LRLXTE) THEN
    DO JSTEP = 1, NFRLXG
      ZPRLXTE(:,:,1)=ZPRLXTE(:,:,1)+TRLXTE(:,:,JSTEP)*XPRLXG(JSTEP)
    ENDDO
  ELSE
    ZPRLXTE(:,:,1)=SPT(:,:)
  ENDIF
  ! reference vorticity
  IF (LRLXVO) THEN
    DO JSTEP = 1, NFRLXG
      ZPRLXVO(:,:)=ZPRLXVO(:,:)+TRLXVO(:,:,JSTEP)*XPRLXG(JSTEP)
    ENDDO
  ELSE
    ZPRLXVO(:,:)=SPVOR(:,:)
  ENDIF
  ! reference divergence
  IF (LRLXDI) THEN
    DO JSTEP = 1, NFRLXG
      ZPRLXDI(:,:)=ZPRLXDI(:,:)+TRLXDI(:,:,JSTEP)*XPRLXG(JSTEP)
    ENDDO
  ELSE
    ZPRLXDI(:,:)=SPDIV(:,:)
  ENDIF
  ! reference surface pressure
  IF (LRLXLP) THEN
    DO JSTEP = 1, NFRLXG
      ZPRLXLP(1,:)=ZPRLXLP(1,:)+TRLXLP(:,JSTEP)*XPRLXG(JSTEP)
    ENDDO
  ELSE
    ZPRLXLP(1,:)=SPSP(:)
  ENDIF

  LLSCDERS=.FALSE.
  LLVORGP=.FALSE.
  LLDIVGP=.FALSE.
  LLUVDER=.TRUE.
  IVSETSC(1) = NBSETSP

  CALL INV_TRANS(PSPVOR=ZPRLXVO,PSPDIV=ZPRLXDI,PSPSC2=ZPRLXLP,&
    & PSPSC3A=ZPRLXTE,&
    & LDSCDERS=LLSCDERS,LDVORGP=LLVORGP,LDDIVGP=LLDIVGP,LDUVDER=LLUVDER,&
    & KPROMA=NPROMA,KVSETUV=NBSETLEV,KVSETSC2=IVSETSC(1:1),&
    & KVSETSC3A=NBSETLEV,&
    & PGPUV=ZGPRLXUV,PGP2=ZGPRLXLP,PGP3A=ZGPRLXTE)

  ! actual relaxation in grid point space
  DO JKGLO=1,NGPTOT,NPROMA
    ICEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    IOFF=JKGLO

    ! smoothing parameters
    ZAX=AXRLX*180._JPRB/RPI
    ZAY=AYRLX*180._JPRB/RPI
    ZAZ=AZRLX

    ! upper air variables first
    DO JLEV=1,NFLEVG
      DO JROF=1,ICEND
        !Construct the mask
        ! longitudes
        IF (ALONRLX1*180._JPRB/RPI <=0.1 .AND. &
          & ALONRLX2*180._JPRB/RPI >= 359.9) THEN
 
         ZFLON1=1._JPRB
         ZFLON2=1._JPRB
       ELSE
         ZFLON1=1.0_JPRB/(1.0_JPRB+EXP(ZAX*(YRGSGEOM_NB%GELAM(IOFF+JROF-1)-ALONRLX1)))
         ZFLON2=1.0_JPRB-1.0_JPRB/(1.0_JPRB+EXP(ZAX*(YRGSGEOM_NB%GELAM(IOFF+JROF-1)-ALONRLX2)))
       ENDIF
       ! latitudes
       IF (ALATRLX1*180._JPRB/RPI >= 89.9) THEN
         ! here we go all the way to the north pole
         ZFLAT1=1._JPRB
       ELSE
         ZFLAT1=1.0_JPRB-1.0_JPRB/(1.0_JPRB+EXP(ZAY*(YRGSGEOM_NB%GELAT(IOFF+JROF-1)-ALATRLX1)))
       ENDIF
       IF (ALATRLX2*180._JPRB/RPI <= -89.9) THEN
         ! here we go all the way to the south pole
         ZFLAT2=1._JPRB
       ELSE
         ZFLAT2=1.0_JPRB/(1.0_JPRB+EXP(ZAY*(YRGSGEOM_NB%GELAT(IOFF+JROF-1)-ALATRLX2)))
       ENDIF
       ! contruct final mask
       IF(ALONRLX1 < ALONRLX2) THEN
         ZMASK=ZFLON1*ZFLON2*ZFLAT1*ZFLAT2
       ELSE
         ZMASK=(ZFLON1+ZFLON2)*ZFLAT1*ZFLAT2
       ENDIF

       ! the relaxation coefficient is changed by the mask
       ZDELTA_MIN=float(JLEV-NRLXLMIN)
       ZDELTA_MAX=float(NRLXLMAX-JLEV)
       IF (NRLXLMIN > 1.AND.NRLXLMAX < NFLEVG) THEN
         ZFAC1=1.0/(1.0+EXP(-1.0*ZAZ*ZDELTA_MIN))
         ZFAC2=1.0/(1.0+EXP(-1.0*ZAZ*ZDELTA_MAX))
       ELSEIF (NRLXLMIN == 1.AND.NRLXLMAX < NFLEVG) THEN
         ZFAC1=1.0
         ZFAC2=1.0/(1.0+EXP(-1.0*ZAZ*ZDELTA_MAX))
       ELSEIF (NRLXLMIN > 1.AND.NRLXLMAX == NFLEVG) THEN
         ZFAC1=1.0/(1.0+EXP(-1.0*ZAZ*ZDELTA_MIN))
         ZFAC2=1.0
       ELSE
         ZFAC1=1.0
         ZFAC2=1.0
       ENDIF

       !temperature relaxation
       ZALPHA=XRLXTE*ZMASK*ZFAC1*ZFAC2
       ZUSRLX=1.0_JPRB/(1.0_JPRB+ZALPHA)
       IF (LRLXTE) THEN
         !ZPRLXQ=0.0_JPRB
         !DO JSTEP = 1, NFRLXG
         !  ZPRLXQ=ZPRLXQ+TRLXQ(JROF,JLEV,JSTEP,IBL)*XPRLXG(JSTEP)
         !ENDDO
         !ZPRLXTV=ZGZPRLXTE(JROF,JLEV,1,IBL)*(1_JPRB+(ZRR-1)*ZPRLXQ)
         ZPRLXTV=ZGPRLXTE(JROF,JLEV,1,IBL)*(1_JPRB+(ZRR-1)*GFL(JROF,JLEV,YQ%MP,IBL))
         GMV(JROF,JLEV,YT0%MT,IBL)=(GMV(JROF,JLEV,YT0%MT,IBL) + &
           & ZALPHA*ZPRLXTV)*ZUSRLX
       ENDIF
       
       !  u,v relaxation
       ZALPHA=XRLXVO*ZMASK*ZFAC1*ZFAC2
       ZUSRLX=1.0_JPRB/(1.0_JPRB+ZALPHA)
       
       IF (LRLXVO .OR. LRLXDI) THEN
         GMV(JROF,JLEV,YT0%MU,IBL)=(GMV(JROF,JLEV,YT0%MU,IBL) + &
           & ZALPHA*ZGPRLXUV(JROF,JLEV,1,IBL))*ZUSRLX
         GMV(JROF,JLEV,YT0%MV,IBL)=(GMV(JROF,JLEV,YT0%MV,IBL) + &
           & ZALPHA*ZGPRLXUV(JROF,JLEV,2,IBL))*ZUSRLX
       ENDIF

       ! Humidity related fields - all using the same time scale
       ZALPHA=XRLXQ*ZMASK*ZFAC1*ZFAC2
       ZUSRLX=1.0_JPRB/(1.0_JPRB+ZALPHA)
       !Specific humidity
       IF (LRLXQ) THEN
         ZPRLXQ=0.0_JPRB
         DO JSTEP = 1, NFRLXG
           ZPRLXQ=ZPRLXQ+TRLXQ(JROF,JLEV,JSTEP,IBL)*XPRLXG(JSTEP)
         ENDDO
         GFL(JROF,JLEV,YQ%MP,IBL)=(GFL(JROF,JLEV,YQ%MP,IBL) + &
            & ZALPHA*ZPRLXQ)*ZUSRLX
       ENDIF
       !Specific cloud liquid water content
       IF (LRLXQL) THEN
         ZPRLXQ=0.0_JPRB
         DO JSTEP = 1, NFRLXG
           ZPRLXQ=ZPRLXQ+TRLXQL(JROF,JLEV,JSTEP,IBL)*XPRLXG(JSTEP)
         ENDDO
         GFL(JROF,JLEV,YL%MP,IBL)=(GFL(JROF,JLEV,YL%MP,IBL) + &
           & ZALPHA*ZPRLXQ)*ZUSRLX
       ENDIF
       !Specific cloud ice water content
       IF (LRLXQI) THEN
         ZPRLXQ=0.0_JPRB
         DO JSTEP = 1, NFRLXG
           ZPRLXQ=ZPRLXQ+TRLXQI(JROF,JLEV,JSTEP,IBL)*XPRLXG(JSTEP)
         ENDDO
         GFL(JROF,JLEV,YI%MP,IBL)=(GFL(JROF,JLEV,YI%MP,IBL) + &
           & ZALPHA*ZPRLXQ)*ZUSRLX
       ENDIF
       !Cloud cover
       IF (LRLXQC) THEN
         ZPRLXQ=0.0_JPRB
         DO JSTEP = 1, NFRLXG
           ZPRLXQ=ZPRLXQ+TRLXQC(JROF,JLEV,JSTEP,IBL)*XPRLXG(JSTEP)
         ENDDO
         GFL(JROF,JLEV,YA%MP,IBL)=(GFL(JROF,JLEV,YA%MP,IBL) + &
           & ZALPHA*ZPRLXQ)*ZUSRLX
       ENDIF
     ENDDO
   ENDDO

   ! now surface fields (LNSP)

   DO JROF=1,ICEND

     ! Construct the mask
     ! longitudes
     IF (ALONRLX1*180._JPRB/RPI <=0.1 .AND. &
       & ALONRLX2*180._JPRB/RPI >= 359.9) THEN
       ZFLON1=1._JPRB
       ZFLON2=1._JPRB
     ELSE
       ZFLON1=1.0_JPRB/(1.0_JPRB+EXP(ZAX*(YRGSGEOM_NB%GELAM(IOFF+JROF-1)-ALONRLX1)))
       ZFLON2=1.0_JPRB-1.0_JPRB/(1.0_JPRB+EXP(ZAX*(YRGSGEOM_NB%GELAM(IOFF+JROF-1)-ALONRLX2)))
     ENDIF

     ! latitudes
     IF (ALATRLX1*180._JPRB/RPI >= 89.9) THEN
       ! here we go all the way to the north pole
       ZFLAT1=1._JPRB
     ELSE
       ZFLAT1=1.0_JPRB-1.0_JPRB/(1.0_JPRB+EXP(ZAY*(YRGSGEOM_NB%GELAT(IOFF+JROF-1)-ALATRLX1)))
     ENDIF
     IF (ALATRLX2*180._JPRB/RPI <= -89.9) THEN
       ! here we go all the way to the south pole
       ZFLAT2=1._JPRB
     ELSE
       ZFLAT2=1.0_JPRB/(1.0_JPRB+EXP(ZAY*(YRGSGEOM_NB%GELAT(IOFF+JROF-1)-ALATRLX2)))
     ENDIF
     ! contruct final mask
     IF(ALONRLX1 < ALONRLX2) THEN
       ZMASK=ZFLON1*ZFLON2*ZFLAT1*ZFLAT2
     ELSE
       ZMASK=(ZFLON1+ZFLON2)*ZFLAT1*ZFLAT2
     ENDIF

     ZALPHA=XRLXLP*ZMASK
     ZUSRLX=1.0_JPRB/(1.0_JPRB+ZALPHA)
     IF (LRLXLP) THEN
       GMVS(JROF,YT0%MSP,IBL)=(GMVS(JROF,YT0%MSP,IBL) + &
         & ZALPHA*ZGPRLXLP(JROF,1,IBL))*ZUSRLX
     ENDIF
   ENDDO
 ENDDO
ENDIF
WRITE(NULOUT,*) 'Relaxation finished'


!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RELAXGP',1,ZHOOK_HANDLE)
END SUBROUTINE RELAXGP
