SUBROUTINE AER_SRC &
 &( KIDIA, KFDIA , KLON, KLEV, KTILES, KSTART, KSTEP , KIAER , KBINSS, KBINDD, &
 &  PALB  , PALUVP ,&
 &  PAPH  , PAP , PCI , PCLON , PSLON , PGEMU , PFRTI, &
 &  PLSM ,         PSNS, PT  , PTS   ,         PTSTEP, &
 &  PWIND, PWS1, &
 &  PCFLX, PCEN  &
 & )

!*** * AER_SRC* - SOURCE TERMS FOR TEST AEROSOLS

!**   INTERFACE.
!     ----------
!          *AER_SRC* IS CALLED FROM *CALLPAR*

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2004-04-27

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN    ,ONLY : NULOUT
!USE YOM_YGFL  ,ONLY : LAEROSFC

USE YOEPHY    ,ONLY : LVDFTRAC, LE4ALB
USE YOEAERSRC ,ONLY : NTYPAER ,RGEMUV ,RDGMUV , &
 & RCLONV, RSLONV, RDCLONV, RDSLONV, NDDUST  
USE YOEAERSNK ,ONLY : RMMD_DD

USE YOS_SOIL  ,ONLY : RWSAT, RWPWP

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KTILES
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP, KSTART
INTEGER(KIND=JPIM),INTENT(IN)    :: KIAER
INTEGER(KIND=JPIM),INTENT(IN)    :: KBINSS, KBINDD

REAL(KIND=JPRB)   ,INTENT(IN)    :: PALB(KLON), PALUVP(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV), PAPH(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCLON(KLON), PSLON(KLON), PGEMU(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRTI(KLON,KTILES) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCI(KLON), PLSM(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSNS(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTS(KLON)
!!!! REAL(KIND=JPRB)   ,INTENT(IN)    :: PTOTPR(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWIND(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWS1(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSTEP

!!!! REAL(KIND=JPRB)   ,INTENT(INOUT) :: PPRECS(KLON)

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCFLX(KLON,KIAER)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCEN(KLON,KLEV,KIAER)
!REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTENC(KLON,KLEV,KIAER)


!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM) :: JAER, JK, JL, ILON, INBAER, IHTST

!LOGICAL :: LLSSALT(KLON), LLDUST(KLON,2), LLTRPB(KLON), LLTRRA(KLON), LLDVOL(KLON)
LOGICAL ::  LLDUST(KLON,3), LLDVOL(KLON), LLPRINT

REAL(KIND=JPRB) :: ZSRCVO(KLON)
REAL(KIND=JPRB) :: ZHDD, ZHSS, ZHVO
REAL(KIND=JPRB) :: ZDETAH(KLON,KLEV), ZETA(KLON,KLEV), ZETAH(KLON,0:KLEV), ZTENAER(KLON,KLEV,KIAER)

!-- temporary: should become argument together with KBINSS=3 and LSCE dust source
REAL(KIND=JPRB) :: ZFLX_SDUST(KLON,10,3), ZFLX_SSALT(KLON,10)
REAL(KIND=JPRB) :: ZSCC1(KLON), ZDEP1(KLON), ZLTS(KLON)
REAL(KIND=JPRB) :: ZSCC2(KLON), ZDEP2(KLON)
REAL(KIND=JPRB) :: ZPRECS(KLON), ZTOTPR(KLON)
REAL(KIND=JPRB) :: ZFSWET , ZSWETN
REAL(KIND=JPRB) :: ZRWPWP , ZRWSAT , ZWND3
REAL(KIND=JPRB) :: ZEPSISS, ZEPSIDD, ZEPSIRA

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!INTERFACE
!#include "surf_inq.h"
!END INTERFACE

#include "aer_ssalt.intfb.h"
!#include "aer_sdust.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_SRC',0,ZHOOK_HANDLE)

! N.B.: In ECMWF model conventions, flux going upward from the surface 
! are negative
! All surface fluxes PCFLUX in g m2 (s-1)
!
! N.B.: Security parameters
ZEPSISS=1.E-09_JPRB
ZEPSIDD=1.E-09_JPRB
ZEPSIRA=1.E-06_JPRB
ZEPSISS=0.E+00_JPRB
ZEPSIDD=0.E+00_JPRB
ZEPSIRA=0.E+00_JPRB

LLPRINT=.FALSE.
IF (KSTEP == KSTART + 5) LLPRINT=.TRUE.
!-----------------------------------------------------------------------

!*       0.5   CONSTANTS AND ACCESS TO DATA
!              ----------------------------

!CALL SURF_INQ(RWPWP=ZRWPWP)
!CALL SURF_INQ(RWSAT=ZRWSAT)
ZRWPWP=RWPWP
ZRWSAT=RWSAT

IHTST=20

DO JAER=1,KIAER
  DO JL=KIDIA,KFDIA
    PCFLX(JL,JAER)=0._JPRB
  ENDDO
ENDDO
DO JAER=1,KIAER
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZTENAER(JL,JK,JAER)=0._JPRB
    ENDDO
  ENDDO
ENDDO
ZETAH(:,0)=0._JPRB
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZETA(JL,JK) =PAP(JL,JK) /PAPH(JL,KLEV)
    ZETAH(JL,JK)=PAPH(JL,JK)/PAPH(JL,KLEV)
  ENDDO
ENDDO

INBAER=0

!-----------------------------------------------------------------------

!*       1.0   SEA SALT
!              --------

!- Simplistic lifting from surface based on 10-m wind and land-sea mask
ZHSS=MAX(1.0_JPRB,8434._JPRB/1000._JPRB)

IF (NTYPAER(1) /= 0) THEN

!- original LMDZ sea salt emission fluxes are in 10-size bins
! 0.03 - 0.06 - 0.13 - 0.25 - 0.50 - 1.0 - 2.0 - 5.0 - 10.- 15. - 20.

!- ECMWF sea salt fluxes are in 3-size bins
! 0.03 - 0.50 - 5.0 - 20.

! ZFLX_SSALT is positive in kg m-2 s-1 out of AER_SSALT
! N.B. ECMWF conventions have upward fluxes negative
!      PCFLX in kg m-2 s-1

  ZFLX_SSALT(:,:)=0.0_JPRB

  CALL AER_SSALT (KIDIA, KFDIA, KLON, KBINSS, &
    & PCI, PLSM, PWIND, ZFLX_SSALT &
    &)

  DO JAER=1,KBINSS
    INBAER=INBAER+1
    DO JL=KIDIA,KFDIA
      ZFLX_SSALT(JL,JAER)=MAX(ZFLX_SSALT(JL,JAER), ZEPSISS)
      PCFLX(JL,INBAER)=-ZFLX_SSALT(JL,JAER)*1.E+00_JPRB
    ENDDO
    IF (LLPRINT) THEN
      WRITE(UNIT=NULOUT,FMT='(1x,''SS'',I1,E10.3,(20E10.3))') INBAER,(PCFLX(JL,INBAER),JL=KIDIA,KFDIA,10)
    ENDIF

!-- if no vertical diffusion, distribute the flux in layers with scale height
!-- between half-levels IHTST-1 and KLEV
    IF (.NOT.LVDFTRAC) THEN
      DO JK=IHTST,KLEV
        DO JL=KIDIA,KFDIA
          ZDETAH(JL,JK) = ZETAH(JL,JK)**ZHSS - ZETAH(JL,JK-1)**ZHSS
          PCEN(JL,JK,INBAER) = ZFLX_SSALT(JL,JAER)*ZDETAH(JL,JK)
        ENDDO
      ENDDO
    ENDIF
  ENDDO
ENDIF

!-----------------------------------------------------------------------

!*       2.0   DESERT DUST
!              -----------

!- Simplistic lifting from surface based on 10-m wind and surface albedo
ZHDD=MAX(1.0_JPRB,8434._JPRB/1000._JPRB)

IF (NTYPAER(2) /= 0) THEN

!- original LMDZ dust emission fluxes are in 2-size bins

!- ECMWF dust emission fluxes are in 3-size bins
! 0.03 - 0.55 - 0.90 - 20.
! 
! ZFLX_SDUST is positive in kg m-2 s-1
! N.B. ECMWF conventions have upward fluxes negative
! input parameters from climatology are:
!  -- soil clay content	       (%)
!     dust emission potential  (kg s2 m-5)
!     lifting thereshold speed (m s-1)
!     
  ZSCC1(:)=0._JPRB
  ZDEP1(:)=0._JPRB
  ZSCC2(:)=0._JPRB
  ZDEP2(:)=0._JPRB
  ZLTS(:)=999._JPRB 
  ZPRECS(:)=0._JPRB
  ZTOTPR(:)=0._JPRB 

  DO JL=KIDIA,KFDIA
    IF (PLSM(JL) >= 0.95_JPRB) THEN
      ZSCC2(JL)=20._JPRB
      ZDEP2(JL)=2.E-11_JPRB
      ZLTS(JL)=5._JPRB
    ENDIF
  ENDDO  

!  CALL AER_SDUST (KIDIA, KFDIA, KLON, KLEV, KBINDD, &
!!    &  ZSCC, ZDEP, ZLTS, PLSM, PPRECS, PT, PTOTPR, PTS, PTSTEP, PWIND, &
!    &  ZSCC2, ZDEP2, ZLTS2, PLSM, ZPRECS, PT, ZTOTPR, PTS, PTSTEP, PWIND, &
!    &  ZFLX_SDUST2 &
!    & )

  DO JAER=1,KBINDD
    INBAER=INBAER+1

!-- PRELIMINARY FOR TESTING

!-- surface source of dust is assumed if fraction of bare soil is > 0.1 and/or UVis albedo > 0.11
!                                        10m wind > threshold = f(soil wetness, particle radius)
!                                        no snow, and below the wilting point (0.171)
    DO JL=KIDIA,KFDIA

!-- for preliminary testing, use a formula of threshold wind velocity modified from Ginoux et al., 2001
!   based on 1st layer soil wetness and bin particle radius
!
      ZSWETN = MIN(1._JPRB, MAX(0.001_JPRB, (PWS1(JL)-ZRWPWP)/(ZRWSAT-ZRWPWP) ) )
      ZFSWET = 1.2_JPRB+0.2_JPRB*LOG10(ZSWETN)
      ZLTS(JL) = 1.5_JPRB * ZFSWET * (RMMD_DD(JAER)/0.15_JPRB)**0.25_JPRB 

!- first, test on land, surface 10-m wind, absence of snow, and dry soil

      LLDUST(JL,:)=.FALSE.
      ZFLX_SDUST(JL,JAER,:)=0._JPRB
      IF (PLSM(JL) >= 0.95_JPRB .AND. PWIND(JL) >= ZLTS(JL) .AND. &
        & PSNS(JL) == 0.0_JPRB .AND. PWS1(JL) <= ZRWPWP ) THEN
     
!- UVis alb: UV-Vis 0.3-0.7 microns surface albedo
!- FrBS    : fraction of bare soil

!- first approach: area and flux based on UVis_alb
!- third approach: area based on UVis_alb and FrBS, but flux based on FrBS

        ZWND3 = MAX(0._JPRB, (PWIND(JL)-ZLTS(JL))*PWIND(JL)*PWIND(JL) )
        IF (LE4ALB) THEN
          IF (PALUVP(JL) >= 0.11_JPRB) THEN 
            LLDUST(JL,1)=.TRUE.
            ZFLX_SDUST(JL,JAER,1)= ZDEP2(JL) * PALUVP(JL) * ZWND3 
          ENDIF
          IF (PALUVP(JL) >= 0.11_JPRB .OR. PFRTI(JL,8) >= 0.10_JPRB) THEN 
            LLDUST(JL,3)=.TRUE.
            ZFLX_SDUST(JL,JAER,3)= ZDEP2(JL) * PFRTI(JL,8) * ZWND3 
          ENDIF
        ENDIF

!- second approach: area and flux based on fraction of bare soil 

        IF (PFRTI(JL,8) >= 0.10_JPRB) THEN
          LLDUST(JL,2)=.TRUE.
          ZFLX_SDUST(JL,JAER,2)= ZDEP2(JL) * PFRTI(JL,8) * ZWND3
        ENDIF

!        IF (LLPRINT .AND. (PALUVP(JL) >= 0.11_JPRB .OR. PFRTI(JL,8) >= 0.10)) THEN
!          PRINT 9001, JAER,JL,PLSM(JL),PALUVP(JL),PFRTI(JL,8),ZDEP2(JL),PWIND(JL),ZLTS(JL),ZWND3,PWS1(JL),ZRWPWP &
!           &                 ,(ZFLX_SDUST(JL,JAER,JS),JS=1,3), ZSCC1(JL),ZDEP1(JL)
9001      FORMAT(1x,'SRC', 2I4, 3F7.4, 11E11.4)
!        ENDIF

      ENDIF
    ENDDO

!      PCFLX in kg m-2 s-1

    DO JL=KIDIA,KFDIA
      IF (LLDUST(JL,NDDUST)) THEN
        ZFLX_SDUST(JL,JAER,NDDUST)=MAX(ZFLX_SDUST(JL,JAER,NDDUST), ZEPSIDD)
      ENDIF
      PCFLX(JL,INBAER)=-ZFLX_SDUST(JL,JAER,NDDUST) * 1.E+00_JPRB
    ENDDO


!-- if no vertical diffusion, distribute the flux in layers with scale height
!-- between half-levels IHTST-1 and KLEV
    IF (.NOT.LVDFTRAC) THEN
      DO JK=IHTST,KLEV
        DO JL=KIDIA,KFDIA
          ZDETAH(JL,JK) = ZETAH(JL,JK)**ZHDD - ZETAH(JL,JK-1)**ZHDD
          PCEN(JL,JK,INBAER) = PCFLX(JL,INBAER)*ZDETAH(JL,JK)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

ENDIF

!-----------------------------------------------------------------------

!*       3.0   ORGANIC MATTER (ORGANIC CARBON, POM)
!              ------------------------------------

!-----------------------------------------------------------------------

!*       4.0   BLACK CARBON
!              ------------

!-----------------------------------------------------------------------

!*       5.0   SULFATE
!              -------

!-----------------------------------------------------------------------

!*       6.0   FLY ASH
!              -------

!-----------------------------------------------------------------------

!*       7.0   PSEUDO-STRATOSPHERIC AEROSOLS
!              -----------------------------

!-- preliminary configuration: climatological aerosols are used as initial 
!   conditions then advected by the model

IF (NTYPAER(7) /= 0) THEN
! surface flux is set to zero as concentrations are already there
  INBAER=INBAER+1
  DO JL=KIDIA,KFDIA
    PCFLX(JL,INBAER)=0._JPRB
  ENDDO
ENDIF

!-----------------------------------------------------------------------

!*       8.0   STRATOSPHERIC VOLCANIC AEROSOLS
!              -------------------------------

!-- preliminary configuration: climatological aerosols are used as initial 
!   conditions then advected by the model

IF (NTYPAER(8) /= 0) THEN
! surface flux is set to zero as concentrations are already there
  INBAER=INBAER+1
  DO JL=KIDIA,KFDIA
    PCFLX(JL,INBAER)=0._JPRB
  ENDDO
ENDIF

!-----------------------------------------------------------------------

!*       9.0   VOLCANIC AEROSOLS
!              -----------------

!- Simplistic lifting from surface based on 10-m wind and surface albedo
ZHVO=MAX(1.0_JPRB,8434._JPRB/1000._JPRB)

IF (NTYPAER(9) /= 0) THEN
  INBAER=INBAER+1

!-- aerosols injected in above tropopause above volcano
  DO JL=KIDIA,KFDIA     
    LLDVOL(JL)=.FALSE.
    ZSRCVO(JL)=0._JPRB
    IF (RGEMUV < PGEMU(JL) .AND. RGEMUV+RDGMUV >= PGEMU(JL) ) THEN
      IF (RSLONV > PSLON(JL) .AND. RSLONV <= PSLON(JL)+RDSLONV .AND. &
       &  RCLONV > PCLON(JL) .AND. RCLONV <= PCLON(JL)+RDCLONV) THEN
        LLDVOL(JL)=.TRUE.
        ZSRCVO(JL)=1._JPRB
        ILON=JL
! N.B.: not a surface flux
!        PCFLX(JL,INBAER)=ZSRCVO(JL)
      ENDIF
    ENDIF
  ENDDO

!-- define tropopause level (approximately: to be revised)
  JL=ILON
  DO JK=KLEV,1,-1
    IF (PAP(JL,JK) > 5000._JPRB ) THEN
      IF (PT(JL,JK) < PT(JL,JK+1) ) THEN          
        PCEN(JL,JK,INBAER) = ZSRCVO(JL)
      ENDIF
    ENDIF
  ENDDO
ENDIF

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_SRC',1,ZHOOK_HANDLE)
END SUBROUTINE AER_SRC

