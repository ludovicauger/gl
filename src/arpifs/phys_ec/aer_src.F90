SUBROUTINE AER_SRC &
 &( KIDIA, KFDIA, KLON , KTDIA, KLEV, KTILES, KSTART, KSTEP , KSW , &
 &  KTRAC, KAERO, KBINSS, KBINDD, &
 &  PALB , PALUVP, PALBP , &
 &  PAERDEP, PAERLTS, PAERSCC , &
 &  PBCBF, PBCFF, PBCGF ,POMBF, POMFF , POMGF , PSO2L , PSO2H , PSOGF, PVOLC, PVOLE, PSOA, &
 &  PAPH , PAP  , PCI  , PDZ  , PGELAM, PGEMU , PFRTI , &
 &  PLSM , PQ   , PSNS , PT   , PTS   , PTSTEP, &
 &  PWIND, PWS1 , &
 &  PCFLX, PCEN , PTENC &
 & )

!*** * AER_SRC* - SOURCE TERMS FOR TEST AEROSOLS

!**   INTERFACE.
!     ----------
!          *AER_SRC* IS CALLED FROM *AER_PHY2*

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2004-04-27

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN    ,ONLY : NULOUT, NULERR
USE YOM_YGFL  ,ONLY : NAERO, NACTAERO, LAERODIU

USE YOMCST    ,ONLY : RPI, RDAY
USE YOMRIP    ,ONLY : RHGMT

USE YOEPHY    ,ONLY : LVDFTRAC, LE4ALB
USE YOEAERATM ,ONLY : LAERCLIST
USE YOEAERSRC ,ONLY : NTYPAER , &
 & NDDUST, &
 & RBCPHIL, RBCPHOB, ROMPHIL, ROMPHOB  
USE YOEAERSNK ,ONLY : RMMD_DD

USE YOS_SOIL  ,ONLY : RWSAT, RWPWP
USE YOEDBUG   ,ONLY : KSTPDBG, NSTPDBG

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON, KIDIA, KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV, KTDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KTILES
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP, KSTART
INTEGER(KIND=JPIM),INTENT(IN)    :: KSW
INTEGER(KIND=JPIM),INTENT(IN)    :: KTRAC
INTEGER(KIND=JPIM),INTENT(IN)    :: KBINSS, KBINDD
INTEGER(KIND=JPIM),INTENT(IN)    :: KAERO(NAERO)

REAL(KIND=JPRB)   ,INTENT(IN)    :: PALB(KLON), PALUVP(KLON), PALBP(KLON,KSW) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAERDEP(KLON), PAERLTS(KLON), PAERSCC(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PBCBF(KLON), PBCFF(KLON), PBCGF(KLON), POMBF(KLON), POMFF(KLON), POMGF(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSO2L(KLON), PSO2H(KLON), PSOGF(KLON), PVOLC(KLON), PVOLE(KLON), PSOA(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAP(KLON,KLEV), PAPH(KLON,0:KLEV), PDZ(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(KLON), PGEMU(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFRTI(KLON,KTILES) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCI(KLON), PLSM(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ(KLON,KLEV), PSNS(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTS(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWIND(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWS1(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSTEP

REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCFLX(KLON,KTRAC)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCEN(KLON,KLEV,KTRAC)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENC(KLON,KLEV,KTRAC)


!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM) :: JAER, JK, JL, JS 
INTEGER(KIND=JPIM) :: IFLAG, INBAER, IHTST, ITEST, IWAVL

LOGICAL ::  LLDUST(KLON,5), LLPRINT

REAL(KIND=JPRB) :: ZFAERO(KLON,NACTAERO)     , ZAEROCLIS(KLON,KLEV,2) 
REAL(KIND=JPRB) :: ZAEROK(KLON,KLEV,NACTAERO), ZTAEROK(KLON,KLEV,NACTAERO)

REAL(KIND=JPRB) :: ZGLAT(KLON), ZGLON(KLON)
REAL(KIND=JPRB) :: ZHDD, ZHSS, ZHVO
REAL(KIND=JPRB) :: ZDETAH(KLON,KLEV), ZETA(KLON,KLEV) , ZETAH(KLON,0:KLEV)
REAL(KIND=JPRB) :: ZQSAT(KLON,KLEV) , ZRHCL(KLON,KLEV), ZTH(KLON,0:KLEV)

!-- temporary: should become argument together with KBINSS=3 and LSCE dust source
REAL(KIND=JPRB) :: ZFLX_SDUST(KLON,10,5), ZFLX_SSALT(KLON,10)
REAL(KIND=JPRB) :: ZLOCALTIM, ZDIURN(KLON)
REAL(KIND=JPRB) :: ZSCC1(KLON), ZDEP1(KLON), ZLTS1(KLON)
REAL(KIND=JPRB) :: ZSCC2(KLON), ZDEP2(KLON), ZLTS2(KLON)
REAL(KIND=JPRB) :: ZPRECS(KLON)
REAL(KIND=JPRB) :: ZBCSOURC, ZOMSOURC, ZSO2SOURC
REAL(KIND=JPRB) :: ZDEGRAD, ZFSWET , ZSWETN
REAL(KIND=JPRB) :: ZRWPWP , ZRWSAT , ZWND3, ZWND1
REAL(KIND=JPRB) :: ZEPSISS, ZEPSIDD, ZEPSIRA

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!INTERFACE
!#include "surf_inq.h"
!END INTERFACE

#include "aer_ssalt.intfb.h"
!#include "aer_sdust.intfb.h"
#include "satur.intfb.h"
#include "aer_stratcl.intfb.h"
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_SRC',0,ZHOOK_HANDLE)

! N.B.: In ECMWF model conventions, flux going upward from the surface 
! are negative
! All surface fluxes PCFLUX in kg m-2 s-1

!-----------------------------------------------------------------------
!
! N.B.: Security parameters
ZEPSISS=1.E-09_JPRB
ZEPSIDD=1.E-09_JPRB
ZEPSIRA=1.E-06_JPRB
ZEPSISS=0.E+00_JPRB
ZEPSIDD=0.E+00_JPRB
ZEPSIRA=0.E+00_JPRB


LLPRINT=.FALSE.
DO JL=1,NSTPDBG
  IF (KSTEP == KSTPDBG(JL)) THEN
    LLPRINT=.TRUE.
  ENDIF
ENDDO
!-----------------------------------------------------------------------

!*       0.5   CONSTANTS AND ACCESS TO DATA
!              ----------------------------

!CALL SURF_INQ(RWPWP=ZRWPWP)
!CALL SURF_INQ(RWSAT=ZRWSAT)
ZRWPWP=RWPWP
ZRWSAT=RWSAT

IHTST=20

! WRITE(UNIT=NULERR,FMT='(1X,''aer_src_1'',18I3)') (KAERO(JAER),JAER=1,NACTAERO),NACTAERO, KBINSS, KBINDD


DO JAER=1,NACTAERO
  DO JL=KIDIA,KFDIA
    PCFLX(JL,KAERO(JAER))=0._JPRB
  ENDDO
ENDDO

ZETAH(:,0)=0._JPRB
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZETA(JL,JK) =PAP(JL,JK) /PAPH(JL,KLEV)
    ZETAH(JL,JK)=PAPH(JL,JK)/PAPH(JL,KLEV)
  ENDDO
ENDDO

ITEST=0
ZDEGRAD=180._JPRB/RPI
DO JL=KIDIA,KFDIA
  ZGLON(JL)=PGELAM(JL)*ZDEGRAD
  ZGLAT(JL)=ASIN(PGEMU(JL))*ZDEGRAD
  ZLOCALTIM =RHGMT + ZGLON(JL)/360._JPRB*RDAY
  ZDIURN(JL)=COS( ((ZLOCALTIM-54000._JPRB)/RDAY) * 2._JPRB*RPI)+1._JPRB
!  IF (LLPRINT) WRITE(UNIT=NULOUT,FMT=9000) JL,ZDEGRAD,PGEMU(JL),ZGLAT(JL),PGELAM(JL),ZGLON(JL)
9000 FORMAT(1X,'aer_src Geo0',I4,5E12.5)
ENDDO
IF (.NOT.LAERODIU) THEN
  ZDIURN(:)=1.0_JPRB
ENDIF

IF (LLPRINT) THEN
  WRITE(UNIT=NULOUT,FMT=9001) (ZGLAT(JL),ZGLON(JL),ZDIURN(JL),JL=KIDIA,KFDIA)
9001 FORMAT(1X,'aer_src Geo1',15(3F6.1))
ENDIF  

! WRITE(UNIT=NULERR,FMT=9002) NACTAERO,(KAERO(JAER),JAER=1,NACTAERO)
9002 FORMAT(1X,'aer_src_2 ',15I6)

ZFAERO (KIDIA:KFDIA,         1:NACTAERO) = 0.0_JPRB
ZAEROK (KIDIA:KFDIA, 1:KLEV, 1:NACTAERO) = PCEN (KIDIA:KFDIA, 1:KLEV, KAERO(1):KAERO(NACTAERO)) 
ZTAEROK(KIDIA:KFDIA, 1:KLEV, 1:NACTAERO) = PTENC(KIDIA:KFDIA, 1:KLEV, KAERO(1):KAERO(NACTAERO))

INBAER=0

! WRITE(NULERR,FMT='(1X,''aer_src_3'')')
!-----------------------------------------------------------------------

!*       1.0   SEA SALT
!              --------

!- Simplistic lifting from surface based on 10-m wind and land-sea mask
ZHSS=MAX(1.0_JPRB,8434._JPRB/1000._JPRB)

IF (NTYPAER(1) /= 0) THEN

!- ECMWF sea salt fluxes come in either 3- or 10-size bins
! 0.03 - 0.50 - 5.0 - 20.
! 0.03 - 0.06 - 0.12 - 0.24 - 0.48 - 0.96 - 1.92 - 3.84 - 7.68 - 15.36 - 30.72

! ZFLX_SSALT is positive in kg m-2 s-1 out of AER_SSALT, 
! but ECMWF conventions have PCFLX as a negative upward flux

  ZFLX_SSALT(:,:)=0.0_JPRB

  CALL AER_SSALT (KIDIA, KFDIA, KLON, KBINSS, &
    & PCI, PLSM, PWIND, ZFLX_SSALT &
    &)

!  WRITE(NULERR,FMT='(1X,''aer_src_4'')')

  DO JAER=1,KBINSS
    INBAER=INBAER+1
    DO JL=KIDIA,KFDIA
      ZFLX_SSALT(JL,JAER)=MAX(ZFLX_SSALT(JL,JAER), ZEPSISS)
      PCFLX(JL,KAERO(INBAER))=-ZFLX_SSALT(JL,JAER)*1.E+00_JPRB
    ENDDO
    IF (LLPRINT) THEN
      WRITE(UNIT=NULOUT,FMT='(1x,''SS'',I1,E10.3,(20E10.3))') INBAER,(PCFLX(JL,KAERO(INBAER)),JL=KIDIA,KFDIA,10)
    ENDIF

!-- if no vertical diffusion, distribute the flux in layers with scale height
!-- between half-levels IHTST-1 and KLEV
    IF (.NOT.LVDFTRAC) THEN
      DO JK=IHTST,KLEV
        DO JL=KIDIA,KFDIA
          ZDETAH(JL,JK) = ZETAH(JL,JK)**ZHSS - ZETAH(JL,JK-1)**ZHSS
          PTENC(JL,JK,KAERO(INBAER)) = PTENC(JL,JK,KAERO(INBAER))+ZFLX_SSALT(JL,JAER)*ZDETAH(JL,JK)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

!  WRITE(NULERR,FMT='(1X,''aer_src_5'')')

ENDIF

!-----------------------------------------------------------------------

!*       2.0   DESERT DUST
!              -----------

!- Simplistic lifting from surface based on 10-m wind and surface albedo
ZHDD=MAX(1.0_JPRB,8434._JPRB/1000._JPRB)

IF (NTYPAER(2) /= 0) THEN

!  WRITE(NULERR,FMT='(1X,''aer_src_6'')')

!- ECMWF dust emission fluxes come in either 3- or 10-size bins
! 0.03 - 0.55 - 0.9 - 20.
! 0.03 - 0.06 - 0.12 - 0.24 - 0.48 - 0.96 - 1.92 - 3.84 - 7.68 - 15.36 - 30.72

! ZFLX_SDUST is positive in kg m-2 s-1
! but ECMWF conventions have PCFLX as a negative upward flux
! input parameters from climatology are:
!  -- soil clay content	       (%)
!     dust emission potential  (kg s2 m-5)
!     lifting thereshold speed (m s-1)
!     
  ZDEP1(:)=0._JPRB
  ZLTS1(:)=0._JPRB
  ZSCC1(:)=0._JPRB

  ZSCC2(:)=0._JPRB
  ZDEP2(:)=0._JPRB
  ZLTS2(:)=999._JPRB 
  ZPRECS(:)=0._JPRB

  DO JAER=1,KBINDD

!-- PRELIMINARY FOR TESTING

!-- surface source of dust is assumed if fraction of bare soil is > 0.1 and/or UVis albedo > 0.11
!                                        10m wind > threshold = f(soil wetness, particle radius)
!                                        no snow, and below the wilting point (0.171)
    DO JL=KIDIA,KFDIA
      LLDUST(JL,:)=.FALSE.
      ZFLX_SDUST(JL,JAER,:)=0._JPRB

!-- select land points, snow-free, and below the wilting point


      IF (PLSM(JL) >= 0.99_JPRB .AND. PSNS(JL) == 0.0_JPRB ) THEN

!-- LSCE formulation

        ZDEP1(JL)=PAERDEP(JL)
        ZLTS1(JL)=PAERLTS(JL)
        ZSCC1(JL)=PAERSCC(JL)
        IF (PWIND(JL) >= ZLTS1(JL) .AND. ZSCC1(JL) > 0.001_JPRB ) THEN
          IF (LLPRINT) WRITE(UNIT=NULOUT,FMT=9123) JL,ZLTS1(JL),ZSCC1(JL),ZDEP1(JL),PWIND(JL) 
9123      FORMAT(1X,'DU LSCE:',I3,4E12.5)
          ZWND1 = MAX(0._JPRB, (PWIND(JL)-ZLTS1(JL))*PWIND(JL)*PWIND(JL) )
          ZFLX_SDUST(JL,JAER,4)= ZDEP1(JL)*PLSM(JL)*ZWND1
        ENDIF
      ENDIF

!      WRITE(NULERR,FMT='(1X,''aer_src_6'')')




      IF (PLSM(JL) >= 0.99_JPRB .AND. PSNS(JL) == 0.0_JPRB .AND. PWS1(JL) <= ZRWPWP) THEN
        ZDEP2(JL)=2.E-11_JPRB
        ZLTS2(JL) =5._JPRB
        ZSCC2(JL)=20._JPRB

!-- for preliminary testing, use a formula of threshold wind velocity modified from Ginoux et al., 2001
!   based on 1st layer soil wetness and bin particle radius
!
        ZSWETN = MIN(1._JPRB, MAX(0.001_JPRB, (PWS1(JL)-ZRWPWP)/(ZRWSAT-ZRWPWP) ) )
        ZFSWET = 1.2_JPRB+0.2_JPRB*LOG10(ZSWETN)
        ZLTS2(JL) = 1.5_JPRB * ZFSWET * (RMMD_DD(JAER)/0.15_JPRB)**0.25_JPRB 

!- compare surface 10-m wind with threshold wind velocity

        IF (PWIND(JL) >= ZLTS2(JL)) THEN
          ZWND3 = MAX(0._JPRB, (PWIND(JL)-ZLTS2(JL))*PWIND(JL)*PWIND(JL) )

!- first approach: area and flux are based on fraction of bare soil between 50N and 40S
          IF (PFRTI(JL,8) >= 0.10_JPRB) THEN
            LLDUST(JL,1)=.TRUE.  
            ZFLX_SDUST(JL,JAER,1)= ZDEP2(JL) * PFRTI(JL,8) * ZWND3 
          ENDIF

          IF (ZSCC1(JL) > 0.001_JPRB) THEN
            LLDUST(JL,5)=.TRUE.
            ZFLX_SDUST(JL,JAER,5)= ZDEP2(JL) * PALBP(JL,1) * ZWND3 
          ENDIF

!          WRITE(NULERR,FMT='(1X,''aer_src_7'')')


          IF (LE4ALB) THEN
!- second approach: area and flux are based on UVis_Alb (0.3-0.7 um) between 50N and 40S
            IF (PALB(JL) < 0.5_JPRB .AND. PALBP(JL,1) >= 0.11_JPRB .AND. PALBP(JL,1) < 0.55_JPRB ) THEN
              LLDUST(JL,2)=.TRUE.
              ZFLX_SDUST(JL,JAER,2)= ZDEP2(JL) * PALBP(JL,1) * ZWND3 
!- third approach: area as above, but flux from fraction of bare soil between 50N and 40S
              LLDUST(JL,3)=.TRUE.
              ZFLX_SDUST(JL,JAER,3)= ZDEP2(JL) * PFRTI(JL,8) * ZWND3 
            ENDIF
          ENDIF
        ENDIF

      ENDIF

!      WRITE(NULERR,FMT='(1X,''aer_src_8'')')

    ENDDO
  ENDDO

  DO JL=KIDIA,KFDIA
    IF (LLPRINT .AND. ZSCC1(JL) >= 0.1_JPRB ) THEN
      WRITE(UNIT=NULOUT,FMT=9003) JL,ZGLAT(JL),ZGLON(JL),PLSM(JL),PALUVP(JL),PFRTI(JL,8),ZDEP1(JL),ZDEP2(JL) &
        &                 ,PWIND(JL),ZLTS1(JL),ZLTS2(JL),ZWND3,ZSCC1(JL),ZSCC2(JL), PWS1(JL),ZRWPWP &
        &                 ,((ZFLX_SDUST(JL,JAER,JS),JAER=1,3),JS=1,5)
9003  FORMAT(1x,'SRC',I4, 2F7.2, F4.1, 2F6.3, 2E11.4, 3F6.2, F9.1, 2F6.2, 2F6.3,/, 15E10.3)
    ENDIF
  ENDDO

!      PCFLX in kg m-2 s-1

  DO JAER=1,KBINDD
    INBAER=INBAER+1
    DO JL=KIDIA,KFDIA
      IF (LLDUST(JL,NDDUST)) THEN
        ZFLX_SDUST(JL,JAER,NDDUST)=MAX(ZFLX_SDUST(JL,JAER,NDDUST), ZEPSIDD)
      ENDIF
      PCFLX(JL,KAERO(INBAER))=-ZFLX_SDUST(JL,JAER,NDDUST) * 1.E+00_JPRB
    ENDDO


!-- if no vertical diffusion, distribute the flux in layers with scale height
!-- between half-levels IHTST-1 and KLEV
    IF (.NOT.LVDFTRAC) THEN
      DO JK=IHTST,KLEV
        DO JL=KIDIA,KFDIA
          ZDETAH(JL,JK) = ZETAH(JL,JK)**ZHDD - ZETAH(JL,JK-1)**ZHDD
          PTENC(JL,JK,KAERO(INBAER)) = PTENC(JL,JK,KAERO(INBAER))+PCFLX(JL,KAERO(INBAER))*ZDETAH(JL,JK)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

!  WRITE(NULERR,FMT='(1X,''aer_src_9'')')

ENDIF

!-----------------------------------------------------------------------

!*       3.0   ORGANIC MATTER (ORGANIC CARBON, POM, SECONDARY ORGANIC MATTER)
!              --------------------------------------------------------------

IF (NTYPAER(3) /= 0) THEN
  DO JL=KIDIA,KFDIA
    ZOMSOURC=POMBF(JL)*ZDIURN(JL)+POMFF(JL)+PSOA(JL)+POMGF(JL)
    PCFLX(JL,KAERO(INBAER+1))= -ZOMSOURC * ROMPHIL
    PCFLX(JL,KAERO(INBAER+2))= -ZOMSOURC * ROMPHOB 
  ENDDO
  INBAER=INBAER+2
!  WRITE(NULERR,FMT='(1X,''aer_src_10'')')
ENDIF

!-----------------------------------------------------------------------

!*       4.0   BLACK CARBON
!              ------------

IF (NTYPAER(4) /= 0) THEN
  DO JL=KIDIA,KFDIA    
    ZBCSOURC=PBCBF(JL)*ZDIURN(JL)+PBCFF(JL)+PBCGF(JL)
    PCFLX(JL,KAERO(INBAER+1))= -ZBCSOURC * RBCPHIL
    PCFLX(JL,KAERO(INBAER+2))= -ZBCSOURC * RBCPHOB 
  ENDDO
  INBAER=INBAER+2
!  WRITE(NULERR,FMT='(1X,''aer_src_11'')')
ENDIF

!-----------------------------------------------------------------------

!*       5.0   SULFATE
!              -------

IF (NTYPAER(5) /= 0) THEN
  DO JL=KIDIA,KFDIA    
    ZSO2SOURC=PSO2L(JL)*ZDIURN(JL)+PSO2H(JL)+PSOGF(JL)
    PCFLX(JL,KAERO(INBAER+1))= -ZSO2SOURC
  ENDDO
  INBAER=INBAER+1
!  WRITE(NULERR,FMT='(1X,''aer_src_12'')')
ENDIF
!-----------------------------------------------------------------------

!*       6.0   FLY ASH
!              -------

IF (NTYPAER(6) /= 0) THEN
! surface flux is set to zero as concentrations are already there
  DO JL=KIDIA,KFDIA
    PCFLX(JL,KAERO(INBAER+1))=0._JPRB
  ENDDO
  INBAER=INBAER+1
!  WRITE(NULERR,FMT='(1X,''aer_src_13'')')
ENDIF
!-----------------------------------------------------------------------

!*       7.0 / 8.0  PSEUDO-STRATOSPHERIC BACKAGROUND AND VOLCANIC AEROSOLS
!                   ------------------------------------------------------

!-- preliminary configuration: on the first time-step, climatological 
!   stratospheric background and volcanic aerosol optical thicknesses 
!   at 0.55 um are used as initial conditions; they are translated 
!   into mass mixing ratios then advected by the model

IF (KSTEP > KSTART) LAERCLIST = .FALSE.
IF (LAERCLIST .AND. KSTEP == KSTART .AND. (NTYPAER(7) /= 0 .OR. NTYPAER(8) /= 0)) THEN
  IFLAG=2
  CALL SATUR (KIDIA, KFDIA, KLON  , KTDIA, KLEV,&
    & PAP, PT   , ZQSAT, IFLAG )  

  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZRHCL(JL,JK)=PQ(JL,JK)/ZQSAT(JL,JK)
    ENDDO
  ENDDO
  DO JK=1,KLEV-1
    DO JL=KIDIA,KFDIA
      ZTH(JL,JK)=(PT(JL,JK)*PAP(JL,JK)&
       & *(PAP(JL,JK+1)-PAPH(JL,JK+1))&
       & +PT(JL,JK+1)*PAP(JL,JK+1)*(PAPH(JL,JK+1)-PAP(JL,JK)))&
       & *(1.0_JPRB/(PAPH(JL,JK+1)*(PAP(JL,JK+1)-PAP(JL,JK))))  
    ENDDO
  ENDDO
  DO JL=KIDIA,KFDIA
    ZTH(JL,0)=PT(JL,1)-PAP(JL,1)*(PT(JL,1)-ZTH(JL,1))&
     & /(PAP(JL,1)-PAPH(JL,1)) 
    ZTH(JL,KLEV)=PTS(JL)  
  ENDDO

!-- location of reference wavelength 0.55 um
  IWAVL= 8

  CALL AER_STRATCL &
    &( KIDIA, KFDIA, KLON  , KLEV , IWAVL, &
    &  PAPH , PGEMU, PGELAM, ZRHCL, ZTH, &
    &  ZAEROCLIS )

!-- filling up relevant arrays depending on required aerosol

!-- stratospheric background aerosols
  IF (NTYPAER(7) /= 0) THEN
    DO JL=KIDIA,KFDIA
      PCFLX(JL,KAERO(INBAER+1))=0._JPRB
    ENDDO
!- atmospheric concentration 
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        PCEN(JL,JK,KAERO(INBAER+1)) = PCEN(JL,JK,KAERO(INBAER+1)) + ZAEROCLIS(JL,JK,1)
      ENDDO
    ENDDO
    INBAER=INBAER+1
  ENDIF

!-- volcanic background aerosols  
  IF (NTYPAER(8) /= 0) THEN
    DO JL=KIDIA,KFDIA
      PCFLX(JL,KAERO(INBAER+1))=0._JPRB
    ENDDO
!- atmospheric concentration 
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        PCEN(JL,JK,KAERO(INBAER+1)) = PCEN(JL,JK,KAERO(INBAER+1)) + ZAEROCLIS(JL,JK,2)
      ENDDO
    ENDDO
    INBAER=INBAER+1
  ENDIF
!  WRITE(NULERR,FMT='(1X,''aer_src_14'')')
ENDIF

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------

!*       9.0   VOLCANIC AEROSOLS
!              -----------------

!- Simplistic lifting from surface based on 10-m wind and surface albedo
ZHVO=MAX(1.0_JPRB,8434._JPRB/1000._JPRB)

IF (NTYPAER(9) /= 0) THEN
!-- surface flux is set to zero as aerosols are injected in above tropopause above volcano  
  DO JL=KIDIA,KFDIA     
    PCFLX(JL,KAERO(INBAER+1))=0._JPRB
  ENDDO
  INBAER=INBAER+1

!-- define tropopause level (approximately: to be revised)
  DO JK=KLEV,1,-1
    DO JL=KIDIA,KFDIA
      IF (PAP(JL,JK) < 4000._JPRB .AND. PT(JL,JK) < PT(JL,JK+1) ) THEN          
        PTENC(JL,JK,KAERO(INBAER)) = PTENC(JL,JK,KAERO(INBAER)) + PVOLC(JL) / PDZ(JL,JK)
        EXIT
      ENDIF
    ENDDO
  ENDDO
ENDIF

IF (LLPRINT) THEN
  DO JL=KIDIA,KFDIA
    IF (PLSM(JL) /= 0._JPRB) THEN
      WRITE(UNIT=NULOUT,FMT=9011) (PCFLX(JL,KAERO(JAER)),JAER=1,NACTAERO)
    ENDIF
9011 FORMAT(1x,'SRC-sflx',(24E10.3))
  ENDDO
ENDIF
!WRITE(NULERR,FMT='(1X,''aer_src_going_out'')')

!-----------------------------------------------------------------------
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_SRC',1,ZHOOK_HANDLE)
END SUBROUTINE AER_SRC

