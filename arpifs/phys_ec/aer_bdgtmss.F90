SUBROUTINE AER_BDGTMSS &
 & ( YDEAERATM,YDML_PHY_AER,YGFL,KIDIA  , KFDIA   , KLON   , KLEV, KACTAERO, KWHAT, KNWAVL, KTWAVL, KSTART, KSTEP, &
 &   PAPH   , PAEROK  , PCAERO , PDZ     , PO3     , PQ      , PRHCL   , PRHO    , PT , PTH, PAPHIF, &
 &   PODTO  , PODSS   , PODDU  , PODOM   , PODBC   , PODSU   , PODNI, PODAM, PODVFA  , PODVSU  , &
 &   PODTO469  ,PODTO670  ,PODTO865  ,PODTO1240  , &
 &   PAEPM1 , PAEPM25 , PAEPM10, &
 &   PAERMSS, PAERMSST, PAERTAU, PAERTAUT, PAERTAUI, PAERTAUB, PAERTAUA, PAERTAUF, PAERTAUO, &
 &   PAEROMGI,PAERASYI, PAEREXT, PAEREXTD, PAERABST, PHEIGHT , PEXTRH50, PSIGAER , PLISIS  , PLISIT, &
 &   PAERTAULT, PAERTAULB,PAERASYL )

!*** * AER_BDGTMSS* - COMPUTATION OF AEROSOL MASS(ES) AND OPTICAL DEPTH(S)

!**   INTERFACE.
!     ----------
!          *AER_BDGTMSS* IS CALLED FROM *CALLPAR*.

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2005-03-30
!     A. Benedetti: 2005-04-27 to compute aerosol optical mass from 
!                              optical depth
!     JJMorcrette : 20060721  16 wavelengths
!     JJMorcrette : 20070124  multi-wavelengths implemented
!     JJMorcrette : 20071101  17 wavelengths + absorption AOD
!     JJMorcrette : 20080407  total omega and g
!     JJMorcrette : 20080508  so2/so4
!     JJMorcrette : 20090311  20 wavelengths (+2 for lidar comparisons)
!     JJMorcrette : 20090706  Lidar simulator
!     JJMorcrette : 20101110  10-m Visibility
!     JJMorcrette : 20120501  extinction profiles
!     JJMorcrette : 20130709  absorption optical thickness and height profiles
!     ABozzo      : 20160421  20 wavelengths (+1 for IASI comparisons at 10 microns)
!     SRémy       : 20160530  review PM10/PM2.5/PM1 formulae
!     SRémy       : 20160916  Add nitrates

!     PURPOSE.
!     --------
!     Depending on the value of KWHAT, either process:
!     - optical thickness from mass mixing ratio (KWHAT =0)
!     - mass mixing ratio from optical thickness (KWHAT/=0)

!     End products are:
!     - a total optical depth for each aerosol type separately        (PAERTAUT) 
!       and a total aerosol optical depth for all aerosols            (PAERTAUI)
!     - an absorption optical depth for each aerosol type separately  (PAERTAUB) 
!       and an absorption aerosol optical depth for all aerosols      (PAERTAUA)
!       and a total aerosol optical depth for all aerosols < 0.5 um   (PAERTAUF)
!     - a vertically integrated mass of aerosol for each aerosol type (PAERMSST)

!     Depending on the value of KWAVL, the optical depths are produced
!     for different wavelengths (in nm)
!         KWVAL=  340,  355,  380,  400,  440,  469,  500,  532,  555, 
!                 645,  670,  800,  858,  865, 1020, 1064, 1240, 1640, 2130

!-----------------------------------------------------------------------

USE MODEL_PHYSICS_AEROSOL_MOD , ONLY : MODEL_PHYSICS_AEROSOL_TYPE
USE YOM_YGFL , ONLY : TYPE_GFLD
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST    ,ONLY : RG
USE YOEAERATM ,ONLY : TEAERATM
USE YOEAEROP  ,ONLY : ALF_SU, ALF_OM, ALF_DD, ALF_SS, ALF_BC, ALF_NI, ALF_AM, &
                  &  ASY_SU, ASY_OM, ASY_DD, ASY_SS, ASY_BC, ASY_NI, ASY_AM, &
                  &  OMG_SU, OMG_OM, OMG_DD, OMG_SS, OMG_BC, OMG_NI, OMG_AM
USE YOMLUN    ,ONLY : NULOUT

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

TYPE(TEAERATM)    ,INTENT(INOUT):: YDEAERATM
TYPE(MODEL_PHYSICS_AEROSOL_TYPE),INTENT(INOUT):: YDML_PHY_AER
TYPE(TYPE_GFLD)   ,INTENT(INOUT):: YGFL
INTEGER(KIND=JPIM),INTENT(IN)  :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)  :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)  :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)  :: KACTAERO  ! Number of active aerosol species
INTEGER(KIND=JPIM),INTENT(IN)  :: KWHAT, KSTART, KSTEP
INTEGER(KIND=JPIM),INTENT(IN)  :: KNWAVL, KTWAVL(20)

REAL(KIND=JPRB)   ,INTENT(IN)  :: PAPH(KLON,0:KLEV)         , PT(KLON,KLEV)               , PAPHIF(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PAEROK(KLON,KLEV,KACTAERO), PCAERO(KLON,KLEV,KACTAERO)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PDZ(KLON,KLEV)            , PO3(KLON,KLEV)              , PQ(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PRHCL(KLON,KLEV)          , PRHO(KLON,KLEV)             , PTH(KLON,KLEV+1)

REAL(KIND=JPRB)   ,INTENT(OUT) :: PAERMSS(KLON,KLEV,KACTAERO), PAERTAU(KLON,KLEV,KACTAERO), PAERTAUO(KLON,KLEV,3)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PAERMSST(KLON,KACTAERO)    , PAEREXT(KLON,KLEV,20)      , PAEREXTD(KLON,KLEV,20)   
REAL(KIND=JPRB)   ,INTENT(OUT) :: PAERTAUI(KLON,20), PAEROMGI(KLON,20), PAERASYI(KLON,20), PAERTAUT(KLON,KACTAERO,20)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PAERTAUA(KLON,20), PAERTAUF(KLON,20), PAERTAUB(KLON,KACTAERO,20)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PSIGAER(KLON,6)  , PLISIS(KLON,YDML_PHY_AER%YREAERLID%NWLID,0:KLEV), PLISIT(KLON, &
 &                                  YDML_PHY_AER%YREAERLID%NWLID,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PODTO(KLON), PODSS(KLON), PODDU(KLON), PODOM(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PODBC(KLON), PODSU(KLON), PODNI(KLON), PODAM(KLON), PODVFA(KLON),PODVSU(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PODTO469(KLON), PODTO670(KLON), PODTO865(KLON), PODTO1240(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PAEPM1(KLON),PAEPM25(KLON),PAEPM10(KLON)
REAL(KIND=JPRB)   ,INTENT(OUT) :: PEXTRH50(KLON), PHEIGHT(KLON,KLEV), PAERABST(KLON,KLEV)

!* For use for Aerosol-photolysis interaction: 
REAL(KIND=JPRB)   ,INTENT(OUT) :: PAERTAULT(KLON,KLEV,2) ! total aerosol optical depth profiles at 2 wavelengths.
REAL(KIND=JPRB)   ,INTENT(OUT) :: PAERTAULB(KLON,KLEV,2) ! absorption aerosol optical depth profiles at 2 wavelengths.
REAL(KIND=JPRB)   ,INTENT(OUT) :: PAERASYL(KLON,KLEV,2) ! total aerosol asymmetry factor profiles at 2 wavelengths.


!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM) :: IAER, IBIN, ICAER, IEFRH, IIRH, INK, ITAER, ITYP, IWAVL, IHEIGHT
INTEGER(KIND=JPIM) :: JAER, JK, JL, JTAB, JWAVL
INTEGER(KIND=JPIM) :: INAER(15), IRH(KLON,KLEV)
LOGICAL :: LLPRINT

REAL(KIND=JPRB) :: ZALF(KACTAERO), ZAERMSS, ZASY(KACTAERO), ZOMG(KACTAERO), ZETA(KLON,KLEV)
REAL(KIND=JPRB) :: ZAEROMGT(KLON,KACTAERO,20)  , ZAERASYT(KLON,KACTAERO,20), ZAERABS(KLON,KLEV,20)
REAL(KIND=JPRB) :: ZAEROMGLT(KLON,KLEV,2)

REAL(KIND=JPRB) :: ZAP(KLON,KLEV), ZCLD(KLON,KLEV), ZCO2(KLON,KLEV)
REAL(KIND=JPRB) :: ZDP(KLON,KLEV), ZNO2(KLON,KLEV)
REAL(KIND=JPRB) :: ZEPSIL, ZDZCUM(KLON), ZVISAER(KLON) , ZCNTAB, ZDENSVIS
REAL(KIND=JPRB) :: ZHEIGHT(KLON), ZQH(KLON), ZTEMP
REAL(KIND=JPRB) :: ZFAC

#include "aer_lidsim.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_BDGTMSS',0,ZHOOK_HANDLE)
ASSOCIATE(LAERLISI=>YDEAERATM%LAERLISI, LAERVOL=>YDEAERATM%LAERVOL, &
 & LAERNITRATE=>YDEAERATM%LAERNITRATE, &
 & LUVINDX=>YDEAERATM%LUVINDX, NVISWL=>YDEAERATM%NVISWL, &
 & NWLID=>YDML_PHY_AER%YREAERLID%NWLID, &
 & RRHTAB=>YDML_PHY_AER%YREAERSNK%RRHTAB, RSSGROWTH_RHTAB=>YDML_PHY_AER%YREAERSNK%RSSGROWTH_RHTAB, &
 & RSSDENS_RHTAB=>YDML_PHY_AER%YREAERSNK%RSSDENS_RHTAB, &
 & NMAXTAER=>YDML_PHY_AER%YREAERSRC%NMAXTAER, NTYPAER=>YDML_PHY_AER%YREAERSRC%NTYPAER, &
 & NVOLOPTP=>YDML_PHY_AER%YREAERVOL%NVOLOPTP, RMMD_SS=>YDML_PHY_AER%YREAERSNK%RMMD_SS)
ZEPSIL=1.E-12_JPRB

LLPRINT=.FALSE.
IF (LLPRINT .AND. KSTEP == KSTART) WRITE(NULOUT,FMT='(" NVOLOPTP=",I3)') NVOLOPTP

!-- units:
!   ------
! ZALF is the extinction coefficient           m2 g-1
! PAEROK is the aerosol mass mixing ratio      kg kg-1 
! PCAERO is the aerosol density                kg cm-3 (KWHAT=0)
! PCAERO is the optical thickness              ND     (KWHAT=2)

ICAER=0
DO JAER=1,NMAXTAER
  IF (NTYPAER(JAER) /= 0) THEN
    ITAER=NTYPAER(JAER)
    DO IAER=1,ITAER
      ICAER=ICAER+1
      INAER(ICAER)=JAER*10+IAER
    ENDDO
  ENDIF
ENDDO

IRH(:,:)=1
PAERTAUI(KIDIA:KFDIA,:)=0._JPRB
PAEROMGI(KIDIA:KFDIA,:)=0._JPRB
PAERASYI(KIDIA:KFDIA,:)=0._JPRB
PAERTAUA(KIDIA:KFDIA,:)=0._JPRB
PAERTAUF(KIDIA:KFDIA,:)=0._JPRB
PAERMSS(KIDIA:KFDIA,1:KLEV,1:KACTAERO)= 0.0_JPRB
PAERTAUO(KIDIA:KFDIA,1:KLEV,1:3)=0._JPRB
PAERTAULT(KIDIA:KFDIA,:,:)=0._JPRB
PAERTAULB(KIDIA:KFDIA,:,:)=0._JPRB
PAERASYL(KIDIA:KFDIA,:,:)=0._JPRB
PAEPM1(KIDIA:KFDIA) =0._JPRB
PAEPM25(KIDIA:KFDIA)=0._JPRB
PAEPM10(KIDIA:KFDIA)=0._JPRB
PHEIGHT(KIDIA:KFDIA,:)=0._JPRB
PAERABST(KIDIA:KFDIA,:)=0._JPRB
PEXTRH50(KIDIA:KFDIA)=0._JPRB
ZAERABS(KIDIA:KFDIA,:,:)=0._JPRB
ZAEROMGLT(KIDIA:KFDIA,:,:)=0._JPRB

!-- the effective relative humidity is the low value (20%) assumed for hydrophobic component of OM
IEFRH=3

IF (KWHAT == 0) THEN 
!-- inputs PCAERO is aerosol density in kg cm-3 

!-- define RH index from "clear-sky" (not yet!) relative humidity
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZETA(JL,JK)= (PAPH(JL,JK-1)+PAPH(JL,JK))/(2._JPRB*PAPH(JL,KLEV))
      ZAP(JL,JK)=(PAPH(JL,JK)+PAPH(JL,JK-1))*0.5_JPRB
      ZDP(JL,JK)= PAPH(JL,JK)-PAPH(JL,JK-1)
      DO JTAB=1,12
        IF (PRHCL(JL,JK)*100._JPRB > RRHTAB(JTAB)) THEN
          IRH(JL,JK)=JTAB
        ENDIF
      ENDDO
    ENDDO
  ENDDO

!-- mass of aerosols in each layer

  DO JAER=1,KACTAERO
    PAERMSST(KIDIA:KFDIA,JAER)=0._JPRB
    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
!-- PAEROK in kg kg-1 ; ZAERMSS in kg m-2
        ZAERMSS = PAEROK(JL,JK,JAER)*(PAPH(JL,JK)-PAPH(JL,JK-1))/RG 
        PAERMSS(JL,JK,JAER)= ZAERMSS
!-PAERMSST in kg m-2 
        PAERMSST(JL,JAER)  = PAERMSST(JL,JAER)+PAERMSS(JL,JK,JAER)
      ENDDO
    ENDDO
  ENDDO

!-- compute visibility
   IWAVL=NVISWL
!  IF (LLPRINT) WRITE(NULOUT,FMT='(''Spectral interval ='',I3)') IWAVL
  DO JL=KIDIA,KFDIA
    PSIGAER(JL,6)=0._JPRB
    ZDZCUM(JL)=0._JPRB 
  ENDDO
  DO JK=1,5
    INK=KLEV+1-JK
    DO JL=KIDIA,KFDIA
      PSIGAER(JL,JK)=0._JPRB
      IIRH=IRH(JL,INK)
      ZDENSVIS=PRHO(JL,INK)
      DO JAER=1,KACTAERO
        ITYP=INAER(JAER)/10
        IBIN=INAER(JAER)-ITYP*10
        IF (ITYP == 1) THEN
          ZALF(JAER)=ALF_SS( IIRH ,IWAVL,IBIN)
        ELSEIF (ITYP == 2) THEN
          ZALF(JAER)=ALF_DD(IBIN,IWAVL)
        ELSEIF (ITYP == 3) THEN
!-- for bin 2 (hydrophobic), use the 20% value of the OM optical properties
          IF (IBIN == 2) IIRH=IEFRH
          ZALF(JAER)=ALF_OM( IIRH ,IWAVL)
        ELSEIF (ITYP == 4) THEN
          ZALF(JAER)=ALF_BC(IWAVL)
        ELSEIF (ITYP == 5 .OR. ITYP == 9) THEN
          ZALF(JAER)=ALF_SU( IIRH ,IWAVL)
!-- SO2 does not contribute to optical depth, only SO4 does.
          IF (IBIN == 2) THEN
            ZALF(JAER)=0._JPRB
          ENDIF
        ELSEIF (LAERNITRATE .AND. ITYP == 6) THEN
          ZALF(JAER)=ALF_NI(IIRH,IWAVL, IBIN)
        ELSEIF (LAERNITRATE .AND. ITYP == 7) THEN
          ZALF(JAER)=ALF_AM(IIRH,IWAVL)
        ELSEIF (ITYP ==8) THEN
          IF (NVOLOPTP == 1) THEN
!-- use sulphate optical properties at 20% RH
            IIRH=IEFRH
            ZALF(JAER)=ALF_SU( IIRH ,IWAVL)
          ELSEIF (NVOLOPTP == 2) THEN
!-- use black carbon optical properties
            ZALF(JAER)=ALF_BC(IWAVL)
          ELSEIF (NVOLOPTP == 3) THEN
!-- use dust for 0.9-20 um bin
            ZALF(JAER)=ALF_DD(3,IWAVL)
          ENDIF
        ENDIF
!- PSIGAER (ND: PAEROK in kg kg-1 ; ZALF in m2 g-1 ; ZDENSVIS in kg m-3 ; ZCNTAB in km-1)
        IF (ITYP == 1) THEN
          ZFAC=RSSDENS_RHTAB(9)/RSSDENS_RHTAB(1)*(RSSGROWTH_RHTAB(9)**3._JPRB) 
          ZCNTAB = PAEROK(JL,INK,JAER) * ZFAC * ZALF(JAER) * ZDENSVIS * 1.E+06_JPRB
        ELSE
          ZCNTAB = PAEROK(JL,INK,JAER) * ZALF(JAER) * ZDENSVIS * 1.E+06_JPRB
        ENDIF
        PSIGAER(JL,JK)=PSIGAER(JL,JK) + ZCNTAB
!        IF (LLPRINT .AND. JL == KIDIA) THEN
!          WRITE(NULOUT,FMT='(I3,5E13.5)') JAER,ZALF(JAER),PAEROK(JL,KLEV,JAER),ZDENSVIS,ZCNTAB,PSIGAER(JL,JK)
!        ENDIF
      ENDDO
      PSIGAER(JL,6)=PSIGAER(JL,6)+PSIGAER(JL,JK)*PDZ(JL,INK)
      ZDZCUM(JL)   =ZDZCUM(JL)   +PDZ(JL,INK)
!-- formulation from Hinkley (1976) Vm = (3.91/Sigma) * (0.55/Lambda)^1.3
!   is here used to get visibility at 0.55 um, where Sigma is the extinction coefficient in km-1
!   0.012 km-1 is the approximate contribution from Rayleigh (could be improved)
!   NB: no contribution by clouds, rain or snow
      ZVISAER(JL)= 3.91_JPRB / MAX(ZEPSIL, PSIGAER(JL,6))
      IF (LLPRINT .AND. JL == KIDIA) THEN
        WRITE(NULOUT,FMT='(''Visib: '',5E13.5)') PSIGAER(JL,6),ZVISAER(JL)
      ENDIF
    ENDDO
  ENDDO
  DO JL=KIDIA,KFDIA
    PSIGAER(JL,6)=PSIGAER(JL,6)/ZDZCUM(JL)
  ENDDO 
!-- end computation visibility



!-- compute surface extinction coefficient at 550 nm for RH=50%
  IWAVL=1
  DO JL=KIDIA,KFDIA
    IIRH= 6
    DO JAER=1,KACTAERO
      ITYP=INAER(JAER)/10
      IBIN=INAER(JAER)-ITYP*10
      IF (ITYP == 1) THEN
        ZALF(JAER)=ALF_SS( IIRH ,IWAVL,IBIN)
      ELSEIF (ITYP == 2) THEN
        ZALF(JAER)=ALF_DD(IBIN,IWAVL)
      ELSEIF (ITYP == 3) THEN
!-- for bin 2 (hydrophobic), use the 20% value of the OM optical properties
        IF (IBIN == 2) IIRH=IEFRH
        ZALF(JAER)=ALF_OM( IIRH ,IWAVL)
      ELSEIF (ITYP == 4) THEN
        ZALF(JAER)=ALF_BC(IWAVL)
      ELSEIF (ITYP == 5 .OR. ITYP == 9) THEN
        ZALF(JAER)=ALF_SU( IIRH ,IWAVL)
!-- SO2 does not contribute to optical depth, only SO4 does.
        IF (IBIN == 2) THEN
          ZALF(JAER)=0._JPRB
        ENDIF
      ELSEIF (LAERNITRATE .AND. ITYP == 6) THEN
        ZALF(JAER)=ALF_NI(IIRH,IWAVL, IBIN)
      ELSEIF (LAERNITRATE .AND. ITYP == 7) THEN
        ZALF(JAER)=ALF_AM(IIRH,IWAVL)
      ELSEIF (ITYP ==8) THEN
        IF (NVOLOPTP == 1) THEN
!-- use sulphate optical properties at 20% RH
          IIRH=IEFRH
          ZALF(JAER)=ALF_SU( IIRH ,IWAVL)
        ELSEIF (NVOLOPTP == 2) THEN
!-- use black carbon optical properties
            ZALF(JAER)=ALF_BC(IWAVL)
        ELSEIF (NVOLOPTP == 3) THEN
!-- use dust for 0.9-20 um bin
          ZALF(JAER)=ALF_DD(3,IWAVL)
        ENDIF
      ENDIF
      IF (ITYP == 1) THEN
         ZFAC=RSSDENS_RHTAB(9)/RSSDENS_RHTAB(1)*(RSSGROWTH_RHTAB(9)**3._JPRB) 
         PEXTRH50(JL) = PEXTRH50(JL) + PAEROK(JL,KLEV,JAER) * ZFAC * 1.E+03 * ZALF(JAER)
      ELSE
         PEXTRH50(JL) = PEXTRH50(JL) + PAEROK(JL,KLEV,JAER) * 1.E+03 * ZALF(JAER)
      ENDIF
    ENDDO
  ENDDO
!-- end computation surface extinction coefficient at RH=50%

      
      
  DO JWAVL=1,KNWAVL
    IWAVL=KTWAVL(JWAVL)
    PAEREXT(KIDIA:KFDIA,1:KLEV,JWAVL)=0._JPRB
    PAEREXTD(KIDIA:KFDIA,1:KLEV,JWAVL)=0._JPRB
    ZAERABS(KIDIA:KFDIA,1:KLEV,JWAVL)=0._JPRB

    DO JAER=1,KACTAERO
      PAERTAUT(KIDIA:KFDIA,JAER,JWAVL)=0._JPRB
      ZAEROMGT(KIDIA:KFDIA,JAER,JWAVL)=0._JPRB
      ZAERASYT(KIDIA:KFDIA,JAER,JWAVL)=0._JPRB
      PAERTAUB(KIDIA:KFDIA,JAER,JWAVL)=0._JPRB
      ITYP=INAER(JAER)/10
      IBIN=INAER(JAER)-ITYP*10

!-- ITYP is the aerosol type 1:SS,   2:DD,   3:OM    4:BC,   5:SU,   6:FA,   7:BS,   8=VS,
!   IBIN is the bin index: 1-3:SS, 1-3:DD,   2:OM,   2:BC,   2:SU,   1:FA,   1:SB    1=VS,
!   N.B.: extinction coefficients are in m2 g-1

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          IIRH=IRH(JL,JK)
          IF (ITYP == 1) THEN
            ZALF(JAER)=ALF_SS( IIRH ,IWAVL,IBIN)
            ZOMG(JAER)=OMG_SS( IIRH ,IWAVL,IBIN)
            ZASY(JAER)=ASY_SS( IIRH ,IWAVL,IBIN)
          ELSEIF (ITYP == 2) THEN
            ZALF(JAER)=ALF_DD(IBIN,IWAVL)
            ZOMG(JAER)=OMG_DD(IBIN,IWAVL)
            ZASY(JAER)=ASY_DD(IBIN,IWAVL)
          ELSEIF (ITYP == 3) THEN
!-- for bin 2 (hydrophobic), use the 20% value of the OM optical properties
            IF (IBIN == 2) IIRH=IEFRH
            ZALF(JAER)=ALF_OM( IIRH ,IWAVL)
            ZOMG(JAER)=OMG_OM( IIRH ,IWAVL)
            ZASY(JAER)=ASY_OM( IIRH ,IWAVL)
          ELSEIF (ITYP == 4) THEN
            ZALF(JAER)=ALF_BC(IWAVL)
            ZOMG(JAER)=OMG_BC(IWAVL)
            ZASY(JAER)=ASY_BC(IWAVL)
          ELSEIF (ITYP == 5 .OR. ITYP == 9) THEN
            ZALF(JAER)=ALF_SU( IIRH ,IWAVL)
            ZOMG(JAER)=OMG_SU( IIRH ,IWAVL)
            ZASY(JAER)=ASY_SU( IIRH ,IWAVL)
!-- SO2 does not contribute to optical depth, only SO4 does.
            IF (IBIN == 2) THEN
              ZALF(JAER)=0._JPRB
              ZOMG(JAER)=0._JPRB
              ZASY(JAER)=0._JPRB
            ENDIF
          ELSEIF (LAERNITRATE .AND. ITYP == 6) THEN
            ZALF(JAER)=ALF_NI(IIRH ,IWAVL,IBIN)
            ZOMG(JAER)=OMG_NI(IIRH ,IWAVL,IBIN)
            ZASY(JAER)=ASY_NI(IIRH ,IWAVL,IBIN)
          ELSEIF (LAERNITRATE .AND. ITYP == 7) THEN
            ZALF(JAER)=ALF_AM(IIRH ,IWAVL)
            ZOMG(JAER)=OMG_AM(IIRH ,IWAVL)
            ZASY(JAER)=ASY_AM(IIRH ,IWAVL)
          ELSEIF (ITYP ==8) THEN
            IF (NVOLOPTP == 1) THEN
!-- use sulphate optical properties at 20% RH
              IIRH=IEFRH
              ZALF(JAER)=ALF_SU( IIRH ,IWAVL)
              ZOMG(JAER)=OMG_SU( IIRH ,IWAVL)
              ZASY(JAER)=ASY_SU( IIRH ,IWAVL)
            ELSEIF (NVOLOPTP == 2) THEN
!-- use black carbon optical properties
              ZALF(JAER)=ALF_BC(IWAVL)
              ZOMG(JAER)=OMG_BC(IWAVL)
              ZASY(JAER)=ASY_BC(IWAVL)
            ELSEIF (NVOLOPTP == 3) THEN
!-- use dust for 0.9-20 um bin
              ZALF(JAER)=ALF_DD(3,IWAVL)
              ZOMG(JAER)=OMG_DD(3,IWAVL)
              ZASY(JAER)=ASY_DD(3,IWAVL)
            ENDIF
          ELSEIF (ITYP == 8) THEN
            ZALF(JAER)=0._JPRB
            ZOMG(JAER)=0._JPRB
            ZASY(JAER)=0._JPRB
          ENDIF


!- PAERTAU (ND = g m-2 * m2 g-1), PAERTAUT (ND)
!- For SS, vary depending on RH
          IF (ITYP == 1) THEN
            ZFAC=RSSDENS_RHTAB(9)/RSSDENS_RHTAB(1)*(RSSGROWTH_RHTAB(9)**3._JPRB) 
            PAERTAU(JL,JK,JAER)     = PAERMSS(JL,JK,JAER) * ZFAC * 1.E+03_JPRB * ZALF(JAER)
            PAEREXT(JL,JK,JWAVL)    = PAEREXT(JL,JK,JWAVL) + PAEROK(JL,JK,JAER) * ZFAC * 1.E+03 * ZALF(JAER)
            ZAERABS(JL,JK,JWAVL)    = ZAERABS(JL,JK,JWAVL) + PAEROK(JL,JK,JAER) * ZFAC * 1.E+03 * ZALF(JAER)*(1._JPRB-ZOMG(JAER))
          ELSE
            PAERTAU(JL,JK,JAER)     = PAERMSS(JL,JK,JAER) * 1.E+03_JPRB * ZALF(JAER)
            PAEREXT(JL,JK,JWAVL)    = PAEREXT(JL,JK,JWAVL) + PAEROK(JL,JK,JAER) * 1.E+03 * ZALF(JAER)
            ZAERABS(JL,JK,JWAVL)    = ZAERABS(JL,JK,JWAVL) + PAEROK(JL,JK,JAER) * 1.E+03 * ZALF(JAER)*(1._JPRB-ZOMG(JAER))
          ENDIF
          IF (ITYP == 2) THEN
            PAEREXTD(JL,JK,JWAVL) = PAEREXTD(JL,JK,JWAVL) + PAEROK(JL,JK,JAER) * 1.E+03 * ZALF(JAER)
          ENDIF
          PAERTAUT(JL,JAER,JWAVL) = PAERTAUT(JL,JAER,JWAVL)+PAERTAU(JL,JK,JAER)
          ZAEROMGT(JL,JAER,JWAVL) = ZAEROMGT(JL,JAER,JWAVL)+PAERTAU(JL,JK,JAER)*ZOMG(JAER)
          ZAERASYT(JL,JAER,JWAVL) = ZAERASYT(JL,JAER,JWAVL)+PAERTAU(JL,JK,JAER)*ZOMG(JAER)*ZASY(JAER)
          IF (IWAVL == 1)  THEN ! Take directly sum over all types, foreach model level, for specific wavelengths
            PAERTAULT(JL,JK,1) = PAERTAULT(JL,JK,1) + PAERTAU(JL,JK,JAER) ! AOD @ 340 nm
            PAERTAULB(JL,JK,1) = PAERTAULB(JL,JK,1) + PAERTAU(JL,JK,JAER)*(1._JPRB-ZOMG(JAER))*(1._JPRB-ZETA(JL,JK))
            ZAEROMGLT(JL,JK,1) = ZAEROMGLT(JL,JK,1) + PAERTAU(JL,JK,JAER)*ZOMG(JAER)
            PAERASYL(JL,JK,1)  = PAERASYL(JL,JK,1) + PAERTAU(JL,JK,JAER)*ZOMG(JAER)*ZASY(JAER)
          ELSEIF (IWAVL == 10) THEN
            PAERTAULT(JL,JK,2) = PAERTAULT(JL,JK,2) + PAERTAU(JL,JK,JAER) ! AOD @ 645 nm
            PAERTAULB(JL,JK,2) = PAERTAULB(JL,JK,2) + PAERTAU(JL,JK,JAER)*(1._JPRB-ZOMG(JAER))*(1._JPRB-ZETA(JL,JK))
            ZAEROMGLT(JL,JK,2) = ZAEROMGLT(JL,JK,2) + PAERTAU(JL,JK,JAER)*ZOMG(JAER)
            PAERASYL(JL,JK,2)  = PAERASYL(JL,JK,2) + PAERTAU(JL,JK,JAER)*ZOMG(JAER)*ZASY(JAER)
          ENDIF
!- PAERTAUB is the absorption optical thickness 
!- to compare to UV Index, should it be weighted by (1.-eta) ?
          IF (LUVINDX) THEN  
            PAERTAUB(JL,JAER,JWAVL) = PAERTAUB(JL,JAER,JWAVL)+PAERTAU(JL,JK,JAER)*(1._JPRB-ZOMG(JAER))
          ELSE
            PAERTAUB(JL,JAER,JWAVL) = PAERTAUB(JL,JAER,JWAVL)+PAERTAU(JL,JK,JAER)*(1._JPRB-ZOMG(JAER))*(1._JPRB-ZETA(JL,JK))
          ENDIF
        ENDDO
      ENDDO

!-- total optical thickness: as sum over all individual aerosol optical thicknesses

      DO JL=KIDIA,KFDIA
        PAERTAUI(JL,JWAVL)=PAERTAUI(JL,JWAVL)+PAERTAUT(JL,JAER,JWAVL)
        PAERTAUA(JL,JWAVL)=PAERTAUA(JL,JWAVL)+PAERTAUB(JL,JAER,JWAVL)
        PAEROMGI(JL,JWAVL)=PAEROMGI(JL,JWAVL)+ZAEROMGT(JL,JAER,JWAVL)
        PAERASYI(JL,JWAVL)=PAERASYI(JL,JWAVL)+ZAERASYT(JL,JAER,JWAVL)
      ENDDO
      IF ( (ITYP == 1 .AND. IBIN == 1) .OR. (ITYP == 2 .AND. IBIN == 1) .OR. ITYP >= 3 ) THEN
        DO JL=KIDIA,KFDIA
          PAERTAUF(JL,JWAVL)=PAERTAUF(JL,JWAVL)+PAERTAUT(JL,JAER,JWAVL)
        ENDDO
      ENDIF

!-- for 532 nm, store the profile of optical thickness for the sum of aerosols, 
!   and separately for the natural (SS+DU) and anthropogenic (OM+BC+SU) aerosols
      IF (JWAVL == 9) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PAERTAUO(JL,JK,1)=PAERTAUO(JL,JK,1)+PAERTAU(JL,JK,JAER)
          ENDDO
        ENDDO

!-- ITYP = 1: SS   ; = 2: DU
        IF (ITYP < 3) THEN
          DO JK=1,KLEV
            DO JL=KIDIA,KFDIA
              PAERTAUO(JL,JK,2)=PAERTAUO(JL,JK,2)+PAERTAU(JL,JK,JAER)
            ENDDO
          ENDDO
        ELSE
!-- ITYP = 3: OM   ; = 4: BC   ; = 5: SU
          DO JK=1,KLEV
            DO JL=KIDIA,KFDIA
              PAERTAUO(JL,JK,3)=PAERTAUO(JL,JK,3)+PAERTAU(JL,JK,JAER)
            ENDDO
          ENDDO
        ENDIF
      ENDIF

    ENDDO

    DO JL=KIDIA,KFDIA
      IF( PAERTAUI(JL,JWAVL) > 0._JPRB .AND. PAEROMGI(JL,JWAVL) > 0._JPRB) THEN
        PAERASYI(JL,JWAVL)=PAERASYI(JL,JWAVL)/PAEROMGI(JL,JWAVL)
        PAEROMGI(JL,JWAVL)=PAEROMGI(JL,JWAVL)/PAERTAUI(JL,JWAVL)
      ELSE
        PAERASYI(JL,JWAVL)=0._JPRB
        PAEROMGI(JL,JWAVL)=0._JPRB
      ENDIF
    ENDDO

  ENDDO

! Compute Asymmetry factor at selected wavelengths:
  DO JL=KIDIA,KFDIA
    DO JK =1,KLEV
      DO JWAVL=1,2 
        IF( PAERTAULT(JL,JK,JWAVL) > 0._JPRB .AND. ZAEROMGLT(JL,JK,JWAVL) > 0._JPRB) THEN
          PAERASYL(JL,JK,JWAVL)=PAERASYL(JL,JK,JWAVL)/ZAEROMGLT(JL,JK,JWAVL)
        ELSE
          PAERASYL(JL,JK,JWAVL)=0._JPRB
        ENDIF
      ENDDO
    ENDDO
  ENDDO

ENDIF

!-- store the profile of total aerosol extinction coefficient at 550 nm
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
    PAERABST(JL,JK) = ZAERABS(JL,JK,1)
  ENDDO
ENDDO  

!-- store the profile of corresponding height in m
IHEIGHT=2
IF (IHEIGHT == 0) THEN
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
!-- z in mid-level from geopotential
      PHEIGHT(JL,JK) = PAPHIF(JL,JK) / RG
    ENDDO
  ENDDO              
ELSEIF (IHEIGHT == 1) THEN
!-- z in mid-level from DZ (layer thickness)
  DO JL=KIDIA,KFDIA
    PHEIGHT(JL,KLEV)=PDZ(JL,KLEV)*0.5_JPRB
  ENDDO
  DO JK=KLEV-1,1,-1
    DO JL=KIDIA,KFDIA
      PHEIGHT(JL,JK) = PHEIGHT(JL,JK+1) + 0.5_JPRB*(PDZ(JL,JK+1)+PDZ(JL,JK))
    ENDDO
  ENDDO
ELSEIF (IHEIGHT == 2) THEN
  DO JL=KIDIA,KFDIA
    ZTEMP = PT(JL,KLEV)*(1._JPRB+1.608_JPRB*PQ(JL,KLEV)/(1._JPRB+PQ(JL,KLEV)))
!-- 67.445 = 2.30259 * Ra (=287.) / RG (=9.80665)
    ZHEIGHT(JL)= 67.387_JPRB *ZTEMP *LOG10( PAPH(JL,KLEV)/ZAP(JL,KLEV) )
    PHEIGHT(JL,KLEV)=ZHEIGHT(JL)
  ENDDO
  DO JK=KLEV-1,1,-1
    DO JL=KIDIA,KFDIA
      ZQH(JL)=0.5_JPRB*(PQ(JL,JK+1)+PQ(JL,JK))
      ZTEMP = PTH(JL,JK+1)*(1._JPRB+1.608_JPRB*ZQH(JL))/(1._JPRB+ZQH(JL))
      ZHEIGHT(JL) = ZHEIGHT(JL) + 67.387_JPRB *ZTEMP *LOG10( ZAP(JL,JK+1)/ZAP(JL,JK) )
      PHEIGHT(JL,JK) = ZHEIGHT(JL)
    ENDDO
  ENDDO
ENDIF


DO JL=KIDIA,KFDIA

!-- store the total optical depths NB: this assumes the default GEMS/MACC aerosol configuration

  PODTO(JL)=PAERTAUI(JL,1)         
  PODSS(JL)=PAERTAUT(JL, 1,1)+PAERTAUT(JL, 2,1)+PAERTAUT(JL, 3,1)
  PODDU(JL)=PAERTAUT(JL, 4,1)+PAERTAUT(JL, 5,1)+PAERTAUT(JL, 6,1)
  PODOM(JL)=PAERTAUT(JL, 7,1)+PAERTAUT(JL, 8,1)
  PODBC(JL)=PAERTAUT(JL, 9,1)+PAERTAUT(JL,10,1)
  IF (LAERNITRATE) THEN
    PODNI(JL)=PAERTAUT(JL,13,1)+PAERTAUT(JL,14,1)
    PODAM(JL)=PAERTAUT(JL,15,1)
  ENDIF
  PODSU(JL)=PAERTAUT(JL,11,1)
  PODTO469(JL)=PAERTAUI(JL,7)         
  PODTO670(JL)=PAERTAUI(JL,11)         
  PODTO865(JL)=PAERTAUI(JL,14)         
  PODTO1240(JL)=PAERTAUI(JL,17)         
  IF (LAERVOL) THEN
    IF (LAERNITRATE) THEN
      PODVFA(JL)=PAERTAUT(JL,16,1)
      PODVSU(JL)=PAERTAUT(JL,17,1)
    ELSE
      PODVFA(JL)=PAERTAUT(JL,13,1)
      PODVSU(JL)=PAERTAUT(JL,14,1)
    ENDIF
  ENDIF
  

!-- store the particulate matters for radius <= 1 um, 2.5 um and 10 um

  IF (LAERNITRATE) THEN
    PAEPM1(JL) = 1.00_JPRB*PAEROK(JL,KLEV,1) + 0.97_JPRB*PAEROK(JL,KLEV,4) &
    &        + 0.60_JPRB*(PAEROK(JL,KLEV,7)+PAEROK(JL,KLEV,8)+PAEROK(JL,KLEV,11)+PAEROK(JL,KLEV,13)+PAEROK(JL,KLEV,15)) &
    &        + 1.00_JPRB*(PAEROK(JL,KLEV,9)+PAEROK(JL,KLEV,10))
    PAEPM1(JL) =PAEPM1(JL) *PRHO(JL,KLEV)

   PAEPM25(JL)= (1.00_JPRB*PAEROK(JL,KLEV,1) + 0.5_JPRB*PAEROK(JL,KLEV,2)) &
    &        + 1.00_JPRB*(PAEROK(JL,KLEV,4)+PAEROK(JL,KLEV,5)) &
    &        + 0.70_JPRB*(PAEROK(JL,KLEV,7)+PAEROK(JL,KLEV,8)+PAEROK(JL,KLEV,11)+PAEROK(JL,KLEV,13)+PAEROK(JL,KLEV,15)) &
    &        + 1.00_JPRB*(PAEROK(JL,KLEV,9)+PAEROK(JL,KLEV,10)) &
    &        + 0.25_JPRB*(PAEROK(JL,KLEV,14))
    PAEPM25(JL)=PAEPM25(JL)*PRHO(JL,KLEV)


    PAEPM10(JL)= 1.00_JPRB*(PAEROK(JL,KLEV,1)+PAEROK(JL,KLEV,2)) &
    &+ 1.00_JPRB*(PAEROK(JL,KLEV,4)+PAEROK(JL,KLEV,5))+0.4_JPRB*PAEROK(JL,KLEV,6) &
    &+ 1.00_JPRB*(PAEROK(JL,KLEV,7)+PAEROK(JL,KLEV,8)+PAEROK(JL,KLEV,11)) &
    &+ 1.00_JPRB*(PAEROK(JL,KLEV,9)+PAEROK(JL,KLEV,10)) &
    &        + 1.00_JPRB*(PAEROK(JL,KLEV,13)+PAEROK(JL,KLEV,14)+PAEROK(JL,KLEV,15))
    PAEPM10(JL)=PAEPM10(JL)*PRHO(JL,KLEV)

  ELSE
    PAEPM1(JL) = 1.00_JPRB*PAEROK(JL,KLEV,1) + 0.97_JPRB*PAEROK(JL,KLEV,4) &
    &        + 0.60_JPRB*(PAEROK(JL,KLEV,7)+PAEROK(JL,KLEV,8)+PAEROK(JL,KLEV,11)) &
    &        + 1.00_JPRB*(PAEROK(JL,KLEV,9)+PAEROK(JL,KLEV,10))
    PAEPM1(JL) =PAEPM1(JL) *PRHO(JL,KLEV)

   PAEPM25(JL)= (1.00_JPRB*PAEROK(JL,KLEV,1) + 0.5_JPRB*PAEROK(JL,KLEV,2)) &
    &        + 1.00_JPRB*(PAEROK(JL,KLEV,4)+PAEROK(JL,KLEV,5)) &
    &        + 0.70_JPRB*(PAEROK(JL,KLEV,7)+PAEROK(JL,KLEV,8)+PAEROK(JL,KLEV,11)) &
    &        + 1.00_JPRB*(PAEROK(JL,KLEV,9)+PAEROK(JL,KLEV,10))
    PAEPM25(JL)=PAEPM25(JL)*PRHO(JL,KLEV)


    PAEPM10(JL)= 1.00_JPRB*(PAEROK(JL,KLEV,1)+PAEROK(JL,KLEV,2)) &
    &        +1.00_JPRB*(PAEROK(JL,KLEV,4)+PAEROK(JL,KLEV,5))+0.4_JPRB*PAEROK(JL,KLEV,6) &
    &        + 1.00_JPRB*(PAEROK(JL,KLEV,7)+PAEROK(JL,KLEV,8)+PAEROK(JL,KLEV,11)) &
    &        + 1.00_JPRB*(PAEROK(JL,KLEV,9)+PAEROK(JL,KLEV,10))
    PAEPM10(JL)=PAEPM10(JL)*PRHO(JL,KLEV)
  ENDIF
ENDDO

! Watch out the optical properties for this inversion below from optical thickness to mmr might not be 
! correct anymore

! BEN
IF (KWHAT == 2) THEN 
!-- inputs PCAERO are optical thicknesses at 0.55 microns. From those
! get aerosol mass in kg/kg

!-- define RH index from "clear-sky" (not yet!) relative humidity
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      DO JTAB=1,12
        IF (PRHCL(JL,JK)*100. > RRHTAB(JTAB)) THEN
          IRH(JL,JK)=JTAB
        ENDIF
      ENDDO
    ENDDO
  ENDDO

  PAERTAUI(KIDIA:KFDIA,:)=0._JPRB
  PAEROMGI(KIDIA:KFDIA,:)=0._JPRB
  PAERASYI(KIDIA:KFDIA,:)=0._JPRB
  PAERTAUA(KIDIA:KFDIA,:)=0._JPRB
  IWAVL=KTWAVL(1)

  DO JAER=1,KACTAERO
    PAERMSST(KIDIA:KFDIA,JAER)=0._JPRB
    PAERTAUT(KIDIA:KFDIA,JAER,:)=0._JPRB
    PAERTAUB(KIDIA:KFDIA,JAER,:)=0._JPRB

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        
        ITYP=INAER(JAER)/10
        IBIN=INAER(JAER)-ITYP*10
!-- ITYP is the aerosol type 1:SS,   2:DD,   3:OM,   4:BC,   5:SU,   6:VOL     
!   IBIN is the bin index: 1-3:SS, 1-3:DD,   1:OM
        IIRH=IRH(JL,JK)
        IF (ITYP == 3 .AND. IBIN == 2) IIRH=IEFRH
        IF (ITYP == 1) THEN
          ZALF(JAER)=ALF_SS( IIRH ,IWAVL,IBIN)
        ELSEIF (ITYP == 2) THEN
          ZALF(JAER)=ALF_DD(IBIN,IWAVL)
        ELSEIF (ITYP == 3) THEN
          ZALF(JAER)=ALF_OM( IIRH ,IWAVL)
        ELSEIF (ITYP == 4) THEN
          ZALF(JAER)=ALF_BC(IWAVL)
        ELSEIF (ITYP == 5 .OR. ITYP == 9) THEN
          ZALF(JAER)=ALF_SU( IIRH ,IWAVL)
          IF (IBIN == 2) THEN
            ZALF(JAER)=0._JPRB
          ENDIF
        ELSEIF (LAERNITRATE .AND. ITYP == 6) THEN
          ZALF(JAER)=ALF_NI(IIRH ,IWAVL,IBIN)
        ELSEIF (LAERNITRATE .AND. ITYP == 7) THEN
          ZALF(JAER)=ALF_AM(IIRH ,IWAVL)
        ELSEIF (ITYP ==8) THEN
          IF (NVOLOPTP == 1) THEN
!-- use sulphate optical properties at 20% RH
            IIRH=IEFRH
            ZALF(JAER)=ALF_SU( IIRH ,IWAVL)
          ELSEIF (NVOLOPTP == 2) THEN
!-- use black carbon optical properties
            ZALF(JAER)=ALF_BC(IWAVL)
          ELSEIF (NVOLOPTP == 3) THEN
!-- use dust for 0.9-20 um bin
            ZALF(JAER)=ALF_DD(3,IWAVL)
          ENDIF
        ELSEIF (ITYP == 8) THEN
          ZALF(JAER)=0._JPRB
        ENDIF

        PAERMSS(JL,JK,JAER)=0._JPRB

        PAERTAU(JL,JK,JAER)=PCAERO(JL,JK,JAER)
        PAERTAUT(JL,JAER,1)=PAERTAUT(JL,JAER,1)+PAERTAU(JL,JK,JAER)
        
        IF (ZALF(JAER) /= 0.0_JPRB .OR. ZDP(JL,JK) /=0.0_JPRB ) THEN 
          IF (ITYP == 1) THEN
            ZFAC=RSSDENS_RHTAB(1)/RSSDENS_RHTAB(9)/(RSSGROWTH_RHTAB(9)**3._JPRB) 
            PAERMSS(JL,JK,JAER)=PAERTAU(JL,JK,JAER)*ZFAC*RG/(ZDP(JL,JK)*ZALF(JAER)*1000._JPRB)
          ELSE
            PAERMSS(JL,JK,JAER)=PAERTAU(JL,JK,JAER)*RG/(ZDP(JL,JK)*ZALF(JAER)*1000._JPRB)
          ENDIF
        ENDIF

        PAERMSST(JL,JAER)  =PAERMSST(JL,JAER)+PAERMSS(JL,JK,JAER)
      ENDDO
    ENDDO
    DO JL=KIDIA,KFDIA
      PAERTAUI(JL,1)=PAERTAUI(JL,1)+PAERTAUT(JL,JAER,1)
      PAERTAUA(JL,1)=0._JPRB
    ENDDO
  ENDDO
ENDIF

!-----------------------------------------------------------------------

!*         2.     LIDAR SIGNAL SIMULATIONS AT 355, 532 and 1064 nm
!                 ------------------------------------------------

DO JK=0,KLEV
  DO JL=KIDIA,KFDIA
    PLISIS(JL,1:NWLID,JK)=0._JPRB
    PLISIT(JL,1:NWLID,JK)=0._JPRB
  ENDDO
ENDDO

IF (LAERLISI) THEN
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZCO2(JL,JK)=5.014E-06_JPRB
      ZCLD(JL,JK)=0._JPRB
      ZNO2(JL,JK)=1.E-07_JPRB
    ENDDO
  ENDDO

  CALL AER_LIDSIM &
    &( YDEAERATM,YDML_PHY_AER,YGFL, &
    &  KIDIA , KFDIA, KLON, KLEV, KACTAERO, &
    &  PAEROK, PAPH , ZAP , ZCO2, ZCLD    , &
    &  ZDP   , PDZ  , ZNO2, PO3 , PRHCL   , PT , &
    &  PLISIS, PLISIT &
    &)     

ENDIF

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AER_BDGTMSS',1,ZHOOK_HANDLE)
END SUBROUTINE AER_BDGTMSS

