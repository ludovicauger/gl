SUBROUTINE ENDPOS(KPROMA,KST,KND,KFPDYN,CDCONF,KOPLEV,PXLEV,&
 &PUT0  ,PVT0  ,PTT0  ,PQT0  ,PLT0  ,PIT0  ,PSVT0,PAT0 ,PO3T0,PDEP0,PWVEL0,&
 &POROG ,PSPT0 ,&
 &PTS0  ,PITS0 ,PSD0  ,PTXI  ,PTNI  ,PSW0  ,PSF0 ,PHV0 ,PSR0 ,PTCLS,PRHCLS,&
 &PTR0  ,PHUXI ,PHUNI ,&
 &PCFIS ,PCLSM ,PCVEG ,PCIVE ,PCARG,PCD2 ,PCSAB,&
 &PGM   ,&
 &PFP)

!**** *ENDPOS* - End of post-processing

!     PURPOSE.
!     --------
!       Post-processing calculations after horizontal interpolations of 
!        model fields ; used to compute fields on surface-dependent levels
!        (height, eta levels or PBL physico-dynamic fields)

!**   INTERFACE.
!     ----------
!        *CALL* *ENDPOS(...)

!        EXPLICIT ARGUMENTS :
!        --------------------
!        KPROMA    : horizontal dimension
!        KST    : starting index of work
!        KND     : depth of work
!        KFPDYN    : Number of fields in output array
!        CDCONF    : Configuration of work : 'Z' = height levels ; 'E' = eta levels
!        KOPLEV    : number of post-processing levels
!        PXLEV     : array containing the pp levels (heights or eta indexes)
!   --  horizontally interpolated model variables ---
!        PUT0      : zonal wind
!        PVT0      : meridional wind
!        PTT0      : temperature 
!        PQT0      : humidity
!        PLT0      : liquid water
!        PIT0      : snow
!        PSVT0     : passiv scalars
!        PSPT0     : surface pressure
!        PAT0      : cloud fraction
!        PO3T0     : ozone mixing ratio
!        PDEP0     : n.-h. pressure departure
!        PWVEL0    : true vertical velocity w at half levels
!        POROG     : surface geopotential
!        PTS0      : output surface temperature
!        PITS0     : interpolated surface temperature
!        PSD0      : output snow depth
!        PTXI      : increment (Tx-Tcls)
!        PTNI      : increment (Tn-Tcls)
!        PSW0      : output surface water content
!        PSF0      : output surface frost
!        PHV0      : output resistance to evapotranspiration
!        PSR0      : output model dynamical roughness length times g
!        PTCLS     : interpolated cls temperature
!        PRHCLS    : interpolated cls relative moisture
!        PTR0      : output model thermal roughness length times g
!        PHUXI     : increment (HUx-HUcls)
!        PHUNI     : increment (HUn-HUcls)
!        PCFIS     : output orography
!        PCLSM     : output land-sea mask
!        PCVEG     : climatology percentage of vegetation
!        PCIVE     : climatology index of vegetation
!        PCARG     : climatology percentage of silt
!        PCD2      : climatology soild depth
!        PCSAB     : climatology percentage of sand
!        PGM       : map factor
!        PFP       : output fields array

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!          GPPRE   - compute full level pressures
!          CTSTAR  - compute T*
!          GPRCP   - compute R, Cp & Kappa
!          GPTET   - compute potential temperature
!          PPTHPW  - compute wet bulb potential temperature
!          GPEPT   - compute equivalent potential temperature
!          APACHE  - vertical interpolations

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-11-13 R. El Khatib (pp of equivalent pot. temperature)
!        Modified : 99-05-06 D.Dent       (support for log surface pressure) 
!    R. El Khatib : 99-10-25 More flexibility for Ps/Log(Ps), LFPRH100
!    R. El Khatib : 00-08-01 Rewritten from horizontally interpolated fields
!       D. Dent   : 00-04-12 Support for computation of Montgomery geopotential
!       N. Wedi   : 01-11-08 Correct fullpos extrapolation
!    R. El Khatib : 01-01-05 Gusts+ iso t=0 + iso t'w=0 + plug-in FPCICA instead of FPCAPE
!    R. El Khatib : 01-06-14 iso t=0 + iso t'w=0 with vertical profile over interpolated
!                   surf. Ts (+ alt. correction)
!       F. Vana   : 02-07-04 Virtual potential temperature
!    R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-04-07 ICAO fields moved from POS to here ; iso -10.
!    R. El Khatib : 03-08-13 gfl
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!    R. El Khatib : 03-08-27 computation of wetpoints up to 300 hpa only.
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSVX2
USE YOMDIM   , ONLY : NFLEVG
USE YOMFPC   , ONLY : NFPCLI   ,LFPRH100 ,FPBL     ,LFPQ     ,NFPCAPE
USE YOMFPG   , ONLY : FPVALH   ,FPVBH    ,NFPLEV
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMGEM   , ONLY : VAH      ,VBH
USE YOMSTA   , ONLY : RDTDZ1   ,NLEXTRAP ,STPRE
USE YOMCST   , ONLY : RG       ,RATM     ,RTT
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMAFN   , ONLY : TFP_SP   ,TFP_LNSP ,TFP_U    ,TFP_V    ,TFP_T    ,&
           &TFP_Z    ,TFP_Q    ,TFP_W    ,TFP_S    ,TFP_CLF  ,TFP_O3MX ,&
           &TFP_HU   ,TFP_TH   ,TFP_THPW ,TFP_ETH  ,TFP_WND  ,TFP_P    ,&
           &TFP_PD   ,TFP_VD   ,TFP_VW   ,TFP_GFL  ,TFP_FUA  ,TFP_WWS  ,&
           &TFP_UCLS ,TFP_VCLS ,TFP_TCLS ,TFP_QCLS ,TFP_RCLS ,TFP_FCLS ,&
           &TFP_UGST ,TFP_VGST ,TFP_FGST ,TFP_PT0B ,TFP_HT0B ,TFP_HTPW ,&
           &TFP_CAPE ,TFP_CIEN ,TFP_TX   ,TFP_TN   ,TFP_HUX  ,TFP_HUN  ,&
           &TFP_UJET ,TFP_VJET ,TFP_PJET ,TFP_PCAO ,TFP_TCAO ,TFP_IET  ,&
           &TFP_PT1B ,TFP_HT1B ,TFP_DYNDS
USE YOM_YGFL , ONLY : NGFL_EXT
IMPLICIT NONE

!     ==== Dummy variables  ===

CHARACTER*1, INTENT(IN) :: CDCONF

INTEGER_M, INTENT(IN) :: KST, KND, KPROMA, KOPLEV, KFPDYN

REAL_B, INTENT(IN) :: PXLEV(KOPLEV)

REAL_B, INTENT(IN) :: PUT0  (KPROMA,NFLEVG), PVT0  (KPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PTT0  (KPROMA,NFLEVG), PQT0  (KPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PLT0  (KPROMA,NFLEVG), PIT0  (KPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PAT0  (KPROMA,NFLEVG), PO3T0 (KPROMA,NFLEVG)
REAL_B, INTENT(IN) :: PDEP0 (KPROMA,NFLEVG), PWVEL0(KPROMA,0:NFLEVG)
REAL_B, INTENT(IN) :: PSVT0 (KPROMA,NFLEVG,NGFL_EXT)
REAL_B, INTENT(IN) :: POROG (KPROMA)
REAL_B, INTENT(INOUT) :: PSPT0 (KPROMA)

REAL_B, INTENT(IN) :: PTS0  (KPROMA), PITS0(KPROMA), PSD0 (KPROMA)
REAL_B, INTENT(IN) :: PSF0  (KPROMA), PHV0 (KPROMA), PSR0 (KPROMA)
REAL_B, INTENT(IN) :: PSW0  (KPROMA), PTXI (KPROMA), PTNI (KPROMA)
REAL_B, INTENT(IN) :: PHUXI (KPROMA), PHUNI(KPROMA)
REAL_B, INTENT(IN) :: PCFIS (KPROMA), PCLSM(KPROMA)
REAL_B, INTENT(IN) :: PCARG (KPROMA), PCD2 (KPROMA), PCSAB(KPROMA)
REAL_B, INTENT(IN) :: PCVEG (KPROMA), PCIVE(KPROMA), PTCLS(KPROMA)
REAL_B, INTENT(IN) :: PRHCLS(KPROMA), PTR0 (KPROMA)

REAL_B, INTENT(IN) :: PGM(KPROMA)

REAL_B, INTENT(OUT) :: PFP(KPROMA,KFPDYN)

!     ==== Local variables  ===

REAL_B, PARAMETER :: PPROOF=30000._JPRB

REAL_B :: ZTSI  (KPROMA) ! interpolated surface temperature without altitude correction
REAL_B :: ZTSA  (KPROMA) ! interpolated surface temperature WITH altitude correction
REAL_B :: ZTSO  (KPROMA) ! output surface temperature
REAL_B :: ZTSEA (KPROMA) ! sea surface temperature
REAL_B :: ZTSC  (KPROMA) ! useless
REAL_B :: ZOOROG(KPROMA) ! output orography
REAL_B :: Z1SGM (KPROMA) ! Reverse of map factor

REAL_B :: ZIPRESH(KPROMA,0:NFLEVG) ! half level pressures above interpolated orography
REAL_B :: ZIPRESF(KPROMA,NFLEVG)   ! full level pressures above interpolated orography
REAL_B :: ZVDIVPP(KPROMA,KOPLEV)   ! vertical divergence on output full levels
REAL_B :: ZTETAPP(KPROMA,KOPLEV)   ! Teta on output full levels
REAL_B :: ZEPTHPP(KPROMA,KOPLEV)   ! equivalent potential temperature on output full levels
REAL_B :: ZIBETPP(KPROMA,KOPLEV)   ! virtual potential temperature on output full levels
REAL_B :: ZTHPWPP(KPROMA,KOPLEV)   ! wet bulb potential temperature on output full levels
REAL_B :: ZKAPP(KPROMA,KOPLEV)     ! Kappa on output full levels
REAL_B :: ZRPP(KPROMA,KOPLEV)      ! R on output full levels
REAL_B :: ZCPPP(KPROMA,KOPLEV)     ! Cp on output full levels
REAL_B :: ZWIND(KPROMA,KOPLEV)     ! Wind velocity on output full levels
REAL_B :: ZDUM(KPROMA,KOPLEV)      ! dummy field on output full levels

! ========== Overdimensionned arrays to prepare for interpolations ========

REAL_B :: ZUT0 (KPROMA,0:NFLEVG), ZVT0 (KPROMA,0:NFLEVG)
REAL_B :: ZTT0 (KPROMA,0:NFLEVG), ZQT0 (KPROMA,0:NFLEVG)
REAL_B :: ZLT0 (KPROMA,0:NFLEVG), ZIT0 (KPROMA,0:NFLEVG)
REAL_B :: ZAT0 (KPROMA,0:NFLEVG), ZO3T0(KPROMA,0:NFLEVG)
REAL_B :: ZDEP0(KPROMA,0:NFLEVG), ZWVEL0(KPROMA,0:NFLEVG)
REAL_B :: ZSVT0(KPROMA,0:NFLEVG,NGFL_EXT)

REAL_B :: ZXLEVG(NFLEVG) ! level indexes
REAL_B :: ZGEOP(KPROMA,KOPLEV) ! geopotentials of the height levels

REAL_B :: ZDTDPHI  ! dT/(g*dz1)
REAL_B :: ZMDTDPHI ! - dT/(g*dz1)
REAL_B :: Z1SG     ! 1/g

INTEGER_M :: JL, JI, JV, ILOC, ILPT, I, ICAPE, IPOL, IPOL2, IMAXLEV, ITOP

LOGICAL :: LLPBL ! to activate PBL computation
LOGICAL :: LLICV ! to activate the computation of CAPE & CIEN
REAL_B :: ZQCLS(KPROMA) ! Q of pbl
REAL_B :: ZRHCLS(KPROMA)! RH of pbl
REAL_B :: ZTCLS(KPROMA) ! T of pbl
REAL_B :: ZUCLS(KPROMA) ! U of pbl
REAL_B :: ZVCLS(KPROMA) ! V of pbl
REAL_B :: ZFCLS(KPROMA) ! wind velocity of pbl
REAL_B :: ZPCLS(KPROMA) ! pressure of pbl
REAL_B :: ZCAPE(KPROMA) ! CAPE
REAL_B :: ZCIN(KPROMA)  ! CIN
REAL_B :: ZUGST(KPROMA) ! U of gusts
REAL_B :: ZVGST(KPROMA) ! V of gusts
REAL_B :: ZFGST(KPROMA) ! gusts

REAL_B :: ZPT0B(KPROMA) ! Pressure of iso-T=0 Celsius, from bottom
REAL_B :: ZHT0B(KPROMA) ! height of iso-T=0 Celsius, from bottom
REAL_B :: ZPT1B(KPROMA) ! Pressure of iso-T=-10 Celsius, from bottom
REAL_B :: ZHT1B(KPROMA) ! height of iso-T=-10 Celsius, from bottom
REAL_B :: ZHTPW(KPROMA) ! height of iso-T'w=0 Celsius, from bottom
REAL_B :: ZUJET(KPROMA) ! ICAO jet - U momentum
REAL_B :: ZVJET(KPROMA) ! ICAO jet - V momentum
REAL_B :: ZPJET(KPROMA) ! ICAO jet - pressure
REAL_B :: ZPICAO(KPROMA)! ICAO tropopause - pressure
REAL_B :: ZTICAO(KPROMA)! ICAO tropopause - temperature
REAL_B :: ZTMIN(KPROMA) ! Tcls min
REAL_B :: ZTMAX(KPROMA) ! Tcls max
REAL_B :: ZHUMIN(KPROMA)! Hu cls min
REAL_B :: ZHUMAX(KPROMA)! Hu cls max

! ========== APACHE-related local variables ========

LOGICAL :: LLNIVP  ! output pressure levels are given in input 
LOGICAL :: LLWFULL ! to compute w at full levels
LOGICAL :: LLWHALF ! to compute w at half levels
LOGICAL :: LLGEOP  ! to compute geopotential
LOGICAL :: LLNHPD  ! to compute pressure departuer (NH)
LOGICAL :: LLHUM   ! to compute specific moisture
LOGICAL :: LLWAT   ! to compute liquid water
LOGICAL :: LLICE   ! to compute ice
LOGICAL :: LLCFR   ! to compute cloud fraction
LOGICAL :: LLO3    ! to compute ozone mixing ratio
LOGICAL :: LLSPCH  ! to interpolate Q rather than Hu
REAL_B :: ZSPP(KPROMA)                      ! surface pressure
REAL_B :: ZLNSP(KPROMA)                     ! Ln of surface pressure
REAL_B :: ZWSPP(KPROMA)                     ! surface true vertical velocity
REAL_B :: ZPREPP(KPROMA,MAX(NFLEVG,KOPLEV)) ! upper air pressure
REAL_B :: ZUPP(KPROMA,MAX(NFLEVG,KOPLEV))   ! U
REAL_B :: ZVPP(KPROMA,MAX(NFLEVG,KOPLEV))   ! V
REAL_B :: ZTPP(KPROMA,MAX(NFLEVG,KOPLEV))   ! T
REAL_B :: ZQPP(KPROMA,MAX(NFLEVG,KOPLEV))   ! Q
REAL_B :: ZLPP(KPROMA,MAX(NFLEVG,KOPLEV))   ! Liquid water
REAL_B :: ZIPP(KPROMA,MAX(NFLEVG,KOPLEV))   ! Ice
REAL_B :: ZAPP(KPROMA,MAX(NFLEVG,KOPLEV))   ! Cloud fraction
REAL_B :: ZO3PP(KPROMA,MAX(NFLEVG,KOPLEV))  ! Ozone mixing ratio
REAL_B :: ZHUPP(KPROMA,MAX(NFLEVG,KOPLEV))  ! Hu
REAL_B :: ZPHIPP(KPROMA,MAX(NFLEVG,KOPLEV)) ! geopotential
REAL_B :: ZPEORG(KPROMA,MAX(NFLEVG,KOPLEV)) ! pressures of data origin
REAL_B :: ZPDEPP(KPROMA,MAX(NFLEVG,KOPLEV)) ! NH pressure departure
REAL_B :: ZWFPP(KPROMA,MAX(NFLEVG,KOPLEV))  ! w full levels
REAL_B :: ZTPWPP(KPROMA,MAX(NFLEVG,KOPLEV)) ! T'w
REAL_B :: ZSVPP(KPROMA,MAX(NFLEVG,KOPLEV),NGFL_EXT) ! passive scalars
REAL_B, ALLOCATABLE :: ZWHPP2(:,:,:) ! w half levels
REAL_B, ALLOCATABLE :: ZPREH2(:,:,:) ! half levels pressures
! (.,JLEV,0) : half level above full level JLEV
! (.,JLEV,1) : half level below full level JLEV
REAL_B :: ZVAH(0:KOPLEV), ZVBH(0:KOPLEV) ! Useless once LLNIVP=.T.

! ========== More local logical ========

LOGICAL :: LL_CLF   ! Cloud fraction
LOGICAL :: LL_ETH   ! equivalent potential temperature
LOGICAL :: LL_IET   ! virtual potential temperature
LOGICAL :: LL_O3MX  ! Ozone mixing ratio
LOGICAL :: LL_PD    ! NH pressure departure
LOGICAL :: LL_Q     ! Specific humidity
LOGICAL :: LL_HU    ! Relative humidity
LOGICAL :: LL_S     ! Solid water (Ice)
LOGICAL :: LL_TH    ! Potential temperature
LOGICAL :: LL_THPW  ! Wet bulb potential temperature
LOGICAL :: LL_VD    ! Vertical divergence
LOGICAL :: LL_VW    ! True vertical velocity
LOGICAL :: LL_WND   ! wind speed
LOGICAL :: LL_WWS   ! surface true vertical velocity
LOGICAL :: LL_W     ! liquid water
LOGICAL :: LL_Z     ! Geopotential
LOGICAL :: LL_GFL(NGFL_EXT) ! Passive scalars
LOGICAL :: LL_PT0B  ! Pressure of iso-T=0 Celsius, from bottom
LOGICAL :: LL_HT0B  ! height of iso-T=0 Celsius, from bottom
LOGICAL :: LL_PT1B  ! Pressure of iso-T=-10 Celsius, from bottom
LOGICAL :: LL_HT1B  ! height of iso-T=-10 Celsius, from bottom
LOGICAL :: LL_HTPW  ! height of iso-T'w=0 Celsius, from bottom
LOGICAL :: LL_UJET  ! ICAO U component of the jet
LOGICAL :: LL_VJET  ! ICAO V component of the jet
LOGICAL :: LL_PJET  ! ICAO pressure at jet level
LOGICAL :: LL_PCAO  ! ICAO tropopause pressure
LOGICAL :: LL_TCAO  ! ICAO tropopause temperature

LOGICAL :: LLTOP, LLAERO
REAL_B  :: ZXTEMP

!     ------------------------------------------------------------------

!*       0.    PREPARATIONS 
!              ------------

LL_CLF  = QFPTYPE%LL(TFP_CLF%ICOD)
LL_ETH  = QFPTYPE%LL(TFP_ETH%ICOD)
LL_IET  = QFPTYPE%LL(TFP_IET%ICOD)
LL_O3MX = QFPTYPE%LL(TFP_O3MX%ICOD)
LL_PD   = QFPTYPE%LL(TFP_PD%ICOD)
LL_Q    = QFPTYPE%LL(TFP_Q%ICOD)
LL_HU   = QFPTYPE%LL(TFP_HU%ICOD)
LL_S    = QFPTYPE%LL(TFP_S%ICOD)
LL_TH   = QFPTYPE%LL(TFP_TH%ICOD)
LL_THPW = QFPTYPE%LL(TFP_THPW%ICOD)
LL_VD   = QFPTYPE%LL(TFP_VD%ICOD)
LL_VW   = QFPTYPE%LL(TFP_VW%ICOD)
LL_WND  = QFPTYPE%LL(TFP_WND%ICOD)
LL_WWS  = QFPTYPE%LL(TFP_WWS%ICOD)
LL_W    = QFPTYPE%LL(TFP_W%ICOD)
LL_Z    = QFPTYPE%LL(TFP_Z%ICOD)
DO JV=1,NGFL_EXT
  LL_GFL(JV)=QFPTYPE%LL(TFP_GFL(JV)%ICOD)
ENDDO

LL_PT0B = QFPTYPE%LL(TFP_PT0B%ICOD)
LL_HT0B = QFPTYPE%LL(TFP_HT0B%ICOD)
LL_PT1B = QFPTYPE%LL(TFP_PT1B%ICOD)
LL_HT1B = QFPTYPE%LL(TFP_HT1B%ICOD)
LL_HTPW = QFPTYPE%LL(TFP_HTPW%ICOD)
LL_UJET = QFPTYPE%LL(TFP_UJET%ICOD)
LL_VJET = QFPTYPE%LL(TFP_VJET%ICOD)
LL_PJET = QFPTYPE%LL(TFP_PJET%ICOD)
LL_PCAO = QFPTYPE%LL(TFP_PCAO%ICOD)
LL_TCAO = QFPTYPE%LL(TFP_TCAO%ICOD)

LLICV = QFPTYPE%LL(TFP_CAPE%ICOD) .OR. QFPTYPE%LL(TFP_CIEN%ICOD)

LLPBL = QFPTYPE%LL(TFP_UCLS%ICOD) .OR. QFPTYPE%LL(TFP_VCLS%ICOD)&
 & .OR. QFPTYPE%LL(TFP_TCLS%ICOD) .OR. QFPTYPE%LL(TFP_QCLS%ICOD)&
 & .OR. QFPTYPE%LL(TFP_RCLS%ICOD) .OR. QFPTYPE%LL(TFP_FCLS%ICOD)&
 & .OR. QFPTYPE%LL(TFP_TX%ICOD)   .OR. QFPTYPE%LL(TFP_TN%ICOD)&
 & .OR. QFPTYPE%LL(TFP_HUX%ICOD)  .OR. QFPTYPE%LL(TFP_HUN%ICOD)&
 & .OR. QFPTYPE%LL(TFP_UGST%ICOD) .OR. QFPTYPE%LL(TFP_VGST%ICOD)&
 & .OR. QFPTYPE%LL(TFP_FGST%ICOD) .OR. (LLICV .AND. NFPCAPE >= 3)

LLAERO = LL_UJET .OR. LL_VJET .OR. LL_PJET .OR. LL_PCAO .OR. LL_TCAO

Z1SG=_ONE_/RG
ZDTDPHI=RDTDZ1/RG
ZMDTDPHI=-ZDTDPHI

IMAXLEV=MAX(NFLEVG,KOPLEV)

DO JI=KST,KND
  Z1SGM(JI)=_ONE_/PGM(JI)
ENDDO


!*       1.    SET OUTPUT OROGRAPHY AND SURFACE TEMPERATURES 
!              ---------------------------------------------

SELECT CASE (NFPCLI)
  CASE (0)
    DO JI=KST, KND
      ZOOROG(JI)=POROG(JI)
    ENDDO
  CASE DEFAULT
    DO JI=KST, KND
      ZOOROG(JI)=PCFIS(JI)
    ENDDO
END SELECT

SELECT CASE (LMPHYS)
  CASE (.TRUE.)
    DO JI=KST, KND
      ZTSI(JI)=PITS0(JI)
      ZTSO(JI)=PTS0(JI)
    ENDDO
  CASE DEFAULT
!   Compute T* :
    DO JI=KST, KND
      ZIPRESH(JI,NFLEVG)=PSPT0(JI)
    ENDDO
    CALL GPPRE(KPROMA,KST,KND,NFLEVG,VAH,VBH,ZIPRESH,ZIPRESF)
    CALL CTSTAR(KPROMA,KST,KND,PTT0(1,NLEXTRAP),ZIPRESH(1,NFLEVG), &
     & ZIPRESF(1,NLEXTRAP),POROG,ZTSI,ZTSEA)
    DO JI=KST, KND
      ZTSO(JI)=ZTSI(JI)+ZDTDPHI*(ZOOROG(JI)-POROG(JI))
    ENDDO
END SELECT

DO JI=KST, KND
  ZTSA(JI)=ZTSI(JI)+ZDTDPHI*(ZOOROG(JI)-POROG(JI))
ENDDO

!*       2.    PREPARE FOR VERTICAL EXTRAPOLATIONS AT TOP + PREINITIALIZATIONS 
!              ---------------------------------------------------------------

DO JL=1, NFLEVG
  DO JI=KST, KND
    ZUT0(JI,JL)=PUT0(JI,JL)*PGM(JI)
    ZVT0(JI,JL)=PVT0(JI,JL)*PGM(JI)
    ZTT0(JI,JL)=PTT0(JI,JL)
    SELECT CASE (TFP_Q%ILMOD)
      CASE (1:)
        ZQT0(JI,JL)=PQT0(JI,JL)
      CASE DEFAULT
         ZQT0(JI,JL)=_ZERO_
    END SELECT
    SELECT CASE (TFP_W%ILMOD)
      CASE (1:)
        ZLT0(JI,JL)=PLT0(JI,JL)
      CASE DEFAULT
        ZLT0(JI,JL)=_ZERO_
    END SELECT 
    SELECT CASE (TFP_S%ILMOD)
      CASE (1:)
        ZIT0(JI,JL)=PIT0(JI,JL)
      CASE DEFAULT
        ZIT0(JI,JL)=_ZERO_
    END SELECT
    SELECT CASE (TFP_CLF%ILMOD)
      CASE (1:)
        ZAT0(JI,JL)=PAT0(JI,JL)        
      CASE DEFAULT
        ZAT0(JI,JL)=_ZERO_ 
    END SELECT
    SELECT CASE (TFP_O3MX%ILMOD)
      CASE (1:)
        ZO3T0(JI,JL)=PO3T0(JI,JL)
      CASE DEFAULT
        ZO3T0(JI,JL)=_ZERO_
    END SELECT
    SELECT CASE (TFP_PD%ILMOD)
      CASE (1:)
        ZDEP0(JI,JL)=PDEP0(JI,JL) 
      CASE DEFAULT
        ZDEP0(JI,JL)=_ZERO_
    END SELECT
    SELECT CASE (TFP_VW%ILMOD)
      CASE (1:) 
        ZWVEL0(JI,JL)=PWVEL0(JI,JL)
      CASE DEFAULT
        ZWVEL0(JI,JL)=_ZERO_
    END SELECT
  ENDDO
ENDDO
 
DO JI=KST, KND
  SELECT CASE (TFP_WWS%ILMOD)
    CASE (1:) 
      ZWVEL0(JI,0)=PWVEL0(JI,0)
    CASE DEFAULT
      ZWVEL0(JI,0)=_ZERO_
  END SELECT
ENDDO

DO JV=1,NGFL_EXT
  DO JL=1, NFLEVG
    DO JI=KST, KND
      ZSVT0(JI,JL,JV)=PSVT0(JI,JL,JV)
    ENDDO
  ENDDO
ENDDO

!*       3.    SURFACE & PBL POST-PROCESSING 
!              -----------------------------

CALL FPPS(KPROMA,KST,KND,1,POROG,ZOOROG,ZTT0(1,1),ZQT0(1,1),ZIT0(1,1), &
 & ZLT0(1,1),PSPT0,ZTSI,ZSPP)

DO JI=KST,KND
  ZLNSP(JI)=LOG(ZSPP(JI))
ENDDO

IF (LL_WWS.OR.LLPBL.OR.LLICV) THEN

  LLNIVP=.TRUE.
  LLSPCH=LFPQ

  LLWHALF=LL_WWS
  LLWFULL=.FALSE.
  LLGEOP=.FALSE.
  LLNHPD=.FALSE.
  LLHUM=.TRUE. !actually useless
  LLWAT=LLPBL.OR.LLICV
  LLICE=LLPBL.OR.LLICV
  LLCFR=.FALSE.
  LLO3=.FALSE.

  ALLOCATE(ZWHPP2(KPROMA,NFLEVG,0:1))
  ALLOCATE(ZPREH2(KPROMA,NFLEVG,0:1))
  DO JL=1,NFLEVG
    ZXLEVG(JL)=REAL(JL,JPRB)
  ENDDO
  CALL PPLETA(KPROMA,KST,KND,NFLEVG,NFLEVG,ZXLEVG,VAH,VBH,ZSPP,ZPREPP, &
   & ZPREH2(1,1,0),ZPREH2(1,1,1))

  CALL APACHE(LLNIVP,KPROMA,KST,KND,NFLEVG,NFLEVG,ZTT0,ZQT0,ZUT0,ZVT0,PSPT0, &
   & POROG,VAH,VBH,ZLT0,ZIT0,ZAT0,ZO3T0,ZDEP0,ZWVEL0,LLNHPD,LLWHALF,LLWFULL, &
   & LLHUM,LLWAT,LLICE,LLCFR,LLO3,ZTPP,ZQPP,ZUPP,ZVPP,ZSPP,ZOOROG,VAH,VBH,   &
   & ZLPP,ZIPP,ZAPP,ZO3PP,ZPDEPP,ZWHPP2,ZWFPP,ZPHIPP,ZHUPP,ZPEORG,LLGEOP,    &
   & ZPREPP,ZPREH2,ZTSI,ZTSO,ZTSC,FPBL,RATM,LLSPCH,ZMDTDPHI)

  SELECT CASE (LL_WWS)
    CASE (.TRUE.)
      DO JI=KST, KND
        ZWSPP(JI)=ZWHPP2(JI,NFLEVG,1)
      ENDDO
  END SELECT

  DEALLOCATE(ZWHPP2)
  DEALLOCATE(ZPREH2)

  IF (LLPBL) THEN
    CALL FPACHMT(KPROMA,KST,KND,NFLEVG,ZOOROG,ZTPP,ZQPP,ZIPP,ZLPP,ZUPP,ZVPP,  &
     & ZSPP,PCLSM,PTS0,PSR0,PTR0,PCVEG,PCARG,PCD2,PCIVE,PCSAB,PSD0,PSW0,PSF0, &
     & PHV0,ZQCLS,ZRHCLS,ZTCLS,ZUCLS,ZVCLS,ZFCLS,ZUGST,ZVGST,ZFGST,ZPCLS,     &
     & 'FPACHMT')
  ENDIF
  IF (LLICV) THEN
    SELECT CASE (NFPCAPE)
      CASE (4)
        ICAPE=3
        CALL FPCICA(KST,KND,KPROMA,NFLEVG,ICAPE,PTCLS,ZPCLS,PRHCLS,ZTPP, &
         & ZPREPP,ZQPP,ZCAPE,ZCIN)
      CASE DEFAULT 
        ICAPE=NFPCAPE
        CALL FPCICA(KST,KND,KPROMA,NFLEVG,ICAPE,ZTCLS,ZPCLS,ZRHCLS,ZTPP, &
         & ZPREPP,ZQPP,ZCAPE,ZCIN)
    END SELECT
  ENDIF

ENDIF

IF (LL_PT0B.OR.LL_HT0B.OR.LL_HTPW.OR.LLAERO.OR.LL_PT1B.OR.LL_HT1B) THEN

  LLNIVP=.TRUE.
  LLSPCH=LFPQ

  LLWHALF=.FALSE.
  LLWFULL=.FALSE.
  LLGEOP=.TRUE.
  LLNHPD=.FALSE.
  LLHUM=.TRUE. !actually useless
  LLWAT=LL_HTPW
  LLICE=LL_HTPW
  LLCFR=.FALSE.
  LLO3=.FALSE.

  ALLOCATE(ZWHPP2(KPROMA,NFLEVG,0:1))
  ALLOCATE(ZPREH2(KPROMA,NFLEVG,0:1))
  DO JL=1,NFLEVG
    ZXLEVG(JL)=REAL(JL,JPRB)
  ENDDO
  CALL PPLETA(KPROMA,KST,KND,NFLEVG,NFLEVG,ZXLEVG,VAH,VBH,ZSPP,ZPREPP, &
   & ZPREH2(1,1,0),ZPREH2(1,1,1))

  CALL APACHE(LLNIVP,KPROMA,KST,KND,NFLEVG,NFLEVG,ZTT0,ZQT0,ZUT0,ZVT0,PSPT0, &
   & POROG,VAH,VBH,ZLT0,ZIT0,ZAT0,ZO3T0,ZDEP0,ZWVEL0,LLNHPD,LLWHALF,LLWFULL, &
   & LLHUM,LLWAT,LLICE,LLCFR,LLO3,ZTPP,ZQPP,ZUPP,ZVPP,ZSPP,ZOOROG,VAH,VBH,   &
   & ZLPP,ZIPP,ZAPP,ZO3PP,ZPDEPP,ZWHPP2,ZWFPP,ZPHIPP,ZHUPP,ZPEORG,LLGEOP,    &
   & ZPREPP,ZPREH2,ZTSI,ZTSA,ZTSC,FPBL,RATM,LLSPCH,ZMDTDPHI)

  DEALLOCATE(ZWHPP2)
  DEALLOCATE(ZPREH2)

  IF (LL_PT0B .OR. LL_HT0B) THEN
    LLTOP=.FALSE.
    ZXTEMP=RTT
    CALL PPLTEMP(KPROMA,KST,KND,NFLEVG,ZPHIPP,ZTPP,ZXTEMP,LLTOP,ZHT0B)
    IF (LL_PT0B) THEN
      CALL FPPS(KPROMA,KST,KND,1,POROG,ZHT0B,ZTT0(1,1),ZQT0(1,1),ZIT0(1,1), &
       & ZLT0(1,1),PSPT0,ZTSI,ZPT0B)
    ENDIF
    IF (LL_HT0B) THEN
!     Convert from geopotentials to meters
      DO JI=KST, KND
        ZHT0B(JI)=ZHT0B(JI)*Z1SG
      ENDDO
    ENDIF
  ENDIF
  IF (LL_PT1B .OR. LL_HT1B) THEN
    LLTOP=.FALSE.
    ZXTEMP=RTT-10._JPRB
    CALL PPLTEMP(KPROMA,KST,KND,NFLEVG,ZPHIPP,ZTPP,ZXTEMP,LLTOP,ZHT1B)
    IF (LL_PT1B) THEN
      CALL FPPS(KPROMA,KST,KND,1,POROG,ZHT1B,ZTT0(1,1),ZQT0(1,1),ZIT0(1,1), &
       & ZLT0(1,1),PSPT0,ZTSI,ZPT1B)
    ENDIF
    IF (LL_HT1B) THEN
!     Convert from geopotentials to meters
      DO JI=KST, KND
        ZHT1B(JI)=ZHT1B(JI)*Z1SG
      ENDDO
    ENDIF
  ENDIF

  IF (LL_HTPW) THEN
    ITOP=1
    DO JL=1,NFLEVG
      IF (STPRE(JL) >= PPROOF) THEN
        ITOP=JL
        EXIT
      ENDIF
    ENDDO
    DO JL=ITOP,NFLEVG
      CALL PPWETPOINT(KST,KND,KPROMA,ZPREPP(1,JL),ZTPP(1,JL),ZQPP(1,JL), &
       & ZLPP(1,JL),ZIPP(1,JL),ZTPWPP(1,JL))
    ENDDO
    DO JL=1,ITOP-1
      DO JI=KST, KND
        ZTPWPP(JI,JL)=ZTPWPP(JI,ITOP)
      ENDDO
    ENDDO
    LLTOP=.FALSE.
    ZXTEMP=RTT
    CALL PPLTEMP(KPROMA,KST,KND,NFLEVG,ZPHIPP,ZTPWPP,ZXTEMP,LLTOP,ZHTPW)
!   Convert from geopotentials to meters
    DO JI=KST, KND
      ZHTPW(JI)=ZHTPW(JI)*Z1SG
    ENDDO
  ENDIF

  IF (LLAERO) THEN
    IPOL=6
    IPOL2=4
    CALL POAERO(ZPHIPP,ZTPP,ZUPP,ZVPP,ZPICAO,ZTICAO,ZUJET,ZVJET,ZPJET,ZPREPP, &
     & KPROMA,KST,KND,NFLEVG,IPOL,IPOL2)
  ENDIF

ENDIF

IF (QFPTYPE%LL(TFP_TX%ICOD)) THEN
  DO JI=KST,KND
    ZTMAX(JI) = ZTCLS(JI)+PTXI(JI)
  ENDDO
ENDIF

IF (QFPTYPE%LL(TFP_TN%ICOD)) THEN
  DO JI=KST,KND
    ZTMIN(JI) = ZTCLS(JI)+PTNI(JI)
  ENDDO
ENDIF

IF (QFPTYPE%LL(TFP_HUX%ICOD)) THEN
  DO JI=KST,KND
    ZHUMAX(JI) = MAX(_ZERO_,MIN(_ONE_,ZRHCLS(JI)+PHUXI(JI)))
  ENDDO
ENDIF

IF (QFPTYPE%LL(TFP_HUN%ICOD)) THEN
  DO JI=KST,KND
    ZHUMIN(JI) = MAX(_ZERO_,MIN(_ONE_,ZRHCLS(JI)+PHUNI(JI)))
  ENDDO
ENDIF


!*       4.    UPPER AIR POST-PROCESSING
!              -------------------------

IF (KOPLEV > 0) THEN


!        3.1   Compute pressure on post-processing levels
!              ------------------------------------------

  ALLOCATE(ZWHPP2(KPROMA,KOPLEV,0:1))
  ALLOCATE(ZPREH2(KPROMA,KOPLEV,0:1))
  SELECT CASE (CDCONF)
    CASE ('E')
      CALL PPLETA(KPROMA,KST,KND,NFPLEV,KOPLEV,PXLEV,FPVALH,FPVBH,ZSPP, &
       & ZPREPP,ZPREH2(1,1,0),ZPREH2(1,1,1))
    CASE ('Z')
      DO JL=1,KOPLEV
        DO JI=KST,KND
          ZGEOP(JI,JL)=RG*PXLEV(JL)+ZOOROG(JI)
        ENDDO
      ENDDO
      CALL FPPS(KPROMA,KST,KND,KOPLEV,POROG,ZGEOP,ZTT0(1,1),ZQT0(1,1), &
       & ZIT0(1,1),ZLT0(1,1),PSPT0,ZTSI,ZPREPP)
    CASE DEFAULT 
      CALL ABOR1('ENDPOS : INTERNAL ERROR CDCONF')
  END SELECT


!        4.2   Vertical interpolations on basic fields
!              ---------------------------------------

  LLNIVP=.TRUE.

  LLGEOP =LL_Z  .AND..NOT.LFPQ
  LLWHALF=LL_VD
  LLWFULL=LL_VW
  LLNHPD =LL_PD
  LLHUM=LL_Q .OR. LL_TH .OR. LL_ETH .OR. LL_THPW .OR. LL_IET
  LLWAT=LL_W .OR. LL_TH .OR. LL_ETH .OR. LL_THPW .OR. LL_IET
  LLICE=LL_S .OR. LL_TH .OR. LL_ETH .OR. LL_THPW .OR. LL_IET
  LLCFR=LL_CLF
  LLO3=LL_O3MX
  LLSPCH=LFPQ
  CALL APACHE(LLNIVP,KPROMA,KST,KND,NFLEVG,KOPLEV,ZTT0,ZQT0,ZUT0,ZVT0,PSPT0, &
   & POROG,VAH,VBH,ZLT0,ZIT0,ZAT0,ZO3T0,ZDEP0,ZWVEL0,LLNHPD,LLWHALF,LLWFULL, &
   & LLHUM,LLWAT,LLICE,LLCFR,LLO3,ZTPP,ZQPP,ZUPP,ZVPP,ZSPP,ZOOROG,ZVAH,ZVBH, &
   & ZLPP,ZIPP,ZAPP,ZO3PP,ZPDEPP,ZWHPP2,ZWFPP,ZPHIPP,ZHUPP,ZPEORG,LLGEOP,    &
   & ZPREPP,ZPREH2,ZTSI,ZTSO,ZTSC,FPBL,RATM,LLSPCH,ZMDTDPHI)
  DO JL=1,KOPLEV
    DO JI=KST,KND
      ZHUPP(JI,JL)=MAX(_ZERO_,MIN(_ONE_,ZHUPP(JI,JL)))
    ENDDO
  ENDDO
  IF (LL_Z .AND. LFPQ) THEN
    LLGEOP=.TRUE.
    LLWHALF=.FALSE.
    LLWFULL=.FALSE.
    LLNHPD=.FALSE.
    LLHUM=.FALSE.
    LLWAT=.FALSE.
    LLICE=.FALSE.
    LLCFR=.FALSE.
    LLO3=.FALSE.
    LLSPCH=.TRUE.
    CALL APACHE(LLNIVP,KPROMA,KST,KND,NFLEVG,KOPLEV,ZTT0,ZQT0,ZUT0,ZVT0,     &
     & PSPT0,POROG,VAH,VBH,ZLT0,ZIT0,ZAT0,ZO3T0,ZDEP0,ZWVEL0,LLNHPD,LLWHALF, &
     & LLWFULL,LLHUM,LLWAT,LLICE,LLCFR,LLO3,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZOOROG, &
     & ZVAH,ZVBH,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZWHPP2,ZDUM,ZPHIPP,ZDUM,ZDUM,      &
     & LLGEOP,ZDUM,ZPREH2,ZTSI,ZTSO,ZTSC,FPBL,RATM,LLSPCH,ZMDTDPHI)
  ENDIF
! Passive scalars (en attendant de faire mieux)
  DO JV=1,NGFL_EXT
    LLGEOP=.FALSE.
    LLWHALF=.FALSE.
    LLWFULL=.FALSE.
    LLHUM=.FALSE.
    LLWAT=.FALSE.
    LLICE=.FALSE.
    LLCFR=.FALSE.
    LLO3=.FALSE.
    LLSPCH=.TRUE.
    IF (LL_GFL(JV)) THEN
      CALL APACHE(LLNIVP,KPROMA,KST,KND,NFLEVG,KOPLEV,ZTT0,ZQT0,ZUT0,ZVT0, &
       & PSPT0,POROG,VAH,VBH,ZLT0,ZIT0,ZAT0,ZO3T0,ZSVT0(1,0,JV),ZWVEL0,    &
       & LL_GFL(JV),LLWHALF,LLWFULL,LLHUM,LLWAT,LLICE,LLCFR,LLO3,ZDUM,     &
       & ZDUM,ZDUM,ZDUM,ZDUM,ZOOROG,ZVAH,ZVBH,ZDUM,ZDUM,ZDUM,ZDUM,         &
       & ZSVPP(1,1,JV),ZWHPP2,ZDUM,ZDUM,ZDUM,ZDUM,LLGEOP,ZDUM,ZPREH2,ZTSI, &
       & ZTSO,ZTSC,FPBL,RATM,LLSPCH,ZMDTDPHI)
    ENDIF 
  ENDDO

!        4.3   Computation of elaborated fields from basic ones
!              ------------------------------------------------

!        4.3.1 Vertical divergence

  IF (LL_VD) THEN
    DO JL=1,KOPLEV
      DO JI=KST,KND
        ZVDIVPP(JI,JL)=-RG*(ZWHPP2(JI,JL,1)-ZWHPP2(JI,JL,0))
      ENDDO
    ENDDO
  ENDIF

!        4.3.2 Potential and equivalent potential temperatures
!              and virtual potential temperature

  IF (LL_TH .OR. LL_ETH .OR. LL_IET) THEN
    CALL GPRCP(KPROMA,KST,KND,KOPLEV,ZQPP,ZIPP,ZLPP,ZCPPP,ZRPP,ZKAPP)
    IF (LL_TH .OR. LL_ETH) THEN
      CALL GPTET(KPROMA,KST,KND,KOPLEV,ZPREPP,ZTPP,ZKAPP,ZTETAPP)
      IF (LL_ETH) THEN
        CALL GPEPT(KPROMA,KST,KND,KOPLEV,ZTETAPP,ZTPP,ZPREPP,ZEPTHPP)
      ENDIF
    ENDIF
    IF (LL_IET) THEN
      CALL GPIET(KPROMA,KST,KND,KOPLEV,ZQPP,ZTPP,ZCPPP,ZPREPP,ZIBETPP)
    ENDIF
  ENDIF

!        4.3.3 Relative moisture in %

  IF (LL_HU .AND. LFPRH100) THEN
    DO JL=1,KOPLEV
      DO JI=KST,KND
        ZHUPP(JI,JL)=ZHUPP(JI,JL)*100.0_JPRB
      ENDDO
    ENDDO
  ENDIF

!        4.3.4 Wet bulb potential temperature

  IF (LL_THPW) THEN
    DO JL=1,KOPLEV
      CALL PPTHPW(KST,KND,KPROMA,ZPREPP(1,JL),ZTPP(1,JL),ZQPP(1,JL), &
       & ZLPP(1,JL),ZIPP(1,JL),ZTHPWPP(1,JL))
    ENDDO
  ENDIF

!        4.3.5 Wind velocity

  IF (LL_WND) THEN
    DO JL=1,KOPLEV
      DO JI=KST,KND
        ZWIND(JI,JL)=SQRT(ZUPP(JI,JL)*ZUPP(JI,JL)+ZVPP(JI,JL)*ZVPP(JI,JL))
      ENDDO
    ENDDO
  ENDIF

  DEALLOCATE(ZWHPP2)
  DEALLOCATE(ZPREH2)

ENDIF ! (KOPLEV > 0)


!*       5.     SELECT AND TRANSFER POST-PROCESSED FIELDS TO OUTPUT ARRAY
!               ---------------------------------------------------------

! Store data according to the derivative order and the shape of array :

CALL STORE_DATA(TFP_SP%ICOD  ,PDATA1=ZSPP   )
CALL STORE_DATA(TFP_LNSP%ICOD,PDATA1=ZLNSP  )
CALL STORE_DATA(TFP_WWS%ICOD ,PDATA1=ZWSPP  )
CALL STORE_DATA(TFP_UCLS%ICOD,PDATA1=ZUCLS  )
CALL STORE_DATA(TFP_VCLS%ICOD,PDATA1=ZVCLS  )
CALL STORE_DATA(TFP_TCLS%ICOD,PDATA1=ZTCLS  )
CALL STORE_DATA(TFP_QCLS%ICOD,PDATA1=ZQCLS  )
CALL STORE_DATA(TFP_RCLS%ICOD,PDATA1=ZRHCLS )
CALL STORE_DATA(TFP_FCLS%ICOD,PDATA1=ZFCLS  )
CALL STORE_DATA(TFP_TN%ICOD  ,PDATA1=ZTMIN  )
CALL STORE_DATA(TFP_TX%ICOD  ,PDATA1=ZTMAX  )
CALL STORE_DATA(TFP_HUX%ICOD ,PDATA1=ZHUMAX )
CALL STORE_DATA(TFP_HUN%ICOD ,PDATA1=ZHUMIN )
CALL STORE_DATA(TFP_UGST%ICOD,PDATA1=ZUGST  )
CALL STORE_DATA(TFP_VGST%ICOD,PDATA1=ZVGST  )
CALL STORE_DATA(TFP_FGST%ICOD,PDATA1=ZFGST  )
CALL STORE_DATA(TFP_CAPE%ICOD,PDATA1=ZCAPE  )
CALL STORE_DATA(TFP_CIEN%ICOD,PDATA1=ZCIN   )
CALL STORE_DATA(TFP_PT0B%ICOD,PDATA1=ZPT0B  )
CALL STORE_DATA(TFP_HT0B%ICOD,PDATA1=ZHT0B  )
CALL STORE_DATA(TFP_PT1B%ICOD,PDATA1=ZPT1B  )
CALL STORE_DATA(TFP_HT1B%ICOD,PDATA1=ZHT1B  )
CALL STORE_DATA(TFP_HTPW%ICOD,PDATA1=ZHTPW  )
CALL STORE_DATA(TFP_UJET%ICOD,PDATA1=ZUJET  )
CALL STORE_DATA(TFP_VJET%ICOD,PDATA1=ZVJET  )
CALL STORE_DATA(TFP_PJET%ICOD,PDATA1=ZPJET  )
CALL STORE_DATA(TFP_PCAO%ICOD,PDATA1=ZPICAO )
CALL STORE_DATA(TFP_TCAO%ICOD,PDATA1=ZTICAO )

CALL STORE_DATA(TFP_U%ICOD   ,PDATA2=ZUPP   )
CALL STORE_DATA(TFP_V%ICOD   ,PDATA2=ZVPP   )
CALL STORE_DATA(TFP_T%ICOD   ,PDATA2=ZTPP   )
CALL STORE_DATA(TFP_Z%ICOD   ,PDATA2=ZPHIPP )
CALL STORE_DATA(TFP_Q%ICOD   ,PDATA2=ZQPP   )
CALL STORE_DATA(TFP_W%ICOD   ,PDATA2=ZLPP   )
CALL STORE_DATA(TFP_S%ICOD   ,PDATA2=ZIPP   )
CALL STORE_DATA(TFP_CLF%ICOD ,PDATA2=ZAPP   )
CALL STORE_DATA(TFP_O3MX%ICOD,PDATA2=ZO3PP  )
CALL STORE_DATA(TFP_HU%ICOD  ,PDATA2=ZHUPP  )
CALL STORE_DATA(TFP_TH%ICOD  ,PDATA2=ZTETAPP)
CALL STORE_DATA(TFP_THPW%ICOD,PDATA2=ZTHPWPP)
CALL STORE_DATA(TFP_ETH%ICOD ,PDATA2=ZEPTHPP)
CALL STORE_DATA(TFP_IET%ICOD ,PDATA2=ZIBETPP)
CALL STORE_DATA(TFP_WND%ICOD ,PDATA2=ZWIND  )
CALL STORE_DATA(TFP_P%ICOD   ,PDATA2=ZPREPP )
CALL STORE_DATA(TFP_PD%ICOD  ,PDATA2=ZPDEPP )
CALL STORE_DATA(TFP_VD%ICOD  ,PDATA2=ZVDIVPP)
CALL STORE_DATA(TFP_VW%ICOD  ,PDATA2=ZWFPP  )

DO JV=1,NGFL_EXT
  CALL STORE_DATA(TFP_GFL(JV)%ICOD,PDATA2=ZSVPP(1:KPROMA,1:IMAXLEV,JV))
ENDDO

DO JV=1, JPOSVX2
  I=TFP_FUA(JV)%ICOD
  IF (QFPTYPE%LL(I)) THEN
    DO JL=1,QFPTYPE%ILEV(I)
      ILOC=QFPTYPE%IGFP(I)+JL-1
      ILPT=QFPTYPE%ILVP(JL,I)
      DO JI=KST, KND 
        PFP(JI,ILOC) = _ZERO_
      ENDDO
    ENDDO
  ENDIF
ENDDO

!------------------------------------------------------------------

RETURN

!------------------------------------------------------------------
CONTAINS

  SUBROUTINE STORE_DATA(K,PDATA1,PDATA2)

    INTEGER_M, INTENT(IN) :: K
    REAL_B   , INTENT(IN), OPTIONAL :: PDATA1(:)
    REAL_B   , INTENT(IN), OPTIONAL :: PDATA2(:,:)

    IF (QFPTYPE%LL(K)) THEN
      IF (PRESENT(PDATA1)) THEN
        ILOC=QFPTYPE%IGFP(K)
        SELECT CASE (ABS(TFP_DYNDS(K)%IORDR))
          CASE (0)
            DO JI=KST, KND
              PFP(JI,ILOC) = PDATA1(JI)
            ENDDO
          CASE (1)
            DO JI=KST, KND
              PFP(JI,ILOC) = PDATA1(JI)*Z1SGM(JI)
            ENDDO
          CASE (2)
            DO JI=KST, KND
              PFP(JI,ILOC) = PDATA1(JI)*(Z1SGM(JI)**2)
            ENDDO
        END SELECT
      ELSEIF (PRESENT(PDATA2)) THEN
        DO JL=1,QFPTYPE%ILEV(K)
          ILOC=QFPTYPE%IGFP(K)+JL-1
          ILPT=QFPTYPE%ILVP(JL,K)
          SELECT CASE (ABS(TFP_DYNDS(K)%IORDR))
            CASE (0)
              DO JI=KST, KND
                PFP(JI,ILOC) = PDATA2(JI,ILPT)
              ENDDO
            CASE (1)
              DO JI=KST, KND
                PFP(JI,ILOC) = PDATA2(JI,ILPT)*Z1SGM(JI)
              ENDDO
            CASE (2)
              DO JI=KST, KND
                PFP(JI,ILOC) = PDATA2(JI,ILPT)*(Z1SGM(JI)**2)
              ENDDO
          END SELECT
        ENDDO
      ELSE
        CALL ABOR1('ENPOS.STORE_DATA : INTERFACE ERROR')
      ENDIF 
    ENDIF    

  END SUBROUTINE STORE_DATA


END SUBROUTINE ENDPOS
