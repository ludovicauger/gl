SUBROUTINE ENDPOS(KPROMA,KST,KND,KFPDYN,CDCONF,KOPLEV,PXLEV,&
 &PUT0  ,PVT0  ,PTT0  ,PQT0  ,PLT0  ,PIT0  ,PSVT0,PAT0 ,PO3T0,PDEP0,PWVEL0,&
 &POROG ,PSPT0 ,&
 &PTS0  ,PITS0 ,PSD0  ,PTXI  ,PTNI  ,PSW0  ,PSF0 ,PHV0 ,PSR0 ,PTCLS,PQCLS,&
 &PTR0,&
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
!        PQCLS     : interpolated cls specific moisture
!        PTR0      : output model thermal roughness length times g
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
!       D. Dent   :  00-04-12 Support for computation of Montgomery geopotential
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSVX2
USE YOMDIM   , ONLY : LGPQ     ,LSPQ     ,LGPL     ,LSPL     ,LGPI     ,&
           &LSPI     ,LGPA     ,LSPA     ,LGPO3    ,LSPO3    ,NFPASS   ,&
           &NFLEVG
USE YOMCT0   , ONLY : LNHDYN 
USE YOMFPC   , ONLY : NFPCLI   ,LFPRH100 ,FPBL     ,LFPQ     ,LSNOWI   ,&
           &LSNOWO   ,NFPCAPE
USE YOMFPG   , ONLY : FPVALH   ,FPVBH    ,NFPLEV
USE YOMPHY   , ONLY : LMPHYS
USE YOEPHY   , ONLY : LEPHYS
USE YOMGEM   , ONLY : VAH      ,VBH
USE YOMSTA   , ONLY : RDTDZ1
USE YOMCST   , ONLY : RG       ,RATM
USE YOMVPOS  , ONLY : QFPTYPE
USE YOMAFN   , ONLY : TFP_SP   ,TFP_LNSP ,TFP_U    ,TFP_V    ,TFP_T    ,&
           &TFP_Z    ,TFP_Q    ,TFP_W    ,TFP_S    ,TFP_CLF  ,TFP_O3MX ,&
           &TFP_HU   ,TFP_TH   ,TFP_THPW ,TFP_ETH  ,TFP_WND  ,TFP_P    ,&
           &TFP_PD   ,TFP_VD   ,TFP_VW   ,TFP_SCVA ,TFP_FUA  ,TFP_WWS  ,&
           &TFP_UCLS ,TFP_VCLS ,TFP_TCLS ,TFP_QCLS ,TFP_RCLS ,TFP_FCLS ,&
           &TFP_CAPE ,TFP_CIEN ,TFP_TX   ,TFP_TN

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
REAL_B, INTENT(IN) :: PSVT0 (KPROMA,NFLEVG,NFPASS)
REAL_B, INTENT(IN) :: POROG (KPROMA), PSPT0 (KPROMA)

REAL_B, INTENT(IN) :: PTS0  (KPROMA), PITS0(KPROMA), PSD0 (KPROMA)
REAL_B, INTENT(IN) :: PSF0  (KPROMA), PHV0 (KPROMA), PSR0 (KPROMA)
REAL_B, INTENT(IN) :: PSW0  (KPROMA), PTXI (KPROMA), PTNI (KPROMA)
REAL_B, INTENT(IN) :: PCFIS (KPROMA), PCLSM(KPROMA)
REAL_B, INTENT(IN) :: PCARG (KPROMA), PCD2 (KPROMA), PCSAB(KPROMA)
REAL_B, INTENT(IN) :: PCVEG (KPROMA), PCIVE(KPROMA), PTCLS(KPROMA)
REAL_B, INTENT(IN) :: PQCLS (KPROMA), PTR0 (KPROMA)

REAL_B, INTENT(IN) :: PGM(KPROMA)

REAL_B, INTENT(OUT) :: PFP(KPROMA,KFPDYN)

!     ==== Local variables  ===

REAL_B :: ZTSI  (KPROMA) ! interpolated surface temperature
REAL_B :: ZTSO  (KPROMA) ! output surface temperature
REAL_B :: ZTSEA (KPROMA) ! sea surface temperature
REAL_B :: ZTSC  (KPROMA) ! useless
REAL_B :: ZOOROG(KPROMA) ! output orography

REAL_B :: ZIPRESH(KPROMA,0:NFLEVG) ! half level pressures above interpolated orography
REAL_B :: ZIPRESF(KPROMA,NFLEVG)   ! full level pressures above interpolated orography
REAL_B :: ZVDIVPP(KPROMA,KOPLEV)   ! vertical divergence on output full levels
REAL_B :: ZTETAPP(KPROMA,KOPLEV)   ! Teta on output full levels
REAL_B :: ZEPTHPP(KPROMA,KOPLEV)   ! equivalent potential temperature on output full levels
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
REAL_B :: ZSVT0(KPROMA,0:NFLEVG,NFPASS)

REAL_B :: ZXLEVG(NFLEVG) ! level indexes
REAL_B :: ZGEOP(KPROMA,KOPLEV) ! geopotentials of the height levels

REAL_B :: ZDTDPHI  ! dT/(g*dz1)
REAL_B :: ZMDTDPHI ! - dT/(g*dz1)

INTEGER_M :: JL, JI, JV, ILOC, ILPT, I

LOGICAL :: LLPBL ! to activate PBL computation
LOGICAL :: LLICV ! to activate the computation of CAPE & CIEN
REAL_B :: ZQCLS(KPROMA) ! Q of pbl
REAL_B :: ZRHCLS(KPROMA)! RH of pbl
REAL_B :: ZTCLS(KPROMA) ! T of pbl
REAL_B :: ZUCLS(KPROMA) ! U of pbl
REAL_B :: ZVCLS(KPROMA) ! V of pbl
REAL_B :: ZFCLS(KPROMA) ! wind velocity of pbl
REAL_B :: ZCAPE(KPROMA) ! CAPE
REAL_B :: ZCIN(KPROMA)  ! CIN
REAL_B :: ZTX(KPROMA)   ! Maxi temperature
REAL_B :: ZTN(KPROMA)   ! Mini temperature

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
REAL_B :: ZSVPP(KPROMA,MAX(NFLEVG,KOPLEV),NFPASS) ! passive scalars
REAL_B, ALLOCATABLE :: ZWHPP2(:,:,:) ! w half levels
REAL_B, ALLOCATABLE :: ZPREH2(:,:,:) ! half levels pressures
! (.,JLEV,0) : half level above full level JLEV
! (.,JLEV,1) : half level below full level JLEV
REAL_B :: ZVAH(0:KOPLEV), ZVBH(0:KOPLEV) ! Useless once LLNIVP=.T.

! ========== More local logical ========

LOGICAL :: LL_CLF   ! Cloud fraction
LOGICAL :: LL_ETH   ! equivalent potential temperature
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
LOGICAL :: LL_SCVA(NFPASS) ! Passive scalars

!     ------------------------------------------------------------------

!*       0.    PREPARATIONS 
!              ------------

LL_CLF  = QFPTYPE%LL(TFP_CLF%ICOD)
LL_ETH  = QFPTYPE%LL(TFP_ETH%ICOD)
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
DO JV=1,NFPASS
  LL_SCVA(JV)=QFPTYPE%LL(TFP_SCVA(JV)%ICOD)
ENDDO

LLICV = QFPTYPE%LL(TFP_CAPE%ICOD) .OR. QFPTYPE%LL(TFP_CIEN%ICOD)

LLPBL = QFPTYPE%LL(TFP_UCLS%ICOD) .OR. QFPTYPE%LL(TFP_VCLS%ICOD)&
 & .OR. QFPTYPE%LL(TFP_TCLS%ICOD) .OR. QFPTYPE%LL(TFP_QCLS%ICOD)&
 & .OR. QFPTYPE%LL(TFP_RCLS%ICOD) .OR. QFPTYPE%LL(TFP_FCLS%ICOD)&
 & .OR. QFPTYPE%LL(TFP_TX%ICOD)   .OR. QFPTYPE%LL(TFP_TN%ICOD)&
 & .OR. (LLICV .AND. NFPCAPE==3)

ZDTDPHI=RDTDZ1/RG
ZMDTDPHI=-ZDTDPHI


!*       1.    SET OUTPUT OROGRAPHY AND SURFACE TEMPERATURES 
!              ---------------------------------------------

IF (NFPCLI == 0) THEN
  ZOOROG(KST:KND)=POROG(KST:KND)
ELSE
  ZOOROG(KST:KND)=PCFIS(KST:KND)
ENDIF

IF (LMPHYS) THEN
  ZTSI(KST:KND)=PITS0(KST:KND)
  ZTSO(KST:KND)=PTS0(KST:KND)
ELSE
! Compute T* :
  ZIPRESH(KST:KND,NFLEVG)=PSPT0(KST:KND)
  CALL GPPRE(KPROMA,KST,KND,NFLEVG,VAH,VBH,ZIPRESH,ZIPRESF)
  CALL CTSTAR(KPROMA,KST,KND,PTT0(1,NFLEVG-1),ZIPRESH(1,NFLEVG),&
   &ZIPRESF(1,NFLEVG-1),POROG,ZTSI,ZTSEA)
  DO JI=KST,KND
    ZTSO(JI)=ZTSI(JI)+ZDTDPHI*(ZOOROG(JI)-POROG(JI))
  ENDDO
ENDIF

!*       2.    PREPARE FOR VERTICAL EXTRAPOLATIONS AT TOP + PREINITIALIZATIONS 
!              ---------------------------------------------------------------

DO JL=1,NFLEVG
  ZUT0(KST:KND,JL)=PUT0(KST:KND,JL)*PGM(KST:KND)
  ZVT0(KST:KND,JL)=PVT0(KST:KND,JL)*PGM(KST:KND)
ENDDO
ZTT0(KST:KND,1:NFLEVG)=PTT0(KST:KND,1:NFLEVG)
DO JV=1,NFPASS
  DO JL=1,NFLEVG
    ZSVT0(KST:KND,JL,JV)=PSVT0(KST:KND,JL,JV)
  ENDDO
ENDDO
IF (LGPQ.OR.LSPQ) THEN
  ZQT0(KST:KND,1:NFLEVG)=PQT0(KST:KND,1:NFLEVG)
ELSE
  ZQT0(KST:KND,1:NFLEVG)=_ZERO_
ENDIF
IF (LGPL.OR.LSPL) THEN
  ZLT0(KST:KND,1:NFLEVG)=PLT0(KST:KND,1:NFLEVG)
ELSE
  ZLT0(KST:KND,1:NFLEVG)=_ZERO_
ENDIF
IF (LGPI.OR.LSPI) THEN
  ZIT0(KST:KND,1:NFLEVG)=PIT0(KST:KND,1:NFLEVG)
ELSE
  ZIT0(KST:KND,1:NFLEVG)=_ZERO_
ENDIF
IF (LGPA.OR.LSPA) THEN
  ZAT0(KST:KND,1:NFLEVG)=PAT0(KST:KND,1:NFLEVG)
ELSE
  ZAT0(KST:KND,1:NFLEVG)=_ZERO_
ENDIF
IF (LGPO3.OR.LSPO3) THEN
  ZO3T0(KST:KND,1:NFLEVG)=PO3T0(KST:KND,1:NFLEVG)
ELSE
  ZO3T0(KST:KND,1:NFLEVG)=_ZERO_
ENDIF
IF (LNHDYN) THEN
  ZDEP0(KST:KND,1:NFLEVG)=PDEP0(KST:KND,1:NFLEVG)
  ZWVEL0(KST:KND,0:NFLEVG)=PWVEL0(KST:KND,0:NFLEVG)
ELSE
  ZDEP0(KST:KND,1:NFLEVG)=_ZERO_
  ZWVEL0(KST:KND,0:NFLEVG)=_ZERO_
ENDIF

!*       3.    SURFACE & PBL POST-PROCESSING 
!              -----------------------------

CALL FPPS(KPROMA,KST,KND,1,POROG,ZOOROG,ZTT0(1,1),ZQT0(1,1),ZIT0(1,1),&
 &ZLT0(1,1),PSPT0,ZTSI,ZSPP)

IF (LL_WWS.OR.LLPBL.OR.LLICV) THEN

  LLNIVP=.TRUE.
  LLSPCH=LFPQ

  LLWHALF=LL_WWS
  LLWFULL=.FALSE.
  LLGEOP=.FALSE.
  LLNHPD=.FALSE.
  LLHUM=.TRUE. !actually useless
  LLWAT=.FALSE.
  LLICE=.FALSE.
  LLCFR=.FALSE.
  LLO3=.FALSE.

  ALLOCATE(ZWHPP2(KPROMA,NFLEVG,0:1))
  ALLOCATE(ZPREH2(KPROMA,NFLEVG,0:1))
  DO JL=1,NFLEVG
    ZXLEVG(JL)=REAL(JL,JPRB)
  ENDDO
  CALL PPLETA(KPROMA,KST,KND,NFLEVG,NFLEVG,ZXLEVG,VAH,VBH,&
   &ZSPP,ZPREPP,ZPREH2(1,1,0),ZPREH2(1,1,1))

  CALL APACHE(LLNIVP,KPROMA,KST,KND,NFLEVG,NFLEVG,&
   &ZTT0,ZQT0,ZUT0,ZVT0,PSPT0,POROG,VAH,VBH,ZLT0,ZIT0,ZAT0,ZO3T0,ZDEP0,ZWVEL0,&
   &LLNHPD,LLWHALF,LLWFULL,LLHUM,LLWAT,LLICE,LLCFR,LLO3,&
   &ZTPP,ZQPP,ZUPP,ZVPP,ZSPP,ZOOROG,VAH,VBH,ZLPP,ZIPP,ZAPP,ZO3PP,ZPDEPP,&
   &ZWHPP2,ZWFPP,ZPHIPP,ZHUPP,ZPEORG,LLGEOP,ZPREPP,ZPREH2,&
   &ZTSI,ZTSO,ZTSC,FPBL,RATM,LLSPCH,LSNOWI,LSNOWO,ZMDTDPHI)

  IF (LL_WWS) THEN
    ZWSPP(KST:KND)=ZWHPP2(KST:KND,NFLEVG,1)
  ENDIF

  DEALLOCATE(ZWHPP2)
  DEALLOCATE(ZPREH2)

  IF (LLPBL) THEN
    CALL FPACHMT(KPROMA,KST,KND,NFLEVG,ZOOROG,ZTPP,ZQPP,ZIPP,ZLPP,ZUPP,&
     &ZVPP,ZSPP,PCLSM,PTS0,PSR0,PTR0,PCVEG,PCARG,PCD2,PCIVE,PCSAB,PSD0,PSW0,&
     &PSF0,PHV0,ZQCLS,ZRHCLS,ZTCLS,ZUCLS,ZVCLS,ZFCLS,'FPACHMT')
  ENDIF
  IF (LLICV) THEN
    CALL FPCAPE(KST,KND,KPROMA,NFLEVG,ZTPP,ZPREPP,ZQPP,ZCAPE,ZCIN,NFPCAPE)
  ENDIF

ENDIF


!*       4.    UPPER AIR POST-PROCESSING
!              -------------------------

IF (KOPLEV > 0) THEN


!        3.1   Compute pressure on post-processing levels
!              ------------------------------------------

  ALLOCATE(ZWHPP2(KPROMA,KOPLEV,0:1))
  ALLOCATE(ZPREH2(KPROMA,KOPLEV,0:1))
  IF (CDCONF == 'Z') THEN
    DO JL=1,KOPLEV
      DO JI=KST,KND
        ZGEOP(JI,JL)=RG*PXLEV(JL)+ZOOROG(JI)
      ENDDO
    ENDDO
    CALL FPPS(KPROMA,KST,KND,KOPLEV,POROG,ZGEOP,ZTT0(1,1),ZQT0(1,1),&
     &ZIT0(1,1),ZLT0(1,1),PSPT0,ZTSI,ZPREPP)
  ELSEIF (CDCONF == 'E') THEN
    CALL PPLETA(KPROMA,KST,KND,NFPLEV,KOPLEV,PXLEV,FPVALH,FPVBH,&
     &ZSPP,ZPREPP,ZPREH2(1,1,0),ZPREH2(1,1,1))
  ELSE
    CALL ABOR1('ENDPOS : INTERNAL ERROR CDCONF')
  ENDIF


!        4.2   Vertical interpolations on basic fields
!              ---------------------------------------

  LLNIVP=.TRUE.

  LLGEOP =LL_Z  .AND..NOT.LFPQ
  LLWHALF=LL_VD
  LLWFULL=LL_VW
  LLNHPD =LL_PD
  LLHUM=LL_Q .OR. LL_TH .OR. LL_ETH .OR. LL_THPW
  LLWAT=LL_W .OR. LL_TH .OR. LL_ETH .OR. LL_THPW
  LLICE=LL_S .OR. LL_TH .OR. LL_ETH .OR. LL_THPW
  LLCFR=LL_CLF
  LLO3=LL_O3MX
  LLSPCH=LFPQ
  CALL APACHE(LLNIVP,KPROMA,KST,KND,NFLEVG,KOPLEV,&
   &ZTT0,ZQT0,ZUT0,ZVT0,PSPT0,POROG,VAH,VBH,ZLT0,ZIT0,ZAT0,ZO3T0,ZDEP0,ZWVEL0,&
   &LLNHPD,LLWHALF,LLWFULL,LLHUM,LLWAT,LLICE,LLCFR,LLO3,&
   &ZTPP,ZQPP,ZUPP,ZVPP,ZSPP,ZOOROG,ZVAH,ZVBH,ZLPP,ZIPP,ZAPP,ZO3PP,ZPDEPP,&
   &ZWHPP2,ZWFPP,ZPHIPP,ZHUPP,ZPEORG,LLGEOP,ZPREPP,ZPREH2,&
   &ZTSI,ZTSO,ZTSC,FPBL,RATM,LLSPCH,LSNOWI,LSNOWO,ZMDTDPHI)
  DO JL=1,KOPLEV
    ZHUPP(KST:KND,JL)=MAX(_ZERO_,MIN(_ONE_,ZHUPP(KST:KND,JL)))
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
    CALL APACHE(LLNIVP,KPROMA,KST,KND,NFLEVG,KOPLEV,&
     &ZTT0,ZQT0,ZUT0,ZVT0,PSPT0,POROG,VAH,VBH,ZLT0,ZIT0,ZAT0,ZO3T0,ZDEP0,&
     &ZWVEL0,&
     &LLNHPD,LLWHALF,LLWFULL,LLHUM,LLWAT,LLICE,LLCFR,LLO3,&
     &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZOOROG,ZVAH,ZVBH,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
     &ZWHPP2,ZDUM,ZPHIPP,ZDUM,ZDUM,LLGEOP,ZDUM,ZPREH2,&
     &ZTSI,ZTSO,ZTSC,FPBL,RATM,LLSPCH,LSNOWI,LSNOWO,ZMDTDPHI)
  ENDIF
! Passive scalars (en attendant de faire mieux)
  DO JV=1,NFPASS
    LLGEOP=.FALSE.
    LLWHALF=.FALSE.
    LLWFULL=.FALSE.
    LLHUM=.FALSE.
    LLWAT=.FALSE.
    LLICE=.FALSE.
    LLCFR=.FALSE.
    LLO3=.FALSE.
    LLSPCH=.TRUE.
    IF (LL_SCVA(JV)) THEN
      CALL APACHE(LLNIVP,KPROMA,KST,KND,NFLEVG,KOPLEV,&
       &ZTT0,ZQT0,ZUT0,ZVT0,PSPT0,POROG,VAH,VBH,ZLT0,ZIT0,ZAT0,ZO3T0,&
       &ZSVT0(1,0,JV),ZWVEL0,&
       &LL_SCVA(JV),LLWHALF,LLWFULL,LLHUM,LLWAT,LLICE,LLCFR,LLO3,&
       &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZOOROG,ZVAH,ZVBH,ZDUM,ZDUM,ZDUM,ZDUM,&
       &ZSVPP(1,1,JV),ZWHPP2,ZDUM,ZDUM,ZDUM,ZDUM,LLGEOP,ZDUM,ZPREH2,&
       &ZTSI,ZTSO,ZTSC,FPBL,RATM,LLSPCH,LSNOWI,LSNOWO,ZMDTDPHI)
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

  IF (LL_TH .OR. LL_ETH) THEN
    CALL GPRCP(KPROMA,KST,KND,KOPLEV,ZQPP,ZIPP,ZLPP,ZCPPP,ZRPP,ZKAPP)
    CALL GPTET(KPROMA,KST,KND,KOPLEV,ZPREPP,ZTPP,ZKAPP,ZTETAPP)
    IF (LL_ETH) THEN
      CALL GPEPT(KPROMA,KST,KND,KOPLEV,ZTETAPP,ZTPP,ZPREPP,ZEPTHPP)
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
      CALL PPTHPW(KST,KND,KPROMA,ZPREPP(1,JL),ZTPP(1,JL),&
       &ZQPP(1,JL),ZLPP(1,JL),ZIPP(1,JL),ZTHPWPP(1,JL))
    ENDDO
  ENDIF

!        4.3.5 Wind velocity

  IF (LL_WND) THEN
    DO JL=1,KOPLEV
      DO JI=KST,KND
        ZWIND(JI,JL)=SQRT(ZUPP(JI,JL)*ZUPP(JI,JL)&
                             &+ZVPP(JI,JL)*ZVPP(JI,JL))
      ENDDO
    ENDDO
  ENDIF

  DEALLOCATE(ZWHPP2)
  DEALLOCATE(ZPREH2)

ENDIF ! (KOPLEV > 0)


!*       5.     SELECT AND TRANSFER POST-PROCESSED FIELDS TO OUTPUT ARRAY
!               ---------------------------------------------------------

!        5.0 Reduction before leaving

IF (QFPTYPE%LL(TFP_UCLS%ICOD)) THEN
  ZUCLS(KST:KND) = ZUCLS(KST:KND)/PGM(KST:KND)
ENDIF
IF (QFPTYPE%LL(TFP_VCLS%ICOD)) THEN
  ZVCLS(KST:KND) = ZVCLS(KST:KND)/PGM(KST:KND)
ENDIF
IF (QFPTYPE%LL(TFP_U%ICOD)) THEN
  DO JL=1,KOPLEV
    ZUPP(KST:KND,JL) = ZUPP(KST:KND,JL)/PGM(KST:KND)
  ENDDO
ENDIF
IF (QFPTYPE%LL(TFP_V%ICOD)) THEN
  DO JL=1,KOPLEV
    ZUPP(KST:KND,JL) = ZUPP(KST:KND,JL)/PGM(KST:KND)
  ENDDO
ENDIF

!        5.1 Well known fields

I=TFP_SP%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = ZSPP(KST:KND)
ENDIF

I=TFP_LNSP%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = LOG(ZSPP(KST:KND))
ENDIF

I=TFP_WWS%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = ZWSPP(KST:KND)
ENDIF

I=TFP_UCLS%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = ZUCLS(KST:KND)
ENDIF

I=TFP_VCLS%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = ZVCLS(KST:KND)
ENDIF

I=TFP_TCLS%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = ZTCLS(KST:KND)
ENDIF

I=TFP_QCLS%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = ZQCLS(KST:KND)
ENDIF

I=TFP_RCLS%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = ZRHCLS(KST:KND)
ENDIF

I=TFP_FCLS%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = ZFCLS(KST:KND)
ENDIF

I=TFP_TX%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = ZTCLS(KST:KND)+PTXI(KST:KND)
ENDIF

I=TFP_TN%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = ZTCLS(KST:KND)+PTNI(KST:KND)
ENDIF

I=TFP_CAPE%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = ZCAPE(KST:KND)
ENDIF

I=TFP_CIEN%ICOD
IF (QFPTYPE%LL(I)) THEN
  ILOC=QFPTYPE%IGFP(I)
  PFP(KST:KND,ILOC) = ZCIN(KST:KND)
ENDIF

I=TFP_U%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZUPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_V%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZVPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_T%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZTPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_Z%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZPHIPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_Q%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZQPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_W%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZLPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_S%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZIPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_CLF%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZAPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_O3MX%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZO3PP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_HU%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZHUPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_TH%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZTETAPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_THPW%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZTHPWPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_ETH%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZEPTHPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_WND%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZWIND(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_P%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZPREPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_PD%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZPDEPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_VD%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZVDIVPP(KST:KND,ILPT)
  ENDDO
ENDIF

I=TFP_VW%ICOD
IF (QFPTYPE%LL(I)) THEN
  DO JL=1,QFPTYPE%ILEV(I)
    ILOC=QFPTYPE%IGFP(I)+JL-1
    ILPT=QFPTYPE%ILVP(JL,I)
    PFP(KST:KND,ILOC) = ZWFPP(KST:KND,ILPT)
  ENDDO
ENDIF

!        5.1 Passive scalars

DO JV=1,NFPASS
  I=TFP_SCVA(JV)%ICOD
  IF (QFPTYPE%LL(I)) THEN
    DO JL=1,QFPTYPE%ILEV(I)
      ILOC=QFPTYPE%IGFP(I)+JL-1
      ILPT=QFPTYPE%ILVP(JL,I)
      PFP(KST:KND,ILOC) = ZSVPP(KST:KND,ILPT,JV)
    ENDDO
  ENDIF
ENDDO

!        5.3 Free fields

DO JV=1, JPOSVX2
  I=TFP_FUA(JV)%ICOD
  IF (QFPTYPE%LL(I)) THEN
    DO JL=1,QFPTYPE%ILEV(I)
      ILOC=QFPTYPE%IGFP(I)+JL-1
      ILPT=QFPTYPE%ILVP(JL,I)
      PFP(KST:KND,ILOC) = _ZERO_
    ENDDO
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ENDPOS
