SUBROUTINE ADVPRC (KIDIA, KFDIA, KLON, KTDIA, KFLEV,&
 & PT, PQ, PQC, PAUTOL, PAUTOI, &
 & PQPINI, PNEB, &
 & PCP, PR, PAPHI, PAPRSF, PDELP,&
 & PFPLSL, PFPLSN, &
 & PFHMLTS, PFHEVPP, PFPEVPP, PFPFPL, PFPFPN, PFADVP )  

! ========================================================

!   THIS ROUTINE PERFORMS THE VERTICAL ADVECTION OF
!   PRECIPITATION PARTICLES.
!   IT ALSO COMPUTES COLLECTION AND EVAPORATION PROCESSES.

! ========================================================

!   Auteur: Philippe Lopez, CNRM/GMME/RECYF

!   Date: 99-10   

!     Modifications.
!     --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     2004-01-27, P. Marquet : change sign of the five
!               output fluxes PFHMLTS, PFHEVPP, PFPEVPP,
!               PFPFP and PFADVP. Complete the name
!               description of all input/output variables
!     2004-05-27, P. Marquet : TFVR and TFVS from NAMELIST
!     2004-07-01, P. Marquet : a bug / ZESW is not ESW/P !
!     2005-02-01, F. Bouyssel : change in evap & collec vertical repartition
!               correction of latent heat used for snow melting enthalpy
!               missing latent heat terms are added (autoconv & collec)
!               autoconversion is now continuous in a time step 
!               separation of PFPFP in PFPFPL and PFPFPN
!     2005-11-10, F. Bouyssel : Remove PQPR and introduce ZQC
! ========================================================

! ---------------
! INPUT VARIABLES
! ---------------

! KIDIA, : DEBUT/FIN DES BOUCLES HORIZONTALES (IST,IEND DANS CPG).
! KFDIA  : START/END OF HORIZONTAL LOOP       (IST,IEND IN   CPG).
! KLON   : DIMENSION HORIZONTALE              (NPROMA   DANS CPG).
!        : HORIZONTAL DIMENSION               (NPROMA   IN   CPG).
! KTDIA  : INDICE DE DEPART DES BOUCLES VERTICALES.
!        : START OF THE VERTICAL LOOP IN THE PHYSICS.
! KLEV   : FIN BOUCLE VERTICALES, DIMENSION VERTICALE (NFLEVG DANS CPG).
!        : END OF VERTICAL LOOP, VERTICAL DIMENSION   (NFLEVG IN   CPG).

! PT     : TEMPERATURE.
!        : TEMPERATURE.
! PQ     : HUMIDITE SPECIFIQUE DE LA VAPEUR D'EAU.
!        : SPECIFIC HUMIDITY OF WATER VAPOUR.
! PQC    : QUANTITE SPECIFIQUE D'EAU CONDENSEE TOTALE
!        : TOTAL CONDENSED WATER SPECIFIC HUMIDITY
! PAUTOL : GENERATION DE PRECIPITATIONS A PARTIR DE L'EAU NUAGEUSE LIQ.
!        : GENERATION OF PRECIPITATION FROM LIQUID CLOUD WATER (ACMICRO). 
! PAUTOI : GENERATION DE PRECIPITATIONS A PARTIR DE L'EAU NUAGEUSE SOLIDE.
!        : GENERATION OF PRECIPITATION FROM SOLID CLOUD WATER (ACMICRO). 
! PQPINI : QUANTITE SPECIFIQUE D'EAU CONDENSEE TOTALE (ENTREE DE APLPAR).
!        : TOTAL CONDENSED WATER SPECIFIC HUMIDITY    (INPUT  OF APLPAR).
! PNEB   : NEBULOSITE TOTALE
!        : TOTAL CLOUDINESS  
! PCP    : CHALEUR MASSIQUE A PRESSION CONSTANTE DE L'AIR.
!        : SPECIFIC HEAT AT CONSTANT PRESSURE FOR AIR.
! PR     : CONSTANTE DES GAZ POUR L'AIR.
!        : GAS CONSTANT FOR AIR.
! PAPHI  : GEOPOTENTIEL SUR DEMI-NIVEAUX.
!        : GEOPOTENTIAL ON HALF-LEVELS.
! PAPRSF : PRESSION SUR LES NIVEAUX PLEINS.
!        : PRESSURE ON FULL LEVELS.
! PDELP  : EPAISSEUR EN PRESSION DE LA COUCHE.
!        : LAYER THICKNESS IN PRESSURE UNITS.

! ---------------
! OUTPUT VARIABLES
! ---------------

! PFPLSL  : FLUX DE PRECIPITATION LIQUIDE (PLUIE).
!         : RAIN FLUX.
! PFPLSN  : FLUX DE PRECIPITATION SOLIDE  (NEIGE).
!         : ICE PRECIPITATION FLUX.
! PFHMLTS : FLUX DE CHALEUR DU A LA FONTE DE LA NEIGE
!         : HEAT FLUX DUE TO MELTING OF SNOW 
! PFHEVPP : FLUX DE CHALEUR DU A L'EVAPORATION DES PRECIPITATIONS
!         : HEAT FLUX DUE TO EVAPORATION OF PRECIPITATION
! PFPEVPP : FLUX ASSOCIE A L'EVAPORATION ET A LA SUBLIMATION DES PRECIP.
!         : FLUX ASSOCIATED TO EVAPORATION/SUBLIMATION OF PRECIPITATIONS.
! PFPFPL  : FLUX DE GENERATION DE PRECIPITATIONS LIQUIDES.
!         : FLUX OF LIQUID PRECIPITATION GENERATION.
! PFPFPN  : FLUX DE GENERATION DE PRECIPITATIONS SOLIDES.
!         : FLUX OF SOLID PRECIPITATION GENERATION.
! PFADVP  : FLUX DE PARTICULES PRECIPITANTES RESULTANT DE LEUR CHUTE.
!         : FLUX OF PRECIPITATING PARTICLES DUE TO FALLING.

! ========================================================

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMPHY    , ONLY : LNEIGE, LEVAPP, LCOLLEC
USE YOMPHY0   , ONLY : RDTFAC, RNINTR, RNINTS, RACCEF, RRIMEF, TFVR, TFVS
USE YOMPHY2   , ONLY : TSPHY
USE YOMCST    , ONLY : RG   , RV   , RTT  , RDT  , RPI  ,&
 & RCS  , RCW  , RCPV , RLVTT, RLSTT, RETV , RALPW, RALPS,&
 & RALPD, RBETW, RBETS, RBETD, RGAMW, RGAMS, RGAMD

USE YOMGAMMA

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTDIA
INTEGER(KIND=JPIM),INTENT(IN)    :: KFLEV 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PT     (KLON,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQ     (KLON,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQC    (KLON,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAUTOL (KLON,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAUTOI (KLON,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQPINI (KLON,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNEB   (KLON,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCP    (KLON,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PR     (KLON,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPHI  (KLON,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRSF (KLON,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDELP  (KLON,KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFPLSL (KLON,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFPLSN (KLON,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFHMLTS(KLON,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFHEVPP(KLON,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFPEVPP(KLON,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFPFPL (KLON,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFPFPN (KLON,0:KFLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFADVP (KLON,0:KFLEV) 

REAL(KIND=JPRB) :: ZEPS,ZFVELR,ZFVELS,ZTMELT,ZRHOW,ZNRHOW &
 & , ZDVISC,ZSQTVIS,ZCDARV,ZRHOREF,ZEXP1,ZEXP4,ZEXP6 &
 & , ZPREF,ZNEIGE,ZICE,ZCLEAR,ZKDIFF,ZFACT3,ZFACT4 &
 & , ZESW,ZSSATW,ZQSATW,ZCONDT,ZDIFFV,ZCEV,ZES,ZQSATI,ZCSU &
 & , ZSSATI,ZRHORAT,ZDZ,ZQPEFF,ZQR,ZQS &
 & , ZQRNR,ZQSNS,ZEVAPP,ZACCR,ZAGGR,ZRIMI,ZDPSGDT,ZRHOQPR &
 & , ZCOEFF1,ZCOEFF2,ZCOEFF3,ZCOEFF4,ZCOEFF5,ZCOEFF6 &
 & , ZNU1,ZNU2,ZTAU1,ZTAU2,ZSIGMA1,ZSIGMA2 &
 & , ZFVENTR1,ZFVENTR2,ZFVENTS1,ZFVENTS2 &
 & , ZLHFUS,ZQMLTX,ZQMELTED,ZRATCOL

REAL(KIND=JPRB) :: ZRHO(KLON,KFLEV), ZQPOUT(KLON,KFLEV) &
 & , ZALTIH(KLON,0:KFLEV), ZFROZEN(KLON,0:KFLEV) &
 & , ZDPSG(KLON,KFLEV)   , ZMELTED(KLON,0:KFLEV) &
 & , ZDELT(KLON,KFLEV)   , ZZMELT(KLON) &
 & , ZEFFA(KLON,KFLEV)   , ZDELTA(KLON,KFLEV) &
 & , ZNS(KLON,KFLEV)     , ZSUBSA(KLON,KFLEV) &
 & , ZCEV1(KLON,KFLEV)   , ZCEV2(KLON,KFLEV) &
 & , ZCSU1(KLON,KFLEV)   , ZCSU2(KLON,KFLEV) &
 & , ZCAGG(KLON,KFLEV)   , ZCACC(KLON,KFLEV) &
 & , ZCRIM(KLON,KFLEV)   , ZTQEVAPP(KLON,KFLEV) &
 & , ZQL(KLON,KFLEV)     , ZQI(KLON,KFLEV) &
 & , ZQPTOT(KLON)        , ZTCOLL(KLON,KFLEV) &
 & , ZQFPFPL(KLON,KFLEV) , ZQFPFPN(KLON,KFLEV) &
 & , ZFPLS(KLON,0:KFLEV) &
 & , ZZTOP(KLON), ZZBOT(KLON), ZSUM(KLON), ZQRAUTO(KLON) &
 & , ZQ2MLT(KLON)        , ZQPR(KLON,KFLEV) &
 & , ZEVACOL(KLON,KFLEV) , ZFVEL(KLON,KFLEV) &
 & , ZDZ1(KLON,KFLEV)    , ZDZ2(KLON,KFLEV) &
 & , ZQC(KLON,KFLEV)

INTEGER(KIND=JPIM) :: JLEV, JLON, JK, JTDIA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttrm.h"
#include "fctdoi.h"

! --------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('ADVPRC',0,ZHOOK_HANDLE)

!- - - - - - - - - - - - - - -
IF (TSPHY > 0.0_JPRB) THEN
!- - - - - - - - - - - - - - -
      !
      ! ----------
      ! Constants      
      ! ----------
      !   
  ZEPS = 1.E-20_JPRB
      !
      ! ----------------------------------------------------------
      ! COEFFICIENTS IN DISTRIBUTIONS OF PARTICLE SPEED AND MASS  
      ! ----------------------------------------------------------
      !
  ZNU1 = 377.8_JPRB
  ZNU2 = 2.0_JPRB/3._JPRB
  ZTAU1 = 21._JPRB
  ZTAU2 = 0.5_JPRB
  ZSIGMA1 = 0.069_JPRB
  ZSIGMA2 = 2.0_JPRB
      !
      ! ------------------------------------------------------
      ! COEFFICIENTS IN VENTILATION FACTOR FOR RAIN AND SNOW
      ! ------------------------------------------------------
      !
  ZFVENTR1 = 0.78_JPRB
  ZFVENTR2 = 0.31_JPRB
  ZFVENTS1 = 0.65_JPRB
  ZFVENTS2 = 0.44_JPRB
      !
      ! ------------
      ! FALL SPEEDS
      ! ------------
      !
  ZFVELR = TFVR
  ZFVELS = TFVS
      !
  ZTMELT = RTT 
  ZRHOW = 1000._JPRB
  ZNRHOW = RNINTR * ZRHOW
  ZDVISC = 1.669E-05_JPRB
  ZSQTVIS = SQRT(ZDVISC)
  ZCDARV = 2.31E-02_JPRB * RV
  ZRHOREF = 1.2_JPRB
  ZEXP1 = 1.0_JPRB/3._JPRB
  ZEXP4 = 2.0_JPRB*ZEXP1
  ZEXP6 = 17._JPRB/24._JPRB
  ZPREF = 1.E+05_JPRB
  ZCOEFF1 = 12.695_JPRB * ZNU1 * GAMMA(3._JPRB+ZNU2) * RACCEF &
   & / (4._JPRB * ZRHOW)  
!LOP  ZCOEFF2 = 0.0485_JPRB * ZTAU1 * GAMMA(3._JPRB+ZTAU2) * RRIMEF &
!LOP   & * RPI / (4._JPRB * (2.0_JPRB**(1.0_JPRB+ZTAU2/3._JPRB)) * ZSIGMA1) 
  ZCOEFF2 = 0.0485_JPRB * ZTAU1 * GAMMA(3._JPRB+ZTAU2) * RRIMEF &
   & * RPI /  4._JPRB &
   & / (GAMMA(ZSIGMA2+1.0_JPRB)**((3._JPRB+ZTAU2)/(1.0_JPRB+ZSIGMA2))) &
   & / ZSIGMA1   
  ZCOEFF3 = 2.0_JPRB * ZFVENTR1 * SQRT(RPI)
  ZCOEFF4 = 2.0_JPRB * RPI**((3._JPRB-ZNU2)/8._JPRB) * ZFVENTR2 * SQRT(ZNU1) &
   & * (ZRHOREF**0.2_JPRB) * GAMMA((ZNU2+5._JPRB)/2.0_JPRB)   
  ZCOEFF5 = 4._JPRB * ZFVENTS1 / (2.0_JPRB * ZSIGMA1)**ZEXP4 
  ZCOEFF6 = 5.784_JPRB * 4._JPRB * ZFVENTS2 * SQRT(ZTAU1) &
   & * (ZRHOREF**0.2_JPRB) * GAMMA((ZTAU2+5._JPRB)/2.0_JPRB) &
   & / (2.0_JPRB * ZSIGMA1)**((ZTAU2+5._JPRB)/6._JPRB)   
      !
  IF (LNEIGE) THEN
    ZNEIGE=1.0_JPRB
  ELSE
    ZNEIGE=0.0_JPRB
  ENDIF
      !
      ! ---------------
      ! Initializations
      ! ---------------
      !
  ZZMELT(:) = -1.E+20_JPRB
      !
  ZFPLS(:,:) = 0.0_JPRB
  ZMELTED(:,:) = 0.0_JPRB
  ZFROZEN(:,:) = 1.0_JPRB
  ZQPOUT(:,:) = 0.0_JPRB
  ZTQEVAPP(:,:) = 0.0_JPRB
      !
  DO JLEV = KTDIA-1, KFLEV
    DO JLON = KIDIA, KFDIA
      ZALTIH(JLON,JLEV) = PAPHI(JLON,JLEV) / RG 
    ENDDO
  ENDDO
    !
    ! ==========================
    ! COMPUTE DENSITY, THICKNESS
    ! ==========================
    !
  DO JLEV = KTDIA, KFLEV
    DO JLON = KIDIA, KFDIA
      ZDPSG(JLON,JLEV) = PDELP(JLON,JLEV) / RG
      ZDELT(JLON,JLEV) = PT(JLON,JLEV) - RTT
      ZRHO(JLON,JLEV) = PAPRSF(JLON,JLEV) / PR(JLON,JLEV)&
       & / PT(JLON,JLEV)  
      ZQPR(JLON,JLEV) = PQPINI(JLON,JLEV)
    ENDDO    
  ENDDO    
    !
    ! ==================
    ! FIND MELTING LEVEL
    ! ==================
    !
  JTDIA = MAX(KTDIA,2)
  DO JLEV = JTDIA, KFLEV
    DO JLON = KIDIA, KFDIA
      IF (PT(JLON,JLEV-1) < ZTMELT .AND. &
         & PT(JLON,JLEV)  >= ZTMELT .AND. &
         & ZMELTED(JLON,JLEV-1) == 0.0_JPRB) THEN  
        ZZMELT(JLON)=ZALTIH(JLON,JLEV-1)
        ZMELTED(JLON,JLEV)=1.0_JPRB
      ELSE
        ZMELTED(JLON,JLEV) = ZMELTED(JLON,JLEV-1)
      ENDIF
    ENDDO
  ENDDO
     !
     ! ======================================
     ! OTHER INITIALIZATIONS FOR MICROPHYSICS
     ! ======================================
     !
  DO JLEV=KTDIA,KFLEV
    DO JLON=KIDIA,KFDIA
       !
      ZFROZEN(JLON,JLEV) = 1.0_JPRB - ZMELTED(JLON,JLEV)
       !
      ZFVEL(JLON,JLEV) = ZFVELS * ZFROZEN(JLON,JLEV) &
       & + ZFVELR * ZMELTED(JLON,JLEV)
       !
       ! -----------------------------------------
       ! Partitioning liquid/ice cloud condensate.
       ! -----------------------------------------
       !
      ZDELTA(JLON,JLEV) = ZNEIGE * 0.5_JPRB &
       & * (1.0_JPRB + SIGN(1.0_JPRB,-ZDELT(JLON,JLEV)))  
      ZICE = ZNEIGE * FONICE(PT(JLON,JLEV))
       !
       ! -----------------------------------------------------------
       ! Efficiency for ice aggregation as a function of temperature.
       ! -----------------------------------------------------------
      ZEFFA(JLON,JLEV) = EXP(0.025_JPRB * ZDELT(JLON,JLEV))
       !
       ! ---------------------------------------------------------
       ! Intercept parameter for ice as a function of temperature.
       ! ---------------------------------------------------------
      ZNS(JLON,JLEV) = RNINTS * EXP(-0.1222_JPRB * ZDELT(JLON,JLEV))
       !
      ZQC(JLON,JLEV) = PQC(JLON,JLEV) &
       & -(PAUTOL(JLON,JLEV)+PAUTOI(JLON,JLEV))*TSPHY
      ZQL(JLON,JLEV) = MAX(0.0_JPRB,ZQC(JLON,JLEV)*(1.0_JPRB-ZICE))
      ZQI(JLON,JLEV) = MAX(0.0_JPRB,ZQC(JLON,JLEV)*ZICE)
      !
      !It would be more logical to have following expressions for zql/i
      !
      !ZQL(JLON,JLEV) = MAX(0.0_JPRB,PQC(JLON,JLEV)*(1.0_JPRB-ZICE) &
      ! & -PAUTOL(JLON,JLEV)*TSPHY)
      !ZQI(JLON,JLEV) = MAX(0.0_JPRB,PQC(JLON,JLEV)*ZICE &
      ! & -PAUTOI(JLON,JLEV)*TSPHY)
       !
      ZCLEAR = 1.0_JPRB - PNEB(JLON,JLEV)
      ZKDIFF = 2.E-5_JPRB * ZPREF / PAPRSF(JLON,JLEV)
      ZFACT3 = (ZSQTVIS * ZKDIFF)**ZEXP1
      ZFACT4 = RV * PT(JLON,JLEV) / ZKDIFF

       ! -----------------------
       ! For evaporation of rain
       ! -----------------------
      ZESW = FOEW(PT(JLON,JLEV),0.0_JPRB)
      ZQSATW = FOQS(ZESW/PAPRSF(JLON,JLEV))
      ZSSATW = 1.0_JPRB - PQ(JLON,JLEV)/ZQSATW
       !
      ZCONDT = ( FOLH(PT(JLON,JLEV),0.0_JPRB)/PT(JLON,JLEV) )**2 /ZCDARV
      ZDIFFV = ZFACT4 / ZESW
       !
      ZCEV = ZSSATW * ZCLEAR * RNINTR &
       & / ZRHO(JLON,JLEV) / (ZCONDT + ZDIFFV)  
      ZCEV = MAX(0.0_JPRB,ZCEV)
      ZCEV1(JLON,JLEV) = ZCEV * ZCOEFF3 
      ZCEV2(JLON,JLEV) = ZCEV * ZCOEFF4 / ZFACT3
       !
       ! -----------------------
       ! For sublimation of snow
       ! -----------------------
      ZES = FOEW(PT(JLON,JLEV),1.0_JPRB)
      ZQSATI = FOQS(ZES/PAPRSF(JLON,JLEV))
      ZSSATI = 1.0_JPRB - PQ(JLON,JLEV)/ZQSATI
       !
      ZCONDT = ( FOLH(PT(JLON,JLEV),1.0_JPRB)/PT(JLON,JLEV) )**2 /ZCDARV
      ZDIFFV = ZFACT4 / ZES
       !
      ZCSU = ZSSATI * ZCLEAR * ZNS(JLON,JLEV) &
       & / ZRHO(JLON,JLEV) / (ZCONDT + ZDIFFV)  
      ZCSU = MAX(0.0_JPRB,ZCSU)
      ZCSU1(JLON,JLEV) = ZCSU * ZCOEFF5
      ZCSU2(JLON,JLEV) = ZCSU * ZCOEFF6 / ZFACT3
       !
       ! ---------------------
       ! Compute subsaturation
       ! ---------------------
      ZSUBSA(JLON,JLEV) = ZMELTED(JLON,JLEV) * (ZQSATW - PQ(JLON,JLEV)) &
       & + ZFROZEN(JLON,JLEV) * (ZQSATI - PQ(JLON,JLEV))  
      ZSUBSA(JLON,JLEV) = MAX(0.0_JPRB,ZSUBSA(JLON,JLEV)) / TSPHY
       !
       ! ------------------------
       ! For collection processes
       ! ------------------------
      ZRHORAT = ( ZRHOREF / ZRHO(JLON,JLEV) )**0.4_JPRB
      ZCACC(JLON,JLEV) = ZCOEFF1 * ZRHORAT
      ZCRIM(JLON,JLEV) = ZCOEFF2 * ZRHORAT 
      ZCAGG(JLON,JLEV) = ZCRIM(JLON,JLEV) * ZEFFA(JLON,JLEV)
       !
    ENDDO
  ENDDO
    !
    ! =============================================
    ! PERFORM LAGRANGIAN ADVECTION OF PRECIPITATION
    ! =============================================
    !
    !-- -- -- -- -- --
  DO JLEV=KTDIA,KFLEV  
    !-- -- -- -- -- --
      ! 
    DO JLON=KIDIA,KFDIA
       !
       ! ------------
       ! TOP OF LAYER
       ! ------------
       !
      IF (ZALTIH(JLON,JLEV-1) < ZZMELT(JLON)) THEN
        ZZTOP(JLON) = ZALTIH(JLON,JLEV-1) + TSPHY * ZFVELR 
        IF (ZZTOP(JLON) >= ZZMELT(JLON)) THEN  
          ZZTOP(JLON) = ZZMELT(JLON) &
           & + (TSPHY - (ZZMELT(JLON)-ZALTIH(JLON,JLEV-1))&
           & / ZFVELR ) * ZFVELS  
        ENDIF
      ELSE
        ZZTOP(JLON) = ZALTIH(JLON,JLEV-1) + TSPHY * ZFVELS
      ENDIF

      ZZTOP(JLON) = MIN(ZALTIH(JLON,KTDIA-1),ZZTOP(JLON))
       !
       ! ---------------
       ! BOTTOM OF LAYER
       ! ---------------
       !
      IF (ZALTIH(JLON,JLEV) < ZZMELT(JLON)) THEN
        ZZBOT(JLON) = ZALTIH(JLON,JLEV) + ZFVELR * TSPHY
        IF (ZZBOT(JLON) >= ZZMELT(JLON)) THEN  
          ZZBOT(JLON) = ZZMELT(JLON) &
           & + (TSPHY-(ZZMELT(JLON)-ZALTIH(JLON,JLEV))&
           & / ZFVELR ) * ZFVELS  
        ENDIF
      ELSE
        ZZBOT(JLON) = ZALTIH(JLON,JLEV) + ZFVELS * TSPHY
      ENDIF
       !
      ZZBOT(JLON) = MIN(ZALTIH(JLON,KTDIA-1),ZZBOT(JLON))
       !
    ENDDO ! JLON=KIDIA,KFDIA
      !
      ! =================================================
      ! COMPUTE PRECIPITATION CONTENT AT THE ORIGIN POINT
      ! AND PRECIPITATION FLUX DOWN TO THE TARGET LAYER.
      ! COMPUTE AVERAGE PRECIPITATION CONTENT FOR USE IN
      ! COLLECTION AND EVAPORATION CALCULATIONS. 
      ! =================================================
      ! 
    ZQPTOT(:) = 0.0_JPRB
    ZSUM(:) = 0.0_JPRB
      !
    DO JK = KTDIA, JLEV
      DO JLON = KIDIA, KFDIA
         !
        ZDZ1(JLON,JK) = MAX(0.0_JPRB, MIN(ZZTOP(JLON), ZALTIH(JLON,JK-1)) &
         & - MAX(ZZBOT(JLON), ZALTIH(JLON,JK)) )
        ZDZ2(JLON,JK) = MAX(0.0_JPRB, MIN(ZZTOP(JLON), ZALTIH(JLON,JK-1)) &
         & - ZALTIH(JLON,JK))
        ZSUM(JLON) = ZSUM(JLON) + ZDZ2(JLON,JK) / ZFVEL(JLON,JK)
         !
      ENDDO
    ENDDO
      !
    DO JLON = KIDIA, KFDIA
       !
      ZQRAUTO(JLON) = ( PAUTOL(JLON,JLEV) + PAUTOI(JLON,JLEV) ) &
       & * ZDPSG(JLON,JLEV) * TSPHY / ZSUM(JLON)
       !
    ENDDO
      !
    DO JK = KTDIA, JLEV
      DO JLON = KIDIA, KFDIA
         !
        ZQPR(JLON,JK) = ZQPR(JLON,JK) &
         & + ZQRAUTO(JLON) / ( ZRHO(JLON,JK) * ZFVEL(JLON,JK) )
        ZQPTOT(JLON) = ZQPTOT(JLON) &
         & + ZRHO(JLON,JK) * ZQPR(JLON,JK) * ZDZ2(JLON,JK)
         !
      ENDDO
    ENDDO
      !
    DO JLON = KIDIA, KFDIA
         !
      ZDZ = ZZTOP(JLON) - ZALTIH(JLON,JLEV)
      ZQPEFF = ZQPTOT(JLON) / ZDZ
         !
      ZQR = MAX(0.0_JPRB, ZQPEFF * ZMELTED(JLON,JLEV))
      ZQS = MAX(0.0_JPRB, ZQPEFF * ZFROZEN(JLON,JLEV))
         !
      IF (LEVAPP) THEN
           !
           ! ----------------------------------------
           ! Evaporation/Sublimation of precipitation
           ! ----------------------------------------
           !
        ZQRNR =  ZQR / ZNRHOW
        ZQSNS =  ZQS / ZNS(JLON,JLEV)
        ZEVAPP = ZCEV1(JLON,JLEV) * SQRT(ZQRNR) &
         & + ZCEV2(JLON,JLEV) * ZQRNR**ZEXP6 &
         & + ZCSU1(JLON,JLEV) * ZQSNS**ZEXP4 &
         & + ZCSU2(JLON,JLEV) * ZQSNS  
           !
        ZTQEVAPP(JLON,JLEV) = MAX(0.0_JPRB, MIN( ZQPTOT(JLON) / TSPHY,  &
         & ZEVAPP * ZDPSG(JLON,JLEV), ZSUBSA(JLON,JLEV) * ZDPSG(JLON,JLEV) ))   
           !
        ZEVAPP = ZTQEVAPP(JLON,JLEV) / ZDZ * TSPHY
        ZQR = ZQR - ZEVAPP * ZMELTED(JLON,JLEV)
        ZQS = ZQS - ZEVAPP * ZFROZEN(JLON,JLEV)
           !
      ENDIF
         !
      IF (LCOLLEC) THEN
           !
           ! ----------------------------------------
           ! Collection of cloud liquid water by rain
           ! ----------------------------------------
        ZACCR = ZQL(JLON,JLEV)*(1.0_JPRB-EXP(-ZCACC(JLON,JLEV) * ZQR * TSPHY)) / TSPHY
           !
           ! -------------------------------
           ! Collection of cloud ice by snow
           ! -------------------------------
        ZAGGR = ZQI(JLON,JLEV)*(1.0_JPRB-EXP(-ZCAGG(JLON,JLEV) * ZQS * TSPHY)) / TSPHY
           !
           ! ----------------------------------------
           ! Collection of cloud liquid water by snow
           ! ----------------------------------------
        ZRIMI = ZQL(JLON,JLEV)*(1.0_JPRB-EXP(-ZCRIM(JLON,JLEV) * ZQS * TSPHY)) / TSPHY
           !
      ELSE
        ZACCR = 0.0_JPRB
        ZAGGR = 0.0_JPRB
        ZRIMI = 0.0_JPRB
      ENDIF
         !
         ! ----------------------------
         ! Sum up collection processes
         ! ----------------------------
      ZTCOLL(JLON,JLEV) = ZACCR + ZAGGR + ZRIMI
      ZRATCOL = ZAGGR / MAX(ZEPS,ZTCOLL(JLON,JLEV))
      ZTCOLL(JLON,JLEV) = MAX(0.0_JPRB, &
       & MIN(ZTCOLL(JLON,JLEV), ZQC(JLON,JLEV) / TSPHY))  
      ZTCOLL(JLON,JLEV) = ZTCOLL(JLON,JLEV) * ZDPSG(JLON,JLEV)
         !
      ZQFPFPL(JLON,JLEV) = ZTCOLL(JLON,JLEV) * ( 1.0_JPRB - ZRATCOL ) &
       & + ZDPSG(JLON,JLEV) * PAUTOL(JLON,JLEV)
      ZQFPFPN(JLON,JLEV) = ZTCOLL(JLON,JLEV) * ZRATCOL &
       & + ZDPSG(JLON,JLEV) * PAUTOI(JLON,JLEV)
         !
         ! ----------------------------
         ! Contribution of collection and evaporation
         ! ----------------------------
      ZEVACOL(JLON,JLEV) = ( ZTCOLL(JLON,JLEV) - ZTQEVAPP(JLON,JLEV) ) &
         & * TSPHY / MAX(ZEPS,ZQPTOT(JLON))
         !
    ENDDO ! JLON = KIDIA, KFDIA
      !
    ZQPTOT(:) = 0.0_JPRB
      !
    DO JK = KTDIA, JLEV
      DO JLON = KIDIA, KFDIA
         !
        ZQPR(JLON,JK) = ZQPR(JLON,JK) * ( 1.0_JPRB + ZEVACOL(JLON,JLEV) )
        ZRHOQPR = ZRHO(JLON,JK) * ZQPR(JLON,JK)
        ZQPOUT(JLON,JLEV) = ZQPOUT(JLON,JLEV) + ZRHOQPR * ZDZ1(JLON,JK)
        ZQPTOT(JLON)      = ZQPTOT(JLON)      + ZRHOQPR * ZDZ2(JLON,JK)
         !
      ENDDO
    ENDDO

    DO JLON = KIDIA, KFDIA
      ZFPLS(JLON,JLEV) = ( ZQPTOT(JLON) - ZQPOUT(JLON,JLEV) ) / TSPHY
      ZQPOUT(JLON,JLEV) = ZQPOUT(JLON,JLEV) / ZDPSG(JLON,JLEV)
    ENDDO

    !-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
  ENDDO ! LEV=1,KFLEV : end of lagragian advection 
    !-- -- -- -- -- -- -- -- -- -- -- -- -- -- -- -- --
    !
    ! ================================================================
    ! COMPUTE FLUX ASSOCIATED TO FALLING OF PRECIPITATION
    ! COMPUTE FLUX ASSOCIATED TO COLLECTION BY PRECIPITATION
    ! COMPUTE FLUX ASSOCIATED TO EVAPORATION/SUBLIMATION OF PRECIP.
    ! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
    ! ALL THESE FLUXES WILL BE USED IN CPTEND, TO COMPUTE TENDENCIES.
    ! ================================================================
    ! 
  DO JLEV = KTDIA, KFLEV
    DO JLON = KIDIA, KFDIA
      ZDPSGDT = ZDPSG(JLON,JLEV) / TSPHY
        !
      PFADVP(JLON,JLEV) = PFADVP(JLON,JLEV-1) - ZDPSGDT &
       & * ( ZQPOUT(JLON,JLEV) - PQPINI(JLON,JLEV) )   
        !
      PFPEVPP(JLON,JLEV) = PFPEVPP(JLON,JLEV-1) - ZTQEVAPP(JLON,JLEV)
        !
      PFPFPL(JLON,JLEV) = PFPFPL(JLON,JLEV-1) - ZQFPFPL(JLON,JLEV)
      PFPFPN(JLON,JLEV) = PFPFPN(JLON,JLEV-1) - ZQFPFPN(JLON,JLEV)
        !
      PFPLSL(JLON,JLEV) = ZFPLS(JLON,JLEV) * ZMELTED(JLON,JLEV)
      PFPLSN(JLON,JLEV) = ZFPLS(JLON,JLEV) * ZFROZEN(JLON,JLEV)
        !
    ENDDO
  ENDDO
    !
    ! ===========================================
    ! COMPUTE HEAT FLUX DUE TO MELTING OF SNOW 
    ! AND EVAPORATION OF PRECIPITATION :
    ! ===========================================
    !
  ZQ2MLT(:) = 0.0_JPRB
    !
  DO JLEV = KTDIA, KFLEV
    DO JLON = KIDIA, KFDIA
      ZLHFUS = FOLH(PT(JLON,JLEV),1.0_JPRB) - FOLH(PT(JLON,JLEV),0.0_JPRB)
      ZQMLTX = ZDPSG(JLON,JLEV) * PCP(JLON,JLEV) * ZDELT(JLON,JLEV) &
       & * (1.0_JPRB - ZDELTA(JLON,JLEV)) / ZLHFUS / TSPHY  
      ZQ2MLT(JLON) = ZQ2MLT(JLON) + PFPLSN(JLON,JLEV-1) &
       & * ABS(ZMELTED(JLON,JLEV) - ZMELTED(JLON,JLEV-1))  
      ZQMELTED = MIN( ZQ2MLT(JLON), ZQMLTX)
      ZQ2MLT(JLON) = ZQ2MLT(JLON) - ZQMELTED 
        !
      PFHMLTS(JLON,JLEV) = PFHMLTS(JLON,JLEV-1) - ZLHFUS * ( ZQMELTED &
       & - ZFROZEN(JLON,JLEV) * ZQFPFPL(JLON,JLEV) &
       & + ZMELTED(JLON,JLEV) * ZQFPFPN(JLON,JLEV) )
        !
      PFHEVPP(JLON,JLEV) = PFHEVPP(JLON,JLEV-1) - ZTQEVAPP(JLON,JLEV) &
       & * FOLH(PT(JLON,JLEV),ZFROZEN(JLON,JLEV))   
    ENDDO
  ENDDO

!- - - - - - - - - - - - - - - - - - - - - - -
ENDIF  ! End of test on TSPHY > 0.0_JPRB
!- - - - - - - - - - - - - - - - - - - - - - -

IF (LHOOK) CALL DR_HOOK('ADVPRC',1,ZHOOK_HANDLE)
END SUBROUTINE ADVPRC 
