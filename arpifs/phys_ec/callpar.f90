      SUBROUTINE CALLPAR (KIDIA,KFDIA,KLON,KLEVS,KLEVXP,KFLDXP,KFLDXP2
     & , KLEVX,KFLDX,KFLDX2,KVRADF
     & , KTDIA,KLEV,KPOSI,KSTART,KSTEP,KVCLIS
!-----------------------------------------------------------------------
! - INPUT .
     & , PAPHI,   PAPRS,  PAPHIF, PAPRSF, PDELP
     & , PU   ,   PV   ,  PT    , PQ    , PO3    ,PL    ,PI   ,PA ,PCP
     & , PSNS ,   PTSA ,  PWL   , PTL   , PWSA   ,PEXTRP, PXTRP2
     & , PVERVEL, PRS1 ,  PUSTR , PVSTR , PAHFS  ,PEVAP , PCHAR
     & , PRSF1,   PCLON,  PSLON,  PALBF,  PRCORI ,PEMISF, PLSM, PVEG
     & , PGZ0MCL, PMU0,   PMU0M,  PHSTD , PGAMMA , PTHETA, PSIG 
     & , PASQ,   PLZ0HCL, PGEMU,  PKOZO
     & , PSTOPHU,PSTOPHV,PSTOPHT,PSTOPHQ
! - UPDATED
     & , PTENU,   PTENV,  PTENT,  PTENQ, PTENO3,  PTENL,  PTENI, PTENA
     & , PEMTD,   PEMTU,  PTRSO,  PNTOP,  PNBAS,  PACPR
! - OUTPUT .
     & , PDIFCQ, PDIFCS, PDIFTQ, PDIFTS, PFCQNG, PFPLCL, PFPLCN, PFPLSL
     & , PFPLSN, PFHPCL, PFHPCN, PFHPSL, PFHPSN, PFRSO,  PFRSOC
     & , PFRSOD
     & , PFRTH , PFRTHC, PFRTHD
     & , PSTRCU, PSTRCV, PSTRDU, PSTRDV, PSTRTU, PSTRTV
     & , PDIFTQN,PDIFTQL,PFCCQN, PFCCQL, PFCSQN, PFCSQL, PFCQLNG
     & , PFCQNNG,PNEB,   PQICE,  PQLI,   PQSAT,  PEXTRA, PEXTR2
     & , PALB,   PEMIS,  PCLFR,  PCLLW,  PCLIW
     & , PFTG12, PFWEV,  PFWSB,  PFWG12, PFWMLT, PGZ0M , PLZ0H
     & , PFWROD, PFWRO1, PFTLHEV,PFTLHSB
     & , PUCFL,  PVCFL,  PTCFL,  PDCFL, PQCFL
     & , PCCC,   PLCC,   PMCC,   PHCC,   PTCC
     & , PVDIS,  PVDISG, PUSTRG, PVSTRG
     & , PSNSE1, PTSAE1, PWLE1,  PTLE1,  PWSAE1, PEXTRE1,PXTR2E1
     & , PUW   , PVW )

!**** *CALLPAR * - CALL ECMWF PHYSICS

!     PURPOSE.
!     --------
!     - CALL THE SUBROUTINES OF THE E.C.M.W.F. PHYSICS PACKAGE.

!**   Interface.
!     ----------
!        *CALL* *CALLPAR*

!-----------------------------------------------------------------------

! -   INPUT ARGUMENTS.
!     -------------------

! - DIMENSIONS ETC.

! KIDIA   : START OF HORIZONTAL LOOP
! KFDIA   : START OF HORIZONTAL LOOP
! KLON    : HORIZONTAL DIMENSION
! KLEVS   : NUMBER OF LEVELS IN SOIL
! KLEVXP  : NUMBER OF LEVELS IN EXTRA MULTI-LEVEL PROGNOSTIC FIELDS
! KFLDXP  : NUMBER OF VARIABLES IN EXTRA MULTI-LEVEL PROGNOSTIC FIELDS
! KFLDXP2 : NUMBER OF VARIABLES IN EXTRA PROGNOSTIC FIELDS
! KLEVX   : NUMBER OF LEVELS IN EXTRA MULTI-LEVEL DIAGNOSTIC FIELDS
! KFLDX   : NUMBER OF VARIABLES IN EXTRA MULTI-LEVEL DIAGNOSTIC FIELDS
! KFLDX2  : NUMBER OF VARIABLES IN EXTRA DIAGNOSTIC FIELDS
! KTDIA   : START OF THE VERTICAL LOOP IN THE PHYSICS
!            (IF SOME LEVELS ARE SKIPPED AT THE TOP OF THE MODEL).
! KLEV    : END OF VERTICAL LOOP AND VERTICAL DIMENSION
! KSTART  : FIRST STEP OF MODEL
! KSTEP   : CURRENT TIME STEP
! KVRADF  : NUMBER OF RADIATIVE VARIABLES
! KPOSI   : AID TO DEBUG (OBSOLESCENT)

! - 2D (0:KLEV) .

! PAPHI      : GEOPOTENTIAL ON HALF-LEVELS.
! PAPRS      : PRESSURE ON HALF-LEVELS.
! PRS1       : PROVISIONAL T+DT PRESSURE ON HALF LEVELS

! - 2D (1:KLEV) .

! PAPHIF     : GEOPOTENTIAL ON FULL LEVELS.
! PAPRSF     : PRESSURE ON FULL LEVELS.
! PDELP      : LAYER THICKNESS IN PRESSURE UNITS.
! PU         : X-COMPONENT OF WIND.
! PV         : Y-COMPONENT OF WIND.
! PT         : TEMPERATURE.
! PQ         : SPECIFIC HUMIDITY OF WATER VAPOUR.
! PO3        : OZONE MIXING RATIO (ECMWF PROGNOSTIC OZONE)
! PL         : CLOUD WATER
! PI         : CLOUD ICE WATER
! PA         : CLOUD FRACTION
! PCP        : SPECIFIC HEAT AT CONSTANT PRESSURE FOR AIR.
! PVERVEL    : VERTICAL VELOCITY
! PRSF1      : PROVISIONAL T+DT PRESSURE ON FULL LEVELS
! PUSTR      : U SURFACE STRESS
! PVSTR      : V SURFACE STRESS
! PAHFS      : SURFACE SENSIBLE HEAT FLUX
! PEVAP      : SURFACE MOISTURE FLUX
! PCHAR      : CHARNOCK PARAMETER FOR THE SURFACE 

! - 1D (PROGNOSTIC QUANTITIES) .

! PSNS       : MASS OF SNOW PER UNIT SURFACE.
! PTSA       : MULTI-LAYER SOIL TEMPERATURE
! PWSA       : MULTI-LAYER SOIL WETNESS
! PWL        : SKIN RESERVOIR WATER CONTENT
! PTL        : SKIN (BRIGHTNESS) TEMPERATURE
! PEXTRP     : EXTRA MULTI-LAYER FIELDS
! PXTRP2     ; EXTRA FIELDS

! - 1D (GEOGRAPHICAL DISTRIBUTION) .

! PCLON      : COSINE OF LONGITUDE
! PSLON      : SINE   OF LONGITUDE
! PALBF      : BACKGROUND SURFACE SHORTWAVE ALBEDO (SNOW-FREE).
! PRCORI     : CORIOLIS PARAMETER.
! PEMISF     : BACKGROUND SURFACE LONGWAVE EMISSIVITY (SNOW-FREE).
! PLSM       : LAND/SEA MASK.
! PVEG       : FRACTIONAL COVER BY VEGETATION.
! PGZ0MCL    : GRAVITY * ROUGHNESS LENGTH
! PMU0       : LOCAL COSINE OF INSTANTANEOUS SOLAR ZENITH ANGLE.
! PMU0M      : LOCAL COSINE OF INSTANTANEOUS MEAN SOLAR ZENITH ANGLE.
! PSIG       : MEAN SUBGRID SLOPE
! PGAMMA     : ANISOTROPY OF SUBGRID OROGRAPHY ("ASPECT RATIO")
! PTHETA     : DIRECTION (ANGLE) WHERE MEAN SQUARE GRADIENT IS LARGEST
! PHSTD      : STANDARD DEVIATION OF SUBGRID OROGRAPHY
! PASQ       : APPARENT SURFACE HUMIDITY
! PLZ0HCL    : LOGARITHM OF ROUGHNESS LENGTH FOR HEAT
! PGEMU      : SINE OF LATITUDE

! - 1D (OTHER) .


!-----------------------------------------------------------------------

! -   UPDATED ARGUMENTS.
!     --------------------

! - 2D (1:KLEV) .

! PTENU      : TENDENCY OF U-COMP. OF WIND.
! PTENV      : TENDENCY OF V-COMP. OF WIND.
! PTENT      : TENDENCY OF TEMPERATURE.
! PTENQ      : TENDENCY OF HUMIDITY
! PTENO3     : TENDENCY OF OZONE MIXING RATIO (ECMWF PROG. OZONE)
! PTENL      : TENDENCY OF CLOUD WATER
! PTENI      : TENDENCY OF CLOUD ICE WATER
! PTENA      : TENDENCY OF CLOUD FRACTION
! PEMTD      : DOWNWARD LONGWAVE EMISSIVITY
! PEMTU      : UPWARD   LONGWAVE EMISSIVITY
! PTRSO      : SHORTWAVE TRANSMISSIVITY
! PNTOP      : CONVECTIVE CLOUD TOP INDEX (TO BE CONVERTED TO INTEGER)
! PNBAS      : CONVECTIVE CLOUD BASE INDEX (TO BE CONVERTED TO INTEGER)
! PACPR      : CONVECTIVE RAINFALL ACCUMULATED BETWEEN TWO
!              (FULL) RADIATION TIME STEPS
!-----------------------------------------------------------------------

! -   OUTPUT ARGUMENTS.
!     --------------------

! - 2D (0:KLEV) FLUXES .

! PDIFCQ     : CONVECTIVE FLUX OF SPECIFIC HUMIDITY (NOT RAIN/SNOW).
! PDIFCS     : CONVECTIVE FLUX OF ENTHALPY (NOT RAIN/SNOW).
! PDIFTQ     : TURBULENT FLUX (INC. Q NEGATIVE) OF SPECIFIC HUMIDITY.
! PDIFTQN    : TURBULENT FLUX (INC. Q NEGATIVE) OF SOLID WATER.
! PDIFTQL    : TURBULENT FLUX (INC. Q NEGATIVE) OF LIQUID WATER.
! PDIFTS     : TURBULENT FLUX OF ENTHALPY (OR DRY STATIC ENERGY).
! PFCCQN     : CONVECTIVE CONDENSATION FLUX FOR ICE.
! PFCCQL     : CONVECTIVE CONDENSATION FLUX FOR LIQUID WATER.
! PFCQNG     : PSEUDO-FLUX OF WATER TO CORRECT FOR Q<0.
! PFCQNNG    : PSEUDO-FLUX OF ICE TO CORRECT FOR QI<0.
! PFCQLNG    : PSEUDO-FLUX OF LIQUID WATER TO CORRECT FOR QL<0.
! PFHPCL     : ENTHALPY FLUX OF CONVECTIVE PRECIPITATION AS RAIN.
! PFHPCN     : ENTHALPY FLUX OF CONVECTIVE PRECIPITATION AS SNOW.
! PFHPSL     : ENTHALPY FLUX OF STRATIFORM PRECIPITATION AS RAIN.
! PFHPSN     : ENTHALPY FLUX OF STRATIFORM PRECIPITATION AS SNOW.
! PFPLCL     : CONVECTIVE PRECIPITATION AS RAIN.
! PFPLCN     : CONVECTIVE PRECIPITATION AS SNOW.
! PFPLSL     : STRATIFORM PRECIPITATION AS RAIN.
! PFPLSN     : STRATIFORM PRECIPITATION AS SNOW.
! PFRSO      : SHORTWAVE RADIATIVE FLUX.
! PFRTH      : LONGWAVE RADIATIVE FLUX.
! PFCSQN     : STRATIFORM CONDENSATION FLUX FOR ICE.
! PFCSQL     : STRATIFORM CONDENSATION FLUX FOR LIQUID WATER.
! PSTRCU     : CONVECTIVE FLUX OF MOMENTUM "U".
! PSTRCV     : CONVECTIVE FLUX OF MOMENTUM "V".
! PSTRDU     : GRAVITY WAVE DRAG FLUX "U".
! PSTRDV     : GRAVITY WAVE DRAG FLUX "V".
! PSTRTU     : TURBULENT FLUX OF MOMENTUM "U".
! PSTRTV     : TURBULENT FLUX OF MOMENTUM "V".

! - 2D (1:KLEV) .

! PNEB       : FRACTIONAL CLOUDINESS FOR RADIATION.
! PQICE      : SPECIFIC HUMIDITY OF SOLID WATER FOR RADIATION.
! PQLI       : SPECIFIC HUMIDITY OF LIQUID WATER FOR RADIATION.
! PQSAT      : SPECIFIC HUMIDITY AT SATURATION.

! - 2D (CLOUD AND RADIATION I/O )

! PCLFR      : CLOUD FRACTIONAL COVER
! PCLLW      : CLOUD LIQUID WATER
! PCLIW      : CLOUD ICE WATER

! - 2D (0:1)
! PFRSOC     : SHORTWAVE CLEAR SKY RADIATIVE FLUX
! PFRTHC     : LONGWAVE CLEAR SKY RADIATIVE FLUX
! - 2D 
! PFRSOD     : DOWNWARD SHORTWAVE RADIATIVE FLUX AT SURFACE
! PFRTHD     : DOWNWARD LONGWAVE RADIATIVE FLUX AT SURFACE

! - 1D (TENDENCIES FROM SURFACE SCHEME)

! PSNSE1     : OF SNOW MASS PER UNIT SURFACE
! PWLE1      : OF SKIN RESERVOIR WATER CONTENT
! PTLE1      : OF SKIN TEMPERATURE
! PTSAE1     : OF MULTI-LAYER SOIL TEMPERATURE
! PWSAE1     : OF MULTI-LAYER SOIL WETNESS
! PEXTRE1    : OF EXTRA MULTI-LAYER VARIABLES
! PXTR2E1    : OF EXTRA VARIABLES

! - 1D (DIAGNOSTIC) .

! PALB       : MODEL SURFACE SHORTWAVE ALBEDO.
! PEMIS      : MODEL SURFACE LONGWAVE EMISSIVITY.
! PFTLHEV    : SURFACE LATENT HEAT FLUX (SNOW FREE FRACTION)
! PFTLHSB    : SURFACE LATENT HEAT FLUX (SNOW COVERED FRACTION)
! PFTG12     : HEAT FLUX FROM LAYER 1 TO 2
! PFWEV      : SURFACE WATER VAPOUR FLUX (EVAPORATION)
! PFWSB      : SURFACE WATER VAPOUR FLUX (SUBLIMATION)
! PFWG12     : WATER FLUX FROM LAYER 1 TO 2
! PFWMLT     : WATER FLUX CORRESPONDING TO SURFACE SNOW MELT.
! PGZ0M      : G * ROUGHNESS LENGTH (CURRENT).
! PLZ0H      : LOGARITHM OF ROUGHNESS LENGTH FOR HEAT (CURRENT)
! PFWROD     : RUN-OFF FLUX AT DEEPER LAYERS (2-4)
! PFWRO1     : RUN-OFF FLUX AT LAYER 1
! PUCFL      : U-COMPONENT OF WIND AT 10 METERS (DIAGNOSTIC).
! PVCFL      : V-COMPONENT OF WIND AT 10 METERS (DIAGNOSTIC).
! PTCFL      : TEMPERATURE AT 2 METERS (DIAGNOSTIC).
! PDCFL      : DEW POINT TEMPERATURE AT 2 METERS (DIAGNOSTIC).
! PQCFL      : SPECIFIC HUMIDITY AT 2 METERS (DIAGNOSTIC).
! PCCC       : CONVECTIVE CLOUD COVER
! PLCC       : LOW CLOUD COVER
! PMCC       : MEDIUM CLOUD COVER
! PHCC       : HIGH CLOUD COVER
! PTCC       : TOTAL CLOUD COVER
! PVDIS      : TURBULENT DISSIPATION
! PVDISG     : GRAVITY WAVE DRAG DISSIPATION
! PUSTRG     : GRAVITY WAVE DRAG SURFACE U-STRESS
! PVSTRG     : GRAVITY WAVE DRAG SURFACE V-STRESS
! PEXTRA     : EXTRA MULTI-LAYER FIELDS
! PEXTR2     : EXTRA FIELDS
! PUW        : U-COMPONENT OF WIND FOR WAVE MODEL
! PVW        : V-COMPONENT OF WIND FOR WAVE MODEL



!-----------------------------------------------------------------------

!     Externals.  RADSRF    -
!     ---------   SATUR     -
!                 CLDPP     -
!                 CLOUD     -
!                 RADHEATN  -
!                 RADHEAT   -
!                 VDFMAIN   -
!                 GWDRAG    -
!                 CUCALL    -
!                 CUCALLN   - 
!                 COND      -
!                 CLOUDSC   -
!                 METHOX    -
!                 QNEGAT    -
!                 SRFMAIN   -
!                 AMOZONE   -

!     Method. See documentation.
!     -------
!     Modifications.
!     --------------
!     ORIGINAL 93-10-04 M.HAMRUD/P.VITERBO (FROM APLPAR)
!     Modified 95-06-29 J-J Morcrette 2time-levels for radiation
!     Modified 96-04 A. Untch: call of ozone chemistry
!     Modified 96-09 D.Gregory : to use same convection routines
!           regardless of whether diagnostic or prognostic cloud scheme
!           is used
!     Modified 97-06-13 J. Bidlot : use of the Charnock parameter and
!                                   definition of surface wind for the
!                                   wave model. 
!     Modified 97-11 R Buizza-L Isaksen-M Miller for stochastic physics
!     Modified 98-04 C Jakob for methane oxidation
!     Modified 98-05-26 E. Holm: Order of ozone and outputfields in call
!                                changed for consistency.
!-----------------------------------------------------------------------
!     ******************************************************************
!     ****** IDIOSYNCRASIES *** IDIOSYNCRASIES *** IDIOSYNCRASIES ******
!     ******************************************************************
!     ***  HEALTH WARNING:                                           ***
!     ***  ===============                                           ***
!     ***  NOTE THAT WITHIN THE E.C.M.W.F. PHYSICS HALF-LEVELS       ***
!     ***  ARE INDEXED FROM 1 TO NFLEVG+1 WHILE THEY ARE BETWEEN     ***
!     ***  0 AND NFLEVG IN THE REST OF THE MODEL. THE CHANGE IS TAKEN***
!     ***  CARE OF IN THE CALL TO THE VARIOUS SUBROUTINES OF THE     ***
!     ***  PHYSICS PACKAGE                                           ***
!     ***                                                            ***
!     ***    THIS IS SUPPOSED TO BE A "TEMPORARY" FEATURE TO BE      ***
!     ***    STRAIGHTENED OUT IN THE "NEAR" FUTURE                   ***
!     ******************************************************************
!     ******************************************************************
!     ***  NOTE THAT WITHIN THE E.C.M.W.F. PHYSICS TENDENCIES FROM A ***
!     ***  GIVEN ROUTINE ARE ADDED BEFORE ENTERING THE NEXT ONE.     ***
!     ***  THIS FEATURE CAN BE SUPPRESSED (FOR A MORE CONSISTENT     ***
!     ***  PHYSICS, A LA BLONDIN) BY SETTING LEZERO=.TRUE.           ***
!     ***                                                            ***
!     ***    THIS SHOULD ALLOW THE TESTING OF THE EFFECT OF THE      ***
!     ***    'ADJUSTMENT' WITHIN A TIME-STEP                         ***
!     ***                                                            ***
!     ***  NOTE THAT THIS CONFIGURATION WITH SEQUENTIAL INCREMENT OF ***
!     ***  VARIABLES CREATES (AMONG OTHER THINGS) AN INCOMPATIBILITY ***
!     ***  WITH THE NDPSFI=1 OPTION POSSIBLE WITH METEO-FRANCE PHYSICS**
!     ******************************************************************
!     ******************************************************************
!     ***  NOTE THAT WITHIN THE E.C.M.W.F. PHYSICS PACKAGE, SNOW     ***
!     ***  AND MOISTURE CONTENT ARE IN METERS OF WATER, THUS THE     ***
!     ***  CONVERSION FACTOR (1.E-3) FOR THE FIRST LAYER             ***
!     ******************************************************************
!     ******************************************************************
!     ***  MOREOVER, WATER IN DEEPER LAYERS HAS TO BE NORMALIZED TO  ***
!     ***  THE FIRST LAYER DEPTH                                     ***
!     ***  THIS IS EQUIVALENT TO A CHANGE OF UNITS FROM INTEGRATED   ***
!     ***  WATER UNITS (KG/M**2, USED EVERYWEHRE ELSE IN THE CODE)   ***
!     ***  TO VOLUMETRIC WATER UNITS (M/0.07M, USED IN THE PHYSICS)  ***
!     ******************************************************************
!     ******************************************************************


      USE YOMDYN   , ONLY : TSTEP
      USE YOMCT0   , ONLY : LTWOTL
      USE YOMPHY2  , ONLY : TSPHY
      USE YOEPHY   , ONLY : LECOND   ,LECUMF   ,LEDCLD   ,LEGWDG   ,
     &            LEQNGT   ,LERADI   ,LERADS   ,LESICE   ,LESURF   ,
     &            LEVDIF   ,LEZERO   ,LEPCLD   ,LEO3CH   ,LBUD23   ,
     &            LEMETHOX
      USE YOERAD   , ONLY : NRADFR   ,NSW      ,NTSW     ,NCSRADF  ,
     &            NMODE    ,LECSRAD  
      USE YOERDI   , ONLY : RCARDI   
      USE YOESOIL  , ONLY : RQSNCR   ,RWLMAX   ,RDAW
      USE YOEVDF   , ONLY : RTFREEZ
      USE YOEVEG   , ONLY : RVLT     ,RVZ0SN
      USE YOMCST   , ONLY : RG       ,RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU
      USE YOEPHLI  , ONLY : LPHYLIN
      USE YOEWCOU  , ONLY : LWCOU
      USE YOMSTOPH , ONLY : LSTOPH   ,NSTOCPHY
      USE YOMNMIA  , ONLY : LACUMTND

      IMPLICIT LOGICAL (L)
!*
!     ------------------------------------------------------------------

      REAL PAPHI(KLON,0:KLEV),PAPRS(KLON,0:KLEV)
      REAL PAPHIF(KLON,KLEV), PAPRSF(KLON,KLEV)
      REAL PDELP(KLON,KLEV)
      REAL PU(KLON,KLEV), PV(KLON,KLEV),
     &     PT(KLON,KLEV), PQ(KLON,KLEV), PO3(KLON,KLEV), PCP(KLON,KLEV),
     &     PL(KLON,KLEV), PI(KLON,KLEV), PA(KLON,KLEV)
      REAL PTENU(KLON,KLEV), PTENV(KLON,KLEV),  PTENT(KLON,KLEV), 
     &     PTENQ(KLON,KLEV), PTENO3(KLON,KLEV), PTENL(KLON,KLEV), 
     &     PTENI(KLON,KLEV), PTENA(KLON,KLEV)

      REAL PSNS(KLON),PWL(KLON),PTL(KLON)
      REAL PTSA(KLON,KLEVS)  ,PWSA(KLON,KLEVS)
      REAL PEXTRP(KLON,KLEVXP,KFLDXP),PXTRP2(KLON,KFLDXP2)
      REAL PRCORI(KLON)
      REAL PUSTR(KLON),PVSTR(KLON),PAHFS(KLON),PEVAP(KLON),PCHAR(KLON)
      REAL PALBF(KLON),
     &     PEMISF(KLON),PLSM(KLON),
     &     PMU0(KLON), PMU0M(KLON),
     &     PVEG(KLON), PGZ0MCL(KLON),
     &     PSIG(KLON), PGAMMA(KLON), PTHETA(KLON), PHSTD(KLON), 
     &     PASQ(KLON),PLZ0HCL(KLON),PGEMU(KLON)

      REAL PDIFCQ(KLON,0:KLEV),
     &     PDIFCS(KLON,0:KLEV),PDIFTQ(KLON,0:KLEV),PDIFTS(KLON,0:KLEV),
     &     PFCQNG(KLON,0:KLEV),PFPLCL(KLON,0:KLEV),PFPLCN(KLON,0:KLEV),
     &     PFPLSL(KLON,0:KLEV),PFPLSN(KLON,0:KLEV),PFHPCL(KLON,0:KLEV),
     &     PFHPCN(KLON,0:KLEV),PFHPSL(KLON,0:KLEV),PFHPSN(KLON,0:KLEV),
     &     PFRSO (KLON,0:KLEV),PFRTH (KLON,0:KLEV),
     &     PFRSOD(KLON)       ,PFRTHD(KLON),
     &     PSTRCU(KLON,0:KLEV),
     &     PSTRCV(KLON,0:KLEV),PSTRDU(KLON,0:KLEV),PSTRDV(KLON,0:KLEV),
     &     PSTRTU(KLON,0:KLEV),PSTRTV(KLON,0:KLEV)
      REAL PDIFTQN(KLON,0:KLEV),PDIFTQL(KLON,0:KLEV)
      REAL PFCCQN(KLON,0:KLEV), PFCCQL(KLON,0:KLEV)
      REAL PFCSQN(KLON,0:KLEV), PFCSQL(KLON,0:KLEV)
      REAL PFCQLNG(KLON,0:KLEV),PFCQNNG(KLON,0:KLEV)

      REAL PNEB(KLON,KLEV), PQLI(KLON,KLEV),
     &     PQSAT(KLON,KLEV),PQICE(KLON,KLEV)

      REAL PFRSOC(KLON,0:1),PFRTHC(KLON,0:1)
      REAL PALB(KLON),PEMIS(KLON)
      REAL PFTG12(KLON),PFTLHEV(KLON),PFTLHSB(KLON),
     &     PFWEV(KLON) ,
     &     PFWG12(KLON),PFWMLT(KLON),PGZ0M(KLON),PFWSB(KLON),
     &     PFWROD(KLON),PFWRO1(KLON),PLZ0H(KLON)

      REAL PUCFL(KLON), PVCFL(KLON), PTCFL(KLON), PDCFL(KLON),
     &     PQCFL(KLON)

      REAL PSNSE1(KLON),PWLE1(KLON),PTLE1(KLON)
      REAL PTSAE1(KLON,KLEVS),PWSAE1(KLON,KLEVS)
      REAL PEXTRE1(KLON,KLEVXP,KFLDXP),PXTR2E1(KLON,KFLDXP2)

      REAL PCLON(KLON)  ,PSLON(KLON)
      REAL PACPR(KLON)  ,PNTOP(KLON)  ,PNBAS (KLON)

      REAL PRS1(KLON,0:KLEV) ,PRSF1(KLON,KLEV)
      REAL PEMTD (KLON,0:KLEV),PEMTU (KLON,0:KLEV),PTRSO (KLON,0:KLEV)
      REAL PCLFR (KLON,0:KLEV),PCLLW (KLON,0:KLEV),PCLIW (KLON,0:KLEV)
      REAL PVERVEL(KLON,KLEV)

      REAL PTCC  (KLON)
      REAL PCCC  (KLON), PLCC  (KLON),PMCC  (KLON),PHCC(KLON)
      REAL PVDIS (KLON)
      REAL PVDISG(KLON), PUSTRG(KLON),PVSTRG(KLON)
      REAL PEXTRA(KLON,KLEVX,KFLDX),PEXTR2(KLON,KFLDX2)

      REAL PKOZO(KLON,KLEV,KVCLIS)  
      REAL PSTOPHU(KLON),PSTOPHV(KLON),PSTOPHT(KLON),PSTOPHQ(KLON)
      REAL PUW(KLON), PVW(KLON)


!            0.2  LOCAL ARRAYS FOR ECMWF PHYSICS PACKAGE
!                 --------------------------------------

      INTEGER ITOPC(KLON), IBASC(KLON)
      INTEGER ITYPE(KLON), ICBOT(KLON), ICTOP(KLON), IBOTSC(KLON)

      LOGICAL LLLAND(KLON),LLSICE(KLON),LLNH(KLON),LLCUM(KLON)
      LOGICAL LLSC(KLON)

      REAL ZALBD(KLON,NTSW), ZALBP(KLON,NTSW)
      REAL ZALBDR(KLON,NSW), ZALBPR(KLON,NSW)
      REAL ZAZ0H(KLON)  , ZAZ0M (KLON) , ZHSTD(KLON)
      REAL ZCVSNOW(KLON)
      REAL ZQHFLV(KLON) ,ZQHFLG(KLON), ZCVS  (KLON) , ZCVW   (KLON)
      REAL ZDHFQ(KLON)  , ZDHFQS(KLON) , ZDHFQW(KLON) , ZDHFT (KLON)
      REAL ZQHFL (KLON) , ZFWEL1(KLON) , ZFWE234(KLON)
      REAL ZSNM1M(KLON)
      REAL ZTHFL(KLON)
      REAL ZWLM1M(KLON) , ZWSAM1M(KLON,KLEVS)
      REAL ZWLMX (KLON)
      REAL ZGEOM1(KLON,KLEV), ZGEOMH(KLON,0:KLEV)
      REAL ZLU(KLON,KLEV)   , ZLUDE(KLON,KLEV), ZMFU(KLON,KLEV)
      REAL ZMFD(KLON,KLEV)  , ZHRSW(KLON,KLEV), ZHRLW(KLON,KLEV)
      REAL ZDTDIAB(KLON,KLEV)
      REAL ZTRSOD(KLON)
      REAL ZCEMTR(KLON,0:1) , ZCTRSO(KLON,0:1), ZEMIR(KLON), ZEMIW(KLON)
      REAL ZFCHO3(KLON,0:KLEV),ZO3(KLON,KLEV),ZT(KLON,KLEV)
      REAL ZINCSR(KLON)
      REAL ZQRAIN(KLON,KLEV), ZRAINT(KLON,KLEV)
!---- added for convenience                    
      REAL ZTHT(KLON,KLEV+1), ZEMIT(KLON)

!     Local arrays to save initial tendencies for stochastic physic pert

      REAL ZTENUIN(KLON*NSTOCPHY,KLEV), ZTENVIN(KLON*NSTOCPHY,KLEV)
      REAL ZTENTIN(KLON*NSTOCPHY,KLEV), ZTENQIN(KLON*NSTOCPHY,KLEV)

!    Full-Budget-Run


      REAL ZTBUF(KLON,KLEV)
      REAL ZQBUF(KLON,KLEV)
      REAL ZUBUF(KLON,KLEV)
      REAL ZVBUF(KLON,KLEV)
      REAL ZABUF(KLON,KLEV)
      REAL ZWBUF(KLON,KLEV)
      REAL ZFBUF(KLON,KLEV)

!     ------------------------------------------------------------------


#include "fcttre.h"
!     ------------------------------------------------------------------

!*         1.     INITIAL COMPUTATIONS.
!                 ---------------------

      ZQRAIN  (:,:) = 0.
      ZRAINT  (:,:) = 0.


!*       1.1   FIRST TIME-STEP
      IF (KSTEP.EQ.KSTART) THEN
        DO JL=KIDIA,KFDIA
          PNTOP(JL)=1.
          PNBAS(JL)=1.
          PACPR(JL)=0.

          PGZ0M(JL)=PGZ0MCL(JL)
          PLZ0H(JL)=PLZ0HCL(JL)
        ENDDO
      ENDIF

!*       1.2   CHANGE UNITS/SCALINGS
      DO JL=KIDIA,KFDIA
        ZAZ0M(JL)  = PGZ0M(JL) /RG
        ZAZ0H(JL)  = EXP(PLZ0H(JL))
        ZSNM1M(JL) = PSNS(JL)*1.E-3
        ZWLM1M(JL) = PWL (JL)*1.E-3
        ZHSTD (JL) = PHSTD(JL) /RG
      ENDDO
      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          ZWSAM1M(JL,JK)=(RDAW(1)/RDAW(JK))*PWSA(JL,JK)*1.E-3
        ENDDO
      ENDDO

!*      1.3   GLOBAL AUXILLIARY VARAIBLES
      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          ZGEOM1(JL,JK)=PAPHIF(JL,JK)-PAPHI(JL,KLEV)
        ENDDO
      ENDDO
      DO JK=0,KLEV
        DO JL=KIDIA,KFDIA
          ZGEOMH(JL,JK)=PAPHI(JL,JK)-PAPHI(JL,KLEV)
        ENDDO
      ENDDO
      DO JL=KIDIA,KFDIA
        LLLAND(JL) = PLSM(JL).GT.0.5
        LLSICE(JL) = .NOT.LLLAND(JL).AND.PTSA(JL,1).LE.RTFREEZ
        LLNH(JL)   = PGEMU(JL).GT.0.
        ZCVSNOW(JL) = MIN(1.,ZSNM1M(JL)/(RVZ0SN*ZAZ0M(JL)))
        ZCVS(JL)    = MIN(1.,ZSNM1M(JL)*RQSNCR)
        ZWLMX(JL)   = RWLMAX*((1.-PVEG(JL))+PVEG(JL)*RVLT)
        ZCVW(JL)    = ZWLM1M(JL)/ZWLMX(JL)
      ENDDO

      DO JL=KIDIA,KFDIA
        ITOPC(JL)=INT(PNTOP(JL)+0.01)
        IBASC(JL)=INT(PNBAS(JL)+0.01)
      ENDDO

!*       1.4  SET SURFACE TENDENCIES TO ZERO
      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          PTSAE1(JL,JK)=0.0
          PWSAE1(JL,JK)=0.0
        ENDDO
      ENDDO
      DO JL=KIDIA,KFDIA
        PTLE1(JL)=0.0
        PWLE1(JL)=0.0
        PSNSE1(JL)=0.0
      ENDDO

!*       1.5  SET FLUXES TO ZERO

      DO JK=0,KLEV
        DO JL=KIDIA,KFDIA
          PDIFTQN(JL,JK) = 0.
          PDIFTQL(JL,JK) = 0.
          PFCQNNG(JL,JK) = 0.
          PFCQLNG(JL,JK) = 0.
          PFCSQN(JL,JK) = 0.
          PFCSQL(JL,JK) = 0.
          PFCCQL(JL,JK) = 0.
          PFCCQN(JL,JK) = 0.
        ENDDO
      ENDDO

!     1.5.1 Save initial tendencies for stochastic physic perturbation

      IF (LSTOPH.AND..NOT.LACUMTND.AND.KSTEP.GE.0) THEN
        ZTENTIN(:,:) = PTENT(:,:)
        ZTENQIN(:,:) = PTENQ(:,:)
        ZTENUIN(:,:) = PTENU(:,:)
        ZTENVIN(:,:) = PTENV(:,:)
      END IF

!*       1.6  SET SURFACE SOLAR TRANSMISSIVITY
      DO JL=KIDIA,KFDIA
        ZCEMTR(JL,0)=PEMTU(JL,KLEV-4)
        ZCEMTR(JL,1)=PEMTU(JL,KLEV-3)
        ZCTRSO(JL,0)=PEMTU(JL,KLEV-2)
        ZCTRSO(JL,1)=PEMTU(JL,KLEV-1)
        ZTRSOD(JL) = PEMTU(JL,KLEV  )
      ENDDO

!*       1.7  COMPUTE DYNAMICALLY UPDATED TEMPERATURE FOR 
!*            USE IN OZONE CHEMISTRY

      IF ( LEO3CH ) THEN      
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            ZT(JL,JK)=PT(JL,JK) + TSPHY * PTENT(JL,JK)
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*         2.     RADIATION TRANSFER
!                 ------------------


      IF ( LERADI ) THEN

!*         2.1  FULL RADIATION COMPUTATIONS


!*         2.2 SURFACE BOUNDARY CONDITIONS
        IF (LERADS) THEN
            
!            print 9220
 9220     format(1x,'CALLPAR just before calling RADSRF')            
            
          CALL RADSRF
     &     ( KIDIA  , KFDIA  , KLON   , KLEVS
     &     , LLLAND , LLSICE
     &     , PALBF  , PMU0M  , ZSNM1M , PTL    
!    R         , PU(1,KLEV)      , PV(1,KLEV)
     &     , PVEG   , ZWLM1M , ZWSAM1M
     &     , ZALBDR , ZALBPR , PALB   , ZEMIR , ZEMIW  , PEMIS
     &     )
     
!            print 9222
 9222     format(1x,'CALLPAR just after calling RADSRF')            
            
!cc         print 9221,(PEMIS(JL),JL=KIDIA,KFDIA)
 9221     format(1x,20F6.3)
          DO JSW=1,NSW
            DO JL=KIDIA,KFDIA
              ZALBD(JL,JSW)=ZALBDR(JL,JSW)
              ZALBP(JL,JSW)=ZALBPR(JL,JSW)
            ENDDO
          ENDDO
        ELSE
          DO JSW=1,NTSW
            DO JL=KIDIA,KFDIA
              ZALBD(JL,JSW)=PALBF(JL)
              ZALBP(JL,JSW)=PALBF(JL)
            ENDDO
          ENDDO
          DO JL=KIDIA,KFDIA
            PALB(JL)=PALBF(JL)
            PEMIS(JL)=PEMISF(JL)
            ZEMIR(JL)=PEMISF(JL)
            ZEMIW(JL)=PEMISF(JL)
          ENDDO
        ENDIF

        IFLAG=2
        CALL SATUR (KIDIA , KFDIA , KLON  , KTDIA , KLEV 
     &   , PAPRSF, PT    , PQSAT , IFLAG)
     
        IF ( (.NOT.LTWOTL.AND.(KSTEP.EQ.1))
     &   .OR.( MOD(KSTEP,NRADFR).EQ.0) .OR. LPHYLIN )    THEN

!*         2.3 CLOUD

          IF (LEDCLD) THEN
            IF(LEPCLD) THEN
              CALL  CLDPP
     &         ( KIDIA , KFDIA , KLON   , KTDIA , KLEV
     &         , PAPRS , PA    , PL     , PI
     &         , PCCC  , PHCC  , PLCC   , PMCC  , PTCC
     &         , PNEB  , PQICE , PQLI )
            ELSE
              CALL  CLOUD
     &         ( KIDIA , KFDIA , KLON   , KTDIA , KLEV
     &         , IBASC , ITOPC
     &         , PAPRSF, PACPR
     &         , PQ    , PQSAT , PT     , PVERVEL
     &         , PCCC  , PHCC  , PLCC   , PMCC
     &         , PNEB  , PTCC  , PQICE  , PQLI   )
            ENDIF

!*         2.3.1 SAVE CLOUD FIELDS FOR COMPARISON WITH OBSERVATIONS
            IF(KVRADF.GE.6) THEN
              DO JK=1,KLEV
                DO JL=KIDIA,KFDIA
                  PCLFR(JL,JK)=PNEB(JL,JK)
                  PCLLW(JL,JK)=PQLI(JL,JK)
                  PCLIW(JL,JK)=PQICE(JL,JK)
                ENDDO
              ENDDO
            ENDIF

            DO JL=KIDIA,KFDIA
              PACPR(JL)=0.
              IBASC(JL)=1
              ITOPC(JL)=1
            ENDDO
          ELSE
            DO JK=1,KLEV
              DO JL=KIDIA,KFDIA
                PNEB(JL,JK)=0.
                PQLI(JL,JK)=0.
                PQICE(JL,JK)=0.
              ENDDO
            ENDDO
          ENDIF

!*        2.4 CALL RADIATION AT EVERY GRID POINT 

          IF (LPHYLIN) THEN
            CALL RADINA
     &       ( KIDIA  , KFDIA , KLON  , KTDIA , KLEV  , NMODE
     &       , LLLAND

     &       , ZALBD  , ZALBP  , PAPRS  , PAPRSF , RCARDI, PNEB  
     &       , PCLON  , PSLON
     &       , PDELP  , ZEMIR  , ZEMIW
     &       , PGEMU  , PMU0   , PQ     , PQSAT  , ZQRAIN, ZRAINT
     &       , PQICE  , PQLI   
     &       , PLSM   , PT     , PTL

     &       , PEMTD  , PEMTU  , PTRSO 
     &       , ZEMIT  , ZTHT   , ZCTRSO , ZCEMTR , ZTRSOD 
     &       )
          ENDIF
        
        ELSE
          DO JK=1,KLEV
            DO JL=KIDIA,KFDIA
              PNEB(JL,JK)=0.
              PQLI(JL,JK)=0.
              PQICE(JL,JK)=0.
            ENDDO
          ENDDO
          DO JL=KIDIA,KFDIA
            PFRSOC(JL,0)=0.
            PFRTHC(JL,0)=0.
            PFRSOC(JL,1)=0.
            PFRTHC(JL,1)=0.
          ENDDO
        ENDIF

!*         2.5  RADIATIVE FLUXES AT EVERY TIME-STEP

!	Full-Budget-Run

!L      PREPARE TO WRITE RADIATION INCREMENT 

        IF(LBUD23) THEN
          DO JK=1,KLEV
            DO JL=KIDIA,KFDIA
              ZTBUF(JL,JK)=PTENT(JL,JK)

!l	adiabatic tendencies

              PEXTRA(JL,JK,18)=PEXTRA(JL,JK,18)+PTENT(JL,JK)*TSTEP
              PEXTRA(JL,JK,19)=PEXTRA(JL,JK,19)+PTENQ(JL,JK)*TSTEP
              PEXTRA(JL,JK,20)=PEXTRA(JL,JK,20)+PTENU(JL,JK)*TSTEP
              PEXTRA(JL,JK,21)=PEXTRA(JL,JK,21)+PTENV(JL,JK)*TSTEP
            ENDDO
          ENDDO
        ENDIF

        IF(LEPCLD) THEN

          CALL RADHEATN
     &     (  KIDIA  , KFDIA  , KLON   , KTDIA  , KLEV   ,LEZERO
     &     ,  PALB   , PAPRS  , PAPRSF , PNEB
     &     ,  PDELP  , PEMIS  , PEMTD  , PEMTU  , PMU0
     &     ,  PQICE  , PQLI   , PQ
     &     ,  PTENT  , PT     , PTRSO  , ZTRSOD , PTL   , TSPHY
     &     ,  ZHRSW  , ZHRLW  
     &     ,  PFRSO  , PFRTH  , PFRSOD , PFRTHD 
     &     ,  ZCEMTR , ZCTRSO , PFRSOC , PFRTHC , ZINCSR
     &     )

        ELSE

          CALL RADHEAT
     &     (  KIDIA  , KFDIA  , KLON   , KTDIA  , KLEV   ,LEZERO
     &     ,  PALB   , PAPRS  , PAPRSF , PNEB
     &     ,  PDELP  , PEMIS  , PEMTD  , PEMTU  , PMU0
     &     ,  PQICE  , PQLI   , PQ
     &     ,  PTENT  , PT     , PTRSO  , ZTRSOD , PTL   , TSPHY
     &     ,  PFRSO  , PFRTH  , PFRSOD , PFRTHD 
     &     ,  ZCEMTR , ZCTRSO , PFRSOC , PFRTHC
     &     )

        ENDIF

!	Full-Budget-Run

        IF(LBUD23) THEN
          DO JK=1,KLEV
            DO JL=KIDIA,KFDIA
              PEXTRA(JL,JK,4)=PEXTRA(JL,JK,4)+
     &         (PTENT(JL,JK)-ZTBUF(JL,JK))*TSTEP
              PEXTRA(JL,JK,22)=PEXTRA(JL,JK,22)+ZHRSW (JL,JK)*TSTEP
              PEXTRA(JL,JK,23)=PEXTRA(JL,JK,23)+ZHRLW (JL,JK)*TSTEP
            ENDDO
          ENDDO
        ENDIF

      ELSE
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PNEB(JL,JK)=0.
            PQLI(JL,JK)=0.
            PQICE(JL,JK)=0.
            IF(LEPCLD) THEN
              ZHRSW(JL,JK)=0.0
              ZHRLW(JL,JK)=0.0
            ENDIF
          ENDDO
        ENDDO
        DO JL=KIDIA,KFDIA
          PFRSOC(JL,0)=0.
          PFRTHC(JL,0)=0.
          PFRSOC(JL,1)=0.
          PFRTHC(JL,1)=0.
          PFRSOD(JL)=0.
          PFRTHD(JL)=0.
        ENDDO
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PFRSO(JL,JK)=0.
            PFRTH(JL,JK)=0.
          ENDDO
        ENDDO
      ENDIF

!- accumulated clear-sky fluxes for full budget

      IF(LBUD23) THEN
        DO JL=KIDIA,KFDIA
          PEXTR2(JL,1)=PEXTR2(JL,1)+PFRSOC(JL,0)    * TSTEP
          PEXTR2(JL,2)=PEXTR2(JL,2)+PFRSOC(JL,1)    * TSTEP
          PEXTR2(JL,3)=PEXTR2(JL,3)+PFRTHC(JL,0)    * TSTEP
          PEXTR2(JL,4)=PEXTR2(JL,4)+PFRTHC(JL,1)    * TSTEP
          PEXTR2(JL,5)=PEXTR2(JL,5)+ZINCSR(JL)      * TSTEP
        ENDDO
      ENDIF

!- accumulated clear-sky fluxes at the boundaries

      IF (LECSRAD .AND. NCSRADF.EQ.1) THEN
        DO JL=KIDIA,KFDIA
          PEXTR2(JL,1)=PEXTR2(JL,1)+PFRSOC(JL,0)    * TSTEP
          PEXTR2(JL,2)=PEXTR2(JL,2)+PFRSOC(JL,1)    * TSTEP
          PEXTR2(JL,3)=PEXTR2(JL,3)+PFRTHC(JL,0)    * TSTEP
          PEXTR2(JL,4)=PEXTR2(JL,4)+PFRTHC(JL,1)    * TSTEP
          PEXTR2(JL,5)=PEXTR2(JL,5)+ZINCSR(JL)      * TSTEP
          PEXTR2(JL,6)=PEXTR2(JL,6)+PFRSO (JL,0)    * TSTEP
          PEXTR2(JL,7)=PEXTR2(JL,7)+PFRSO (JL,KLEV) * TSTEP
          PEXTR2(JL,8)=PEXTR2(JL,8)+PFRTH (JL,0)    * TSTEP
          PEXTR2(JL,9)=PEXTR2(JL,9)+PFRTH (JL,KLEV) * TSTEP
        ENDDO
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PEXTRA(JL,JK,1)=PEXTRA(JL,JK,1)+ZHRSW (JL,JK)*TSTEP
            PEXTRA(JL,JK,2)=PEXTRA(JL,JK,2)+ZHRLW (JL,JK)*TSTEP
            PEXTRA(JL,JK,3)=PEXTRA(JL,JK,3)+PA(JL,JK)    *TSTEP
            PEXTRA(JL,JK,4)=PEXTRA(JL,JK,4)+PL(JL,JK)    *TSTEP
            PEXTRA(JL,JK,5)=PEXTRA(JL,JK,5)+PI(JL,JK)    *TSTEP
          ENDDO
        ENDDO

!- instantaneous clear-sky fluxes at the boundaries

      ELSEIF (LECSRAD .AND. NCSRADF.EQ.2) THEN
        DO JL=KIDIA,KFDIA
          PEXTR2(JL,1)=PFRSOC(JL,0)
          PEXTR2(JL,2)=PFRSOC(JL,1)
          PEXTR2(JL,3)=PFRTHC(JL,0)
          PEXTR2(JL,4)=PFRTHC(JL,1)
          PEXTR2(JL,5)=ZINCSR(JL)
          PEXTR2(JL,6)=PFRSO (JL,0)
          PEXTR2(JL,7)=PFRSO (JL,KLEV)
          PEXTR2(JL,8)=PFRTH (JL,0)
          PEXTR2(JL,9)=PFRTH (JL,KLEV)
        ENDDO
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PEXTRA(JL,JK,1)=ZHRSW(JL,JK)
            PEXTRA(JL,JK,2)=ZHRLW(JL,JK)
            PEXTRA(JL,JK,3)=PA(JL,JK)
            PEXTRA(JL,JK,4)=PL(JL,JK)
            PEXTRA(JL,JK,5)=PI(JL,JK)
          ENDDO
        ENDDO
            
      ENDIF 


!*         2.7  SAVE TEMPERATURE TENDENCIES FOR PROGNOSTIC CLOUD SCHEME

      IF(LEPCLD) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            ZDTDIAB(JL,JK)=PTENT(JL,JK)
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*         3.     VERTICAL EXCHANGE OF U,V,T,Q BY TURBULENCE
!                 ------------------------------------------




!	Full-Budget-Run

      IF(LBUD23) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            ZTBUF(JL,JK)=PTENT(JL,JK)
            ZQBUF(JL,JK)=PTENQ(JL,JK)
            ZUBUF(JL,JK)=PTENU(JL,JK)
            ZVBUF(JL,JK)=PTENV(JL,JK)
          ENDDO
        ENDDO
      ENDIF

      IF ( LEVDIF ) THEN


        IF (LPHYLIN) THEN
          CALL VDFMAIN (KIDIA,KFDIA,KLON,KLEV,KLEVS,KSTEP
     &     , LLLAND,LLSICE ,LEZERO
     &     , TSPHY
     &     , PU    , PV    , PT     , PQ    , PAPRS , ZGEOM1
     &     , PTL   , PTSA(1,1)      , ZSNM1M, ZWLM1M, ZWSAM1M
     &     , PVEG  , PFRSO(1,KLEV)  , PFRTH(1,KLEV) , PRCORI , PEMIS
     &     , ZCVS  , ZCVW  , ZWLMX  , PUSTR  , PVSTR, PAHFS  , PEVAP
     &     , PCHAR
! OUTPUT
     &     , ZAZ0M , ZAZ0H , PASQ
     &     , PVDIS , PFTLHEV
     &     , PFTLHSB,ZTHFL , ZQHFL  , ZDHFT  , ZDHFQ, ZDHFQW
     &     , ZDHFQS, ZQHFLV,ZQHFLG, PFWSB
     &     , PUCFL , PVCFL , PTCFL , PDCFL , PQCFL
! OUTPUT TENDENDCIES
     &     , PTENT , PTENQ , PTENU  , PTENV  ,PTLE1
! FLUX OUTPUTS
     &     , PDIFTS, PDIFTQ, PSTRTU , PSTRTV                )
        ELSE
          CALL VDFOUTER (KIDIA,KFDIA,KLON,KLEV,KLEVS,KSTEP
     &     , LLLAND,LLSICE ,LEZERO
     &     , TSPHY
     &     , PU    , PV    , PT     , PQ    , PAPRS , ZGEOM1
     &     , PTL   , PTSA(1,1)      , ZSNM1M, ZWLM1M, ZWSAM1M
     &     , PVEG  , PFRSO(1,KLEV)  , PFRTH(1,KLEV) , PRCORI , PEMIS
     &     , ZCVS  , ZCVW  , ZWLMX  , PUSTR  , PVSTR, PAHFS  , PEVAP
     &     , PCHAR
! OUTPUT
     &     , ZAZ0M , ZAZ0H , PASQ
     &     , PVDIS , PFTLHEV
     &     , PFTLHSB,ZTHFL , ZQHFL  , ZDHFT  , ZDHFQ, ZDHFQW
     &     , ZDHFQS, ZQHFLV,ZQHFLG, PFWSB
     &     , PUCFL , PVCFL , PTCFL , PDCFL , PQCFL
! OUTPUT TENDENDCIES
     &     , PTENT , PTENQ , PTENU  , PTENV  ,PTLE1
! FLUX OUTPUTS
     &     , PDIFTS, PDIFTQ, PSTRTU , PSTRTV                )
        ENDIF
      ELSE

!*         3.1     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.      C*
        DO JL=KIDIA,KFDIA
          ZQHFLV(JL)=0.
          ZQHFLG(JL)=0.
          PVDIS(JL)=0.
          PFTLHEV(JL)=0.
          PFTLHSB(JL)=0.
          ZTHFL(JL)=0.
          ZDHFT(JL)=0.
          ZQHFL(JL)=0.
          ZDHFQ(JL)=0.
          ZDHFQW(JL)=0.
          ZDHFQS(JL)=0.
          PUCFL(JL)=0.
          PVCFL(JL)=0.
          PTCFL(JL)=0.
          PDCFL(JL)=0.
          PQCFL(JL)=0.
          PFWSB(JL)=0.
        ENDDO
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PDIFTQ(JL,JK)=0.
            PDIFTS(JL,JK)=0.
            PSTRTU(JL,JK)=0.
            PSTRTV(JL,JK)=0.
          ENDDO
        ENDDO
      ENDIF

!	Full-Budget-Run

      IF(LBUD23) THEN

        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PEXTRA(JL,JK,5)=PEXTRA(JL,JK,5)+
     &       (PTENT(JL,JK)-ZTBUF(JL,JK))*TSTEP
            PEXTRA(JL,JK,14)=PEXTRA(JL,JK,14)+
     &       (PTENQ(JL,JK)-ZQBUF(JL,JK))*TSTEP
            PEXTRA(JL,JK,8)=PEXTRA(JL,JK,8)+
     &       (PTENU(JL,JK)-ZUBUF(JL,JK))*TSTEP
            PEXTRA(JL,JK,9)=PEXTRA(JL,JK,9)+
     &       (PTENV(JL,JK)-ZVBUF(JL,JK))*TSTEP
          ENDDO
        ENDDO
      ENDIF

!*       3.2       FILLS THE WIND ARRAYS FOR THE WAVE COUPLING

      IF (LWCOU) THEN
        DO JL=KIDIA,KFDIA
          PUW(JL)=PUCFL(JL)
          PVW(JL)=PVCFL(JL)
        ENDDO
      ENDIF


!     ------------------------------------------------------------------

!*         4.     GRAVITY WAVE DRAG PARAMETRIZATION
!                  ---------------------------------


!	Full-Budget-Run

!L      WRITE GWD INCREMENT 

      IF(LBUD23) THEN

        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            ZTBUF(JL,JK)=PTENT(JL,JK)
            ZUBUF(JL,JK)=PTENU(JL,JK)
            ZVBUF(JL,JK)=PTENV(JL,JK)
          ENDDO
        ENDDO
      ENDIF

      IF ( LEGWDG ) THEN

!*         4.1     CALL GWD
        CALL GWDRAG
     &   ( KIDIA   , KFDIA  , KLON  , KTDIA , KLEV
     &   , LEZERO
     &   , TSPHY   , KSTEP  , KSTART
     &   , PAPRS   , PAPRSF , ZGEOM1, PT    , PU
     &   , PV      , ZHSTD  , PGAMMA, PTHETA, PSIG 
! OUTPUTS
     &   , PUSTRG  , PVSTRG , PVDISG, PTENV , PTENU ,PTENT
! FLUX OUTPUTS
     &   , PSTRDU  , PSTRDV                                )
      ELSE

!*         4.2     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.
        DO JL=KIDIA,KFDIA
          PUSTRG(JL)=0.0
          PVSTRG(JL)=0.0
          PVDISG(JL)=0.0
        ENDDO
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PSTRDU(JL,JK)=0.
            PSTRDV(JL,JK)=0.
          ENDDO
        ENDDO
      ENDIF


!	Full-Budget-Run

      IF(LBUD23) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PEXTRA(JL,JK,10)=PEXTRA(JL,JK,10)+
     &       (PTENU(JL,JK)-ZUBUF(JL,JK))*TSTEP
            PEXTRA(JL,JK,11)=PEXTRA(JL,JK,11)+
     &       (PTENV(JL,JK)-ZVBUF(JL,JK))*TSTEP
          ENDDO
        ENDDO
      ENDIF

!          4.3  CALCULATE T-TENDENCY DUE TO VD AND GWD FOR CLOUD SCHEME

      IF(LEPCLD) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            ZDTDIAB(JL,JK)=PTENT(JL,JK)-ZDTDIAB(JL,JK)
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*         5.     CONVECTION PARAMETRIZATION
!                 --------------------------



!	Full-Budget-Run


!L      WRITE CUMULUS CONVECTION 

      IF(LBUD23) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            ZTBUF(JL,JK)=PTENT(JL,JK)
            ZQBUF(JL,JK)=PTENQ(JL,JK)
            ZUBUF(JL,JK)=PTENU(JL,JK)
            ZVBUF(JL,JK)=PTENV(JL,JK)
          ENDDO
        ENDDO
      ENDIF

      IF (LECUMF) THEN

!*         5.1    CALL CUCALL

        CALL CUCALLN
     &   ( KIDIA  , KFDIA , KLON  , KTDIA , KLEV
     &   , KSTEP  , KSTART, LEZERO, LLLAND
     &   , TSPHY
     &   , PT     , PQ    , PU    , PV
     &   , PVERVEL, PDIFTQ, PDIFTS, PAPRS
     &   , PRSF1  , PRS1  , ZGEOM1, ZGEOMH
     &   , PTENT  , PTENQ , PTENU , PTENV , PACPR
     &   , ITOPC  , IBASC , ITYPE
     &   , ICBOT  , ICTOP , IBOTSC, LLCUM , LLSC
     &   , ZLU    , ZLUDE , ZMFU  , ZMFD
     &   , PDIFCQ , PDIFCS, PFHPCL, PFHPCN
     &   , PFPLCL , PFPLCN, PSTRCU, PSTRCV, PFCCQL, PFCCQN )


!	Full-Budget-Run

        IF(LBUD23) THEN
          DO JK=1,KLEV
            DO JL=KIDIA,KFDIA
              PEXTRA(JL,JK,6)=PEXTRA(JL,JK,6)+
     &         (PTENT(JL,JK)-ZTBUF(JL,JK))*TSTEP
              PEXTRA(JL,JK,15)=PEXTRA(JL,JK,15)+
     &         (PTENQ(JL,JK)-ZQBUF(JL,JK))*TSTEP
              PEXTRA(JL,JK,12)=PEXTRA(JL,JK,12)+
     &         (PTENU(JL,JK)-ZUBUF(JL,JK))*TSTEP
              PEXTRA(JL,JK,13)=PEXTRA(JL,JK,13)+
     &         (PTENV(JL,JK)-ZVBUF(JL,JK))*TSTEP
            ENDDO
          ENDDO
        ENDIF

!*         5.2    SET CONVECTIVE CLOUD PARAMETERS FOR NEXT TIME-STEP
        DO JL=KIDIA,KFDIA
          PNTOP(JL)=REAL ( ITOPC(JL))  + 0.01
          PNBAS(JL)=REAL ( IBASC(JL))  + 0.01
        ENDDO
      ELSE

!*         5.3     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PDIFCS(JL,JK)=0.
            PDIFCQ(JL,JK)=0.
            PFHPCL(JL,JK)=0.
            PFHPCN(JL,JK)=0.
            PFPLCL(JL,JK)=0.
            PFPLCN(JL,JK)=0.
            PSTRCU(JL,JK)=0.
            PSTRCV(JL,JK)=0.
          ENDDO
        ENDDO
        IF(LEPCLD) THEN
          DO JL=KIDIA,KFDIA
            LLCUM(JL)=.FALSE.
            LLSC (JL)=.FALSE.
          ENDDO
          DO JK=1,KLEV
            DO JL=KIDIA,KFDIA
              ZMFD (JL,JK)=0.0
              ZMFU (JL,JK)=0.0
              ZLU  (JL,JK)=0.0
              ZLUDE(JL,JK)=0.0
            ENDDO
          ENDDO
          DO JK=0,KLEV
            DO JL=KIDIA,KFDIA
              PFCCQL(JL,JK)=0.
              PFCCQN(JL,JK)=0.
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*         6.     LARGE SCALE WATER PHASE CHANGES
!                 -------------------------------


!	Full-Budget-Run


!L      WRITE LARGE SCALE CONDENSATION INCREMENT 

      IF(LBUD23) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            ZTBUF(JL,JK)=PTENT(JL,JK)
            ZQBUF(JL,JK)=PTENQ(JL,JK)
            ZWBUF(JL,JK)=PTENL(JL,JK)
            ZFBUF(JL,JK)=PTENI(JL,JK)
            ZABUF(JL,JK)=PTENA(JL,JK)
            ZUBUF(JL,JK)=PTENU(JL,JK)
            ZVBUF(JL,JK)=PTENV(JL,JK)
          ENDDO
        ENDDO
      ENDIF

      IF ( LECOND ) THEN

!*         6.1    CALL COND

        CALL COND
     &   ( KIDIA , KFDIA , KLON  , KTDIA , KLEV, LEZERO
     &   , TSPHY
     &   , PT    , PQ    , PRS1,   PRSF1
     &   , PTENT,  PTENQ
     &   , PFHPSL, PFHPSN, PFPLSL, PFPLSN          )

      ELSEIF(LEPCLD) THEN

!*           6.2 CALL CLOUDSC

        CALL CLOUDSC
     &   (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,
     &   TSPHY,
     &   PT  ,     PQ,       PTENT,    PTENQ,
     &   ZDTDIAB,  ZHRSW,    ZHRLW,
     &   PU,       PV,       PTENU,    PTENV,
     &   PVERVEL,  PRSF1,    PRS1,     ZGEOM1,
     &   ZGEOMH,   LLCUM,    ICBOT,    ICTOP,   ITYPE,
     &   ZLU,      ZLUDE,    ZMFU,     ZMFD,
     &   LLLAND,
     &   LLSC,     IBOTSC,   PDIFTQ,   PDIFTS,
     &   PL,       PI,       PA,
     &   PTENL,    PTENI,    PTENA,
     &   PFCSQL,   PFCSQN ,  PFCQNNG,  PFCQLNG,
     &   PFPLSL,   PFPLSN,   PFHPSL,   PFHPSN )
!    S       PDIFCLL)

      ELSE

!*         6.3     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PFHPSL(JL,JK)=0.
            PFHPSN(JL,JK)=0.
            PFPLSL(JL,JK)=0.
            PFPLSN(JL,JK)=0.
          ENDDO
        ENDDO

      ENDIF


!	Full-Budget-Run

      IF(LBUD23) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PEXTRA(JL,JK,7)=PEXTRA(JL,JK,7)+
     &       (PTENT(JL,JK)-ZTBUF(JL,JK))*TSTEP
            PEXTRA(JL,JK,16)=PEXTRA(JL,JK,16)+
     &       (PTENQ(JL,JK)-ZQBUF(JL,JK))*TSTEP
            PEXTRA(JL,JK,12)=PEXTRA(JL,JK,12)+
     &       (PTENU(JL,JK)-ZUBUF(JL,JK))*TSTEP
            PEXTRA(JL,JK,13)=PEXTRA(JL,JK,13)+
     &       (PTENV(JL,JK)-ZVBUF(JL,JK))*TSTEP
            PEXTRA(JL,JK,1)=PEXTRA(JL,JK,1)+
     &       (PTENA(JL,JK)-ZABUF(JL,JK))*TSTEP
            PEXTRA(JL,JK,2)=PEXTRA(JL,JK,2)+
     &       (PTENL(JL,JK)-ZWBUF(JL,JK))*TSTEP
            PEXTRA(JL,JK,3)=PEXTRA(JL,JK,3)+
     &       (PTENI(JL,JK)-ZFBUF(JL,JK))*TSTEP
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*         7.     METHANE OXIDATION AND PHOTOLYSIS
!                 --------------------------------

      IF(LEMETHOX) THEN

        CALL METHOX
     &    (KIDIA,  KFDIA,  KLON,  KLEV,
     &     PQ,     PTENQ,  PRSF1 )

      ENDIF

!*         8.     ELIMINATION OF NEGATIVE SPECIFIC HUMIDITIES
!                 -------------------------------------------



!	Full-Budget-Run


!L      WRITE QNEGATICE  

      IF(LBUD23) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            ZQBUF(JL,JK)=PTENQ(JL,JK)
          ENDDO
        ENDDO
      ENDIF

      IF ( LEQNGT ) THEN

!*         8.1   CALL QNEGAT
        CALL QNEGAT
     &   ( KIDIA , KFDIA , KLON , KTDIA , KLEV , LEZERO
     &   , TSPHY
     &   , PQ    , PTENQ , PRS1
! FLUX OUTPUTS
     &   , PFCQNG                                             )

!*         8.2   ADD FLUX FROM QNEGAT TO TURBULENT FLUX
!720     CONTINUE
!        DO 722 JK=0,KLEV
!        DO 722 JL=KIDIA,KFDIA
!        PDIFTQ(JL,JK)=PDIFTQ(JL,JK)+PFCQNG(JL,JK)
!722     CONTINUE
      ELSE

!*         8.3     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.
        DO JK=0,KLEV
          DO JL=KIDIA,KFDIA
            PFCQNG(JL,JK)=0.
          ENDDO
        ENDDO
      ENDIF

!	Full-Budget-Run

      IF(LBUD23) THEN
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            PEXTRA(JL,JK,17)=PEXTRA(JL,JK,17)+
     &       (PTENQ(JL,JK)-ZQBUF(JL,JK))*TSTEP
          ENDDO
        ENDDO
      ENDIF
!     ------------------------------------------------------------------

!*         9.      COMPUTATION OF NEW SURFACE VALUES
!                  ---------------------------------


      IF ( LESURF ) THEN

!*         9.1   CALL SRFMAIN
        CALL SRFMAIN(
     &   KIDIA, KFDIA, KLON, KLEV, KLEVS, KSTEP
     &   , TSPHY
     &   , LLLAND  , LLSICE, LESURF, LESICE, LLNH
     &   , PTL
     &   , ZSNM1M  , PTSA
     &   , ZWLM1M, ZWSAM1M
     &   , ZQHFLV , ZQHFLG , ZCVS  ,ZCVSNOW, ZDHFQ , ZDHFQS, ZDHFQW
     &   , ZDHFT   , ZQHFL
     &   , PFPLCL(1,KLEV) , PFPLSL(1,KLEV), PEMIS, PFRTH(1,KLEV)
     &   , PFRSO(1,KLEV), PFPLCN(1,KLEV) , PFPLSN(1,KLEV), ZTHFL
     &   , PVEG    , ZWLMX
!-DIAGNOSTICS OUTPUT
     &   , PFTG12  , PFWROD , PFWRO1 , PFWG12 , PFWMLT
     &   , ZFWEL1, ZFWE234  , PFWEV
!-TENDENCIES OUTPUT
     &   , PSNSE1  , PTSAE1  , PWLE1  , PWSAE1)

      ELSE

!*         9.2     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.
        DO JL=KIDIA,KFDIA
          PFTG12(JL)=0.
          PFWROD(JL)=0.
          PFWRO1(JL)=0.
          PFWMLT(JL)=0.
          PFWG12(JL)=0.
          PFWEV(JL)=0.
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*         10.      OZONE CHEMISTRY
!                   ---------------


      IF ( LEO3CH ) THEN

!*         10.1   COMPUTE DYNAMICALLY UPDATED OZONE MIXING RATIO

        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            ZO3(JL,JK)=PO3(JL,JK) + TSPHY * PTENO3(JL,JK)
          ENDDO
        ENDDO          

!*         10.2   CALL OZONE CHEMISTRY


        CALL O3CHEM
     &   ( KIDIA, KFDIA , KLON , 1 , KLEV , KVCLIS
     &   , PAPRS, PAPRSF, PDELP, PKOZO, ZO3 ,ZT
!-TENDENCY OUTPUT
     &   , PTENO3
!-FLUX OUTPUT
     &   , ZFCHO3 )

      ELSE

!*         10.3     NECESSARY COMPUTATIONS IF SUBROUTINE IS BY-PASSED.

      ENDIF

!     ------------------------------------------------------------------

!     11.  ADD STOCHATIC PERTURBATION TO PHYSICS TENDENCY IF REQUIRED
!          ----------------------------------------------------------
!          (FOR EPS, if LSTOPH=.T., with LSTOPH defined in surand1.f,
!           and if it is a model integration after time step 0)

      IF (LSTOPH.AND..NOT.LACUMTND.AND.KSTEP.GE.0) THEN
        CALL STOCHADIATEN (KIDIA,KFDIA,KLON,KLEV,  TSPHY,
     &                     PT,     PQ,     PRSF1,
     &                     ZTENUIN,ZTENVIN,ZTENTIN,ZTENQIN,
     &                     PSTOPHU,PSTOPHV,PSTOPHT,PSTOPHQ,
     &                     PTENU,  PTENV,  PTENT,  PTENQ)
      ENDIF

!     ------------------------------------------------------------------


!*              12.     END OF E.C.M.W.F. PHYSICS
!                      -------------------------


!*              12.1    UNIT CHANGES/SCALINGS
      DO JL=KIDIA,KFDIA
        PGZ0M (JL)=ZAZ0M(JL)*RG
        PLZ0H (JL)=LOG(ZAZ0H(JL))
        PFWG12(JL)=PFWG12(JL)*1.E+03
        PFWMLT(JL)=PFWMLT(JL)*1.E+03
        PFWRO1(JL)=PFWRO1(JL)*1.E+03
        PFWROD(JL)=PFWROD(JL)*1.E+03
        PSNSE1(JL)=PSNSE1(JL)*1.E+03
        PWLE1 (JL)=PWLE1 (JL)*1.E+03
        PFWEV (JL)=PFWEV (JL)*1.E+03
      ENDDO
      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          PWSAE1(JL,JK)=(RDAW(JK)/RDAW(1))*PWSAE1 (JL,JK)*1.E+03
        ENDDO
      ENDDO

!*      12.2  SET TENDENCY OF SKIN TEMP. TO TEND. OF SURF.TEMP. OVER SEA
      DO JL=KIDIA,KFDIA
        IF(.NOT.LLLAND(JL)) THEN
          PTLE1(JL)=PTSAE1(JL,1)
        ENDIF
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CALLPAR
