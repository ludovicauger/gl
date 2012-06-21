      SUBROUTINE APLPARSAD ( KIDIA , KFDIA , KLON , KTDIA , KLEV ,
     & KSGST  , 
!---------------------------------------------------------------------
! - INPUT .
     & PAPHI5 , PAPRS5 , PAPHIF5, PAPRSF5, PDELP5 , PRDELP5, 
     & PU5    , PV5    , PT5    , PQ5    , PCVGQ5 , 

     & PAPHI  , PAPRS  , PAPHIF , PAPRSF , PDELP  , PRDELP , 
     & PU     , PV     , PT     , PQ     , PCVGQ  ,
     & PSNS   , PTS    , PQS    , PTS1   , PQS1   ,
     & PGETRL , PITM   , PVEG   , PGZ0F  , PVRLAN , PVRLDI , 
     & PALBF  , PEMISF , PMU0   , PGM    ,
     & PAC    , PCOR   ,
     & PRAB3C , PRAB3N , PRAB4C , PRAB4N , PRAB6C , PRAB6N ,
     & PRAT1C , PRAT1N , PRAT2C , PRAT2N , PRAT3C , PRAT3N ,
     & PRAT4C , PRAT4N , PRAT5C , PRAT5N ,           
! - OUTPUT .                                       ,
     & PDIFCQ5, PDIFCS5, PDIFTQ5, PDIFTS5,
     & PFCCQL5, PFCCQN5, PFCSQL5, PFCSQN5, 
     & PFPLCL5, PFPLCN5, PFPLSL5, PFPLSN5, PFRSO5 , PFRTH5 ,
     & PSTRCU5, PSTRCV5, PSTRDU5, PSTRDV5, PSTRTU5, PSTRTV5,
     & PKTROV5, PKUROV5, PXTROV5, PXUROV5,
     & PCDROV5, PCHROV5, PXDROV5, PXHROV5,

     & PDIFCQ , PDIFCS , PDIFTQ , PDIFTS ,
     & PFCCQL , PFCCQN , PFCSQL , PFCSQN , 
     & PFPLCL , PFPLCN , PFPLSL , PFPLSN , PFRSO  , PFRTH  ,
     & PSTRCU , PSTRCV , PSTRDU , PSTRDV , PSTRTU , PSTRTV ,
! - LOCK ARGUMENTS .
     & CDLOCK)

!**** *APLPARSAD - ADJOINT OF CALLING THE SIMPLIFIED 
!                  PHYSICAL PARAMETRIZATIONS.

!     Subject.
!     --------
!     - CALL THE ADJOINT OF SUBROUTINES OF THE SIMPLIFIED PHYSICAL
!       PARAMETRIZATIONS.

!**   Interface.
!     ----------
!        *CALL* *APLPARSAD*

!-----------------------------------------------------------------------

! -   INPUT ARGUMENTS.
!     -------------------

! - DIMENSIONAL PARAMETERS.

! KIDIA, KFDIA : START/END OF HORIZONTAL LOOP  (IST,IEND IN *CPG*).
! KLON : HORIZONTAL DIMENSION                  (NPROMA IN *CPG*).
! KTDIA : START OF THE VERTICAL LOOP IN THE PHYSICS (IF SOME LEVELS ARE
!                      SKIPPED AT THE TOP OF THE MODEL).
! KLEV  : END OF VERTICAL LOOP AND VERTICAL DIMENSION (NFLEV IN *CPG*)
! KSGST : NUMBER OF SUBGRID SURFACE TEMPERATURES AND FLUXES
!                      (NTSSG IN *CPG*)


! - THE NAMES OF THE PHYSICAL VARIABLES.

! - 2D (0:KLEV) .

! PAPHI      : GEOPOTENTIAL ON HALF-LEVELS.
! PAPRS      : PRESSURE ON HALF-LEVELS.

!  The same but for trajectory
!  ---------------------------
! PAPHI5     : GEOPOTENTIAL ON HALF-LEVELS.
! PAPRS5     : PRESSURE ON HALF-LEVELS.

! - 2D (1:KLEV) .

! PAPHIF     : GEOPOTENTIAL ON FULL LEVELS.
! PAPRSF     : PRESSURE ON FULL LEVELS.
! PDELP      : LAYER THICKNESS IN PRESSURE UNITS.
! PRDELP     : INVERSE OF PDELP.
! PU         : X-COMPONENT OF WIND.
! PV         : Y-COMPONENT OF WIND.
! PT         : TEMPERATURE.
! PQ         : SPECIFIC HUMIDITY OF WATER VAPOUR.
! PCVGQ      : CONVERGENCE OF HUMIDITY.

!  The same but for trajectory
!  ---------------------------
! PAPHIF5    : GEOPOTENTIAL ON FULL LEVELS.
! PAPRSF5    : PRESSURE ON FULL LEVELS.
! PDELP5     : LAYER THICKNESS IN PRESSURE UNITS.
! PRDELP5    : INVERSE OF PDELP.
! PU5        : X-COMPONENT OF WIND.
! PV5        : Y-COMPONENT OF WIND.
! PT5        : TEMPERATURE.
! PQ5        : SPECIFIC HUMIDITY OF WATER VAPOUR.
! PCVGQ5     : CONVERGENCE OF HUMIDITY.

!  The trajectory
!  ---------------
! - 2D (0:KLEV)

! PKTROV5    : VERTICAL EXCHANGE COEFFICIENT OF T AND Q IN KG/(M*M*S).
! PKUROV5    : VERTICAL EXCHANGE COEFFICIENT OF U AND V IN KG/(M*M*S).
! PXTROV5    : "ANTI-FIBRILLATION" MULTIPLICATOR OF PKTROV.
! PXUROV5    : "ANTI-FIBRILLATION" MULTIPLICATOR OF PKUROV.

! - 1D

! PCDROV5    : PCD NORMALIZED BY WIND SPEED TIMES DENSITY.
! PCHROV5    : PCH NORMALIZED BY WIND SPEED TIMES DENSITY.
! PXDROV5    : "ANTI-FIBRILLATION" MULTIPLICATOR OF PCDROV.
! PXHROV5    : "ANTI-FIBRILLATION" MULTIPLICATOR OF PCHROV.

! -----------------
! - 1D (PROGNOSTIC QUANTITIES) .

! PSNS       : MASS OF SNOW PER UNIT SURFACE.
! PTS        : SURFACE LAYER TEMPERATURE.
! PQS        : SURFACE SPECIFIC HUMIDITY.

! - 1D (GEOGRAPHICAL DISTRIBUTION) .

! PGETRL     : STANDARD DEVIATION OF OROGRAPHY  (UNIT: J/KG).
! PITM       : LAND/SEA MASK.
! PVEG       : FRACTIONAL COVER BY VEGETATION.
! PVRLAN     : ANISOTROPY OF THE RELIEF (1 = ISOTROPY).
! PVRLDI     : ANGLE OF MAXIMAL GRADIENT OF RELIEF WITH x-AXIS.
! PGZ0F      : GRAVITY * ROUGHNESS LENGTH (TIME VARIABLE).
! PALBF      : BACKGROUND SURFACE SHORTWAVE ALBEDO (SNOW-FREE).
! PEMISF     : BACKGROUND SURFACE LONGWAVE EMISSIVITY (SNOW-FREE).

! - 1D (DIAGNOSTIC QUANTITIES).

! PMU0       : LOCAL COSINE OF INSTANTENOUS SOLAR ZENITH ANGLE.

! - CONSTANTES

! PAC       : COURTIS MATRIX FOR THERMAL RADIATION FOR CLEAR SKY
! PCOR      : CORRECTION FOR CLOUDINESS FOR THERMAL RADIATION

! PRAB3C    : CLEAR-SKY PARALLEL/DIFFUSE REFLECTIVITY.  ---    
! PRAB4C    : CLEAR-SKY DIFFUSE TRANSMISSIVITY.            | equivalent
! PRAB6C    : CLEAR-SKY DIFFUSE REFLECTIVITY.              | coefficients
! PRAB3N    : CLOUDY PARALLEL/DIFFUSE REFLECTIVITY.        | from bottom 
! PRAB4N    : CLOUDY DIFFUSE TRANSMISSIVITY.               | to given 
! PRAB6N    : CLOUDY DIFFUSE REFLECTIVITY.              ---  level

! PRAT1C    : CLEAR-SKY PARALLEL TRANSMISSIVITY.        ---
! PRAT2C    : CLEAR-SKY PARALLEL/DIFFUSE TRANSMISSIVITY.   | 
! PRAT3C    : CLEAR-SKY PARALLEL/DIFFUSE REFLECTIVITY.     | 
! PRAT4C    : CLEAR-SKY DIFFUSE TRANSMISSIVITY.            | equivalent
! PRAT5C    : CLEAR-SKY DIFFUSE REFLECTIVITY.              | coefficients
! PRAT1N    : CLOUDY PARALLEL TRANSMISSIVITY.              | from top 
! PRAT2N    : CLOUDY PARALLEL/DIFFUSE TRANSMISSIVITY.      | to given 
! PRAT3N    : CLOUDY PARALLEL/DIFFUSE REFLECTIVITY.        | level
! PRAT4N    : CLOUDY DIFFUSE TRANSMISSIVITY.               |
! PRAT5N    : CLOUDY DIFFUSE REFLECTIVITY.              ---   


!-----------------------------------------------------------------------

! -   OUTPUT ARGUMENTS.
!     --------------------

! - THE NAMES OF THE PHYSICAL VARIABLES.

! - 2D (0:KLEV) .

! PDIFCQ     : CONVECTIVE FLUX OF SPECIFIC HUMIDITY (NOT RAIN/SNOW).
! PDIFCS     : CONVECTIVE FLUX OF ENTHALPY (NOT RAIN/SNOW).
! PDIFTQ     : TURBULENT FLUX (INC. Q NEGATIVE) OF SPECIFIC HUMIDITY.
! PDIFTS     : TURBULENT FLUX OF ENTHALPY (OR DRY STATIC ENERGY).
! PFCCQN     : CONVECTIVE CONDENSATION FLUX FOR ICE.
! PFCCQL     : CONVECTIVE CONDENSATION FLUX FOR LIQUID WATER.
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
! PQS        : SURFACE SPECIFIC HUMIDITY.

!  The same but for trajectory
!  ---------------------------
! PDIFCQ5    : CONVECTIVE FLUX OF SPECIFIC HUMIDITY (NOT RAIN/SNOW).
! PDIFCS5    : CONVECTIVE FLUX OF ENTHALPY (NOT RAIN/SNOW).
! PDIFTQ5    : TURBULENT FLUX (INC. Q NEGATIVE) OF SPECIFIC HUMIDITY.
! PDIFTS5    : TURBULENT FLUX OF ENTHALPY (OR DRY STATIC ENERGY).
! PFCCQN5    : CONVECTIVE CONDENSATION FLUX FOR ICE.
! PFCCQL5    : CONVECTIVE CONDENSATION FLUX FOR LIQUID WATER.
! PFPLCL5    : CONVECTIVE PRECIPITATION AS RAIN.
! PFPLCN5    : CONVECTIVE PRECIPITATION AS SNOW.
! PFPLSL5    : STRATIFORM PRECIPITATION AS RAIN.
! PFPLSN5    : STRATIFORM PRECIPITATION AS SNOW.
! PFRSO5     : SHORTWAVE RADIATIVE FLUX.
! PFRTH5     : LONGWAVE RADIATIVE FLUX.
! PFCSQN5    : STRATIFORM CONDENSATION FLUX FOR ICE.
! PFCSQL5    : STRATIFORM CONDENSATION FLUX FOR LIQUID WATER.
! PSTRCU5    : CONVECTIVE FLUX OF MOMENTUM "U".
! PSTRCV5    : CONVECTIVE FLUX OF MOMENTUM "V".
! PSTRDU5    : GRAVITY WAVE DRAG FLUX "U".
! PSTRDV5    : GRAVITY WAVE DRAG FLUX "V".
! PSTRTU5    : TURBULENT FLUX OF MOMENTUM "U".
! PSTRTV5    : TURBULENT FLUX OF MOMENTUM "V".

!-----------------------------------------------------------------------

! -   IMPLICIT ARGUMENTS.
!     ---------------------

! COMMON/YOMLUN /: UNITE NULOUT.
! COMMON/YOMCST /: UNIVERSAL CONSTANTS.
! COMMON/YOMPHY /: LOGICAL INDICATORS.
! COMMON/YOMPHY0, YOMPHY1, YOMPHY2, YOMPHY3/:
!       PHYSICAL CONSTANTS   (USED WITHIN METEO-FRANCE PHYSICS)
!       ( TEMPORARILY DIMENSIONLESS VERTICAL COORDINATE /YOMGEM/).

!-----------------------------------------------------------------------

!     Externes.
!     ---------

!     Methode.
!     --------
!     - ADJOINT OF THE INITIALIZATION OF THE PHYSICAL FLUXES.
!     - CALL THE ADJOINT OF PHYSICS SUBROUTINES OF SIMPLIFIED 
!       PHYSICAL PARAMETRIZATIONS.

!     Author.
!     -------
!        96-01-18 M.Janiskova

!     Modifications.
!     --------------
!        96-11-13 transmission coefficients for radiation scheme
!        97-08, introduce CDLOCK - J.M. Piriou.
!        97-11-17 calling radiation at the end (since it is adjoint
!                 then at the beginning) due to changed cloudiness
!                 parametrization - M. Janiskova
!        98-01, code optimalization and cleaning - M. Janiskova

!-----------------------------------------------------------------------

      USE YOMGEM   , ONLY : TEQA
      USE YOMPHY   , ONLY : LCONDWT  ,LNEIGE
      USE YOMCST   , ONLY : RG
      USE YOMPHY1  , ONLY : ALCRIN   ,ALRCN1   ,ALRCN2   ,EMCRIN   ,
     &            WCRIN
      USE YOMSIMPHL, ONLY : LCVRASP  ,LGWDSP   ,LRAYSP   ,LSTRASP  ,
     &            LVDIFSP

      IMPLICIT LOGICAL (L)
!     ------------------------------------------------------------------


!*
!     ------------------------------------------------------------------
!     DECLARATION OF THE ARGUMENTS

      CHARACTER*7 CDLOCK
      REAL PAPHI(KLON,0:KLEV),PAPRS(KLON,0:KLEV)
      REAL PAPHIF(KLON,KLEV) , PAPRSF(KLON,KLEV)
      REAL PDELP(KLON,KLEV)  , PRDELP(KLON,KLEV)
      REAL PU(KLON,KLEV), PV(KLON,KLEV), PT(KLON,KLEV), PQ(KLON,KLEV)
      REAL PCVGQ(KLON,KLEV)

      REAL PAC(KLON,(KLEV+1)*(KLEV+1))
      REAL PCOR(KLON,KLEV)

      REAL PRAB3C(KLON,KLEV),PRAB3N(KLON,KLEV),PRAB4C(KLON,KLEV)
     &    ,PRAB4N(KLON,KLEV),PRAB6C(KLON,KLEV),PRAB6N(KLON,KLEV)
      REAL PRAT1C(KLON,KLEV),PRAT1N(KLON,KLEV),PRAT2C(KLON,KLEV)
     &    ,PRAT2N(KLON,KLEV),PRAT3C(KLON,KLEV),PRAT3N(KLON,KLEV)
     &    ,PRAT4C(KLON,KLEV),PRAT4N(KLON,KLEV),PRAT5C(KLON,KLEV)
     &    ,PRAT5N(KLON,KLEV)

      REAL PTS(KLON) ,PSNS(KLON)  ,PQS(KLON),
     &     PTS1(KLON),PQS1(KLON)  ,PGETRL(KLON),PITM(KLON)  ,
     &     PVEG(KLON),PGZ0F(KLON) ,PVRLAN(KLON),PVRLDI(KLON),
     &     PALBF(KLON),PEMISF(KLON),PMU0(KLON),PGM(KLON)

      REAL PDIFCS(KLON,0:KLEV),PDIFTS(KLON,0:KLEV),
     &   PDIFCQ(KLON,0:KLEV),PDIFCQN(KLON,0:KLEV),PDIFCQL(KLON,0:KLEV),
     &   PDIFTQ(KLON,0:KLEV),PDIFTQN(KLON,0:KLEV),PDIFTQL(KLON,0:KLEV),
     &   PFCQNG(KLON,0:KLEV),PFPLCL (KLON,0:KLEV),PFPLCN (KLON,0:KLEV),
     &   PFPLSL(KLON,0:KLEV),PFPLSN (KLON,0:KLEV),
     &   PFRSO(KLON,0:KLEV,KSGST+1),PFRTH(KLON,0:KLEV,KSGST+1),
     &   PSTRCU(KLON,0:KLEV),
     &   PSTRCV(KLON,0:KLEV),PSTRDU(KLON,0:KLEV),PSTRDV(KLON,0:KLEV),
     &   PSTRTU(KLON,0:KLEV),PSTRTV(KLON,0:KLEV)

      REAL PFCCQN(KLON,0:KLEV),PFCCQL(KLON,0:KLEV),
     &     PFCSQN(KLON,0:KLEV),PFCSQL(KLON,0:KLEV)


      REAL PAPHI5(KLON,0:KLEV),PAPRS5(KLON,0:KLEV)
      REAL PAPHIF5(KLON,KLEV) , PAPRSF5(KLON,KLEV)
      REAL PDELP5(KLON,KLEV)  , PRDELP5(KLON,KLEV)
      REAL PU5(KLON,KLEV), PV5(KLON,KLEV), PT5(KLON,KLEV),
     &     PQ5(KLON,KLEV), PCVGQ5(KLON,KLEV)

      REAL PDIFCS5(KLON,0:KLEV),PDIFTS5(KLON,0:KLEV),
     &   PDIFCQ5(KLON,0:KLEV) ,PDIFCQN5(KLON,0:KLEV),
     &   PDIFCQL5(KLON,0:KLEV),PDIFTQ5(KLON,0:KLEV) ,
     &   PDIFTQN5(KLON,0:KLEV),PDIFTQL5(KLON,0:KLEV),
     &   PFCQNG5(KLON,0:KLEV) ,PFPLCL5 (KLON,0:KLEV),
     &   PFPLCN5 (KLON,0:KLEV),
     &   PFPLSL5(KLON,0:KLEV) ,PFPLSN5 (KLON,0:KLEV),
     &   PFRSO5(KLON,0:KLEV,KSGST+1),PFRTH5(KLON,0:KLEV,KSGST+1),
     &   PSTRCU5(KLON,0:KLEV),PSTRCV5(KLON,0:KLEV),
     &   PSTRDU5(KLON,0:KLEV),PSTRDV5(KLON,0:KLEV),
     &   PSTRTU5(KLON,0:KLEV),PSTRTV5(KLON,0:KLEV)

      REAL PFCCQN5(KLON,0:KLEV),PFCCQL5(KLON,0:KLEV),
     &     PFCSQN5(KLON,0:KLEV),PFCSQL5(KLON,0:KLEV)

      REAL PXTROV5(KLON,0:KLEV),PXUROV5(KLON,0:KLEV)
      REAL PKTROV5(KLON,0:KLEV),PKUROV5(KLON,0:KLEV)

      REAL PXDROV5(KLON),PXHROV5(KLON),PCDROV5(KLON),PCHROV5(KLON)

!*
!     -----------------------------------------------------------------
!     DECLARATION OF LOCAL VARIABLES OF PARAMETRIZATION

! - 2D (0:KLEV) .

! ZKTROV     : VERTICAL EXCHANGE COEFFICIENT OF T AND Q IN KG/(M*M*S).
! ZKUROV     : VERTICAL EXCHANGE COEFFICIENT OF U AND V IN KG/(M*M*S).
! ZXTROV     : "ANTI-FIBRILLATION" MULTIPLICATOR OF PKTROV.
! ZXUROV     : "ANTI-FIBRILLATION" MULTIPLICATOR OF PKUROV.
! ZFPLC      : SUM OF CONVECTIVE PRECIPITATION AS RAIN AND AS SNOW

! The same but for trajectory
! ---------------------------
! ZFPLC5     : SUM OF CONVECTIVE PRECIPITATION AS RAIN AND AS SNOW

! - 1D (DIAGNOSTIC) .

! ZCDROV     : PCD NORMALIZED BY WIND SPEED TIMES DENSITY.
! ZCHROV     : PCH NORMALIZED BY WIND SPEED TIMES DENSITY.
! ZXDROV     : "ANTI-FIBRILLATION" MULTIPLICATOR OF PCDROV.
! ZXHROV     : "ANTI-FIBRILLATION" MULTIPLICATOR OF PCHROV.
! ZNEIJ      : FRACTION OF SOIL COVERED BY SNOW.
! ZFCLL      : LATENT HEAT FLUX OVER LIQUID WATER (OR WET SOIL).
! ZFCLN      : LATENT HEAT FLUX OVER SNOW (OR ICE).
! ZFCS       : SENSIBLE HEAT FLUX AT SURFACE LEVEL.
! ZFEVL      : WATER VAPOR FLUX OVER LIQUID WATER (OR WET SOIL).
! ZFEVN      : WATER VAPOR FLUX OVER SNOW (OR ICE).
! ZLHS       : LATENT HEAT AT THE SURFACE.
! ZALB       : MODEL SURFACE SHORT ALBEDO.
! ZEMIS      : MODEL SURFACE LONGWAVE EMISSIVITY.


! - 1D (GEOGRAPHIC) .

! ZGZ0       : GRAVITY * ROUGHNESS LENGTH.


      REAL ZXTROV(KLON,0:KLEV),ZXUROV(KLON,0:KLEV)
      REAL ZKTROV(KLON,0:KLEV),ZKUROV(KLON,0:KLEV)
      REAL ZFPLC (KLON,0:KLEV)

      REAL ZXDROV(KLON),ZXHROV(KLON),ZCDROV(KLON),ZCHROV(KLON),
     &      ZGZ0(KLON),ZNEIJ(KLON),
     &      ZLHS(KLON),ZFEVL(KLON),ZFEVN(KLON),
     &      ZFCLL(KLON),ZFCLN(KLON),ZFCS(KLON),
     &      ZALB(KLON),ZEMIS(KLON)

      REAL ZNTS(KLON) 

      REAL ZFPLC5(KLON,0:KLEV)

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

      IF(CDLOCK.NE.'PARSAD ') CALL ABOR1('BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

!*
!**
!     -------------------------------------------------------------------
!     0. 1 - Some initialization and set variables to zero in the case of 
!            of non-calling parametrizations.
!     -------------------------------------------------------------------

      IJN=KLON

      DO JLEV = 0, KLEV
        DO JLON = KIDIA,KFDIA
          PDIFCQ5(JLON,JLEV) = 0.
          PDIFCS5(JLON,JLEV) = 0.
          PDIFTS5(JLON,JLEV) = 0.

          IF (.NOT.(LVDIFSP.AND.LCVRASP )) THEN
            PDIFTQ5(JLON,JLEV) = 0.
          ENDIF
          IF (.NOT.(LRAYSP.AND.LCVRASP)) THEN
            PFPLCL5(JLON,JLEV) = 0.
            PFPLCN5(JLON,JLEV) = 0.
          ENDIF

          PFPLSL5(JLON,JLEV) = 0.
          PFPLSN5(JLON,JLEV) = 0.
          PFCCQN5(JLON,JLEV) = 0.
          PFCCQL5(JLON,JLEV) = 0.
          PFCSQN5(JLON,JLEV) = 0.
          PFCSQL5(JLON,JLEV) = 0.
          PSTRCU5(JLON,JLEV) = 0.
          PSTRCV5(JLON,JLEV) = 0.
          PSTRDU5(JLON,JLEV) = 0.
          PSTRDV5(JLON,JLEV) = 0.
          PSTRTU5(JLON,JLEV) = 0.
          PSTRTV5(JLON,JLEV) = 0.
        ENDDO
      ENDDO

      DO JSG  = 1, KSGST+1
        DO JLEV = 0, KLEV
          DO JLON = KIDIA,KFDIA
            PFRSO5(JLON,JLEV,JSG) = 0.
            PFRTH5(JLON,JLEV,JSG) = 0.
          ENDDO
        ENDDO
      ENDDO

!*
!     -------------------------------------------------------------------
!     0. 2 - Computation of fraction of soil covered by snow
!            and roughness
!     -------------------------------------------------------------------
      DO JLON=KIDIA,KFDIA


!     Computations concerning the presence or absence of snow on ground.

        Z0CR=RG*ALRCN1
        Z0CRIW=1./(RG*ALRCN2)

        IF (LNEIGE) THEN
          ZNEIJ(JLON)=PITM(JLON)*PSNS(JLON)/(PSNS(JLON)+WCRIN)
          ZGZ0(JLON)=PGZ0F(JLON)+(Z0CR-PGZ0F(JLON))*PITM(JLON)*
     &     PSNS(JLON)
     &     /(PSNS(JLON)+WCRIN+Z0CRIW*PGZ0F(JLON))
        ELSE
          ZNEIJ(JLON)=0.
          ZGZ0(JLON)=PGZ0F(JLON)
        ENDIF

      ENDDO

!*
!     ------------------------------------------------------------------
!     0. 5 - Computation of convective precipitations, deep convective
!            scheme
!     ------------------------------------------------------------------

!        If (LCVRASP and LVDIFSP) then the multiplication of dynamic 
!        tendency of q by correction factor of local resolution of 
!        the model and by argument of the evaporation of the surface
!        is already done in APLPARSADT

!*
!     -------------------------------------------------------------------
!     0. 7 - Computation of radiative fluxes
!     -------------------------------------------------------------------

      IF (LRAYSP) THEN
        DO JLEV=KTDIA-1,KLEV
          DO JLON=KIDIA,KFDIA
            ZFPLC5(JLON,JLEV)=PFPLCL5(JLON,JLEV)+PFPLCN5(JLON,JLEV)
          ENDDO
        ENDDO    
      ENDIF

!     INITIALIZATION OF THE LOCAL VARIABLES


      DO JLEV = 0, KLEV
        DO JLON = KIDIA,KFDIA
          ZKTROV(JLON,JLEV) = 0.
          ZKUROV(JLON,JLEV) = 0.
          ZXTROV(JLON,JLEV) = 0.
          ZXUROV(JLON,JLEV) = 0.
          ZFPLC (JLON,JLEV) = 0.
        ENDDO
      ENDDO

      DO JLON = KIDIA,KFDIA
        ZCDROV(JLON)= 0.
        ZCHROV(JLON)= 0.
        ZXDROV(JLON)= 0.
        ZXHROV(JLON)= 0. 
        ZFCLL(JLON) = 0.
        ZFCLN(JLON) = 0.
        ZFCS(JLON)  = 0.
        ZFEVL(JLON) = 0.
        ZFEVN(JLON) = 0.
        ZLHS(JLON)  = 0.
      ENDDO

!*
!     ------------------------------------------------------------------
!     VIII - COMPUTATION OF THE FLUXES OF ENTHALPY AND SENSIBLE HEAT
!            (THE FUNCTION OF THE FLUXES OF PRECIPITATIONS AND
!             CONDENSATION)
!     ------------------------------------------------------------------

!      - IF IT IS NOT LIQUID WATER, THEN 
!                   THE FLUX OF CONDENSATION = THE FLUX OF PRECIPITATION

      IF (.NOT.LCONDWT) THEN
        DO JLEV = KTDIA, KLEV
          DO JLON = KIDIA, KFDIA
            PFPLSN(JLON,JLEV)=PFPLSN(JLON,JLEV)+PFCSQN(JLON,JLEV)
            PFCSQN(JLON,JLEV)=0.

            PFPLSL(JLON,JLEV)=PFPLSL(JLON,JLEV)+PFCSQL(JLON,JLEV)
            PFCSQL(JLON,JLEV)=0.

            PFPLCN(JLON,JLEV)=PFPLCN(JLON,JLEV)+PFCCQN(JLON,JLEV)
            PFCCQN(JLON,JLEV)=0.

            PFPLCL(JLON,JLEV)=PFPLCL(JLON,JLEV)+PFCCQL(JLON,JLEV)
            PFCCQL(JLON,JLEV)=0.
          ENDDO
        ENDDO
      ENDIF

!*
!     -------------------------------------------------------------------
!     VII - COMPUTATION OF RADIATIVE FLUXES
!     -------------------------------------------------------------------

      IF (LRAYSP) THEN

!        ALBEDO AND EMISSIVITY WITH SNOW

        DO JLON=KIDIA,KFDIA
          ZALB(JLON)=PALBF(JLON)-ZNEIJ(JLON)*(PALBF(JLON)
     &     -MAX(PALBF(JLON),ALCRIN))
          ZEMIS(JLON)=PEMISF(JLON)-ZNEIJ(JLON)*(PEMISF(JLON)-EMCRIN)
        ENDDO

!        COMPUTATION OF THE FLUXES

        CALL ACRADSAD ( KIDIA,KFDIA,KLON,KTDIA,KLEV,IJN,
     &   PT5,PAPRSF5,PQ5,PDELP5,PRDELP5,ZFPLC5,
     &   PT,PAPRSF,PQ,PDELP,PRDELP,ZFPLC,
     &   ZALB,ZEMIS,PMU0,PTS,
     &   PAC,PCOR,
     &   PRAB3C,PRAB3N,PRAB4C,PRAB4N,PRAB6C,PRAB6N,
     &   PRAT1C,PRAT1N,PRAT2C,PRAT2N,PRAT3C,PRAT3N,
     &   PRAT4C,PRAT4N,PRAT5C,PRAT5N,           
     &   PFRSO5,PFRTH5,
     &   PFRSO,PFRTH,'RADSAD ')

        DO JLEV=KTDIA-1,KLEV
          DO JLON=KIDIA,KFDIA
            PFPLCL(JLON,JLEV)=PFPLCL(JLON,JLEV)+ZFPLC(JLON,JLEV)
            PFPLCN(JLON,JLEV)=PFPLCN(JLON,JLEV)+ZFPLC(JLON,JLEV)
            ZFPLC(JLON,JLEV)=0.
          ENDDO
        ENDDO  

      ENDIF

!*
!     ------------------------------------------------------------------
!     VI - COMPUTATION OF WET-BULB CHARACTERISTICS AND STRATIFORM
!          PRECIPITATION FLUXES
!     ------------------------------------------------------------------
      IF ( LSTRASP ) THEN
        CALL ACQWLSRAD ( KIDIA,KFDIA,KLON,KTDIA,KLEV,
     &   PQ5,PT5,PAPRSF5,PDELP5,
     &   PQ,PT,PAPRSF,PDELP,
     &   PFPLSL5,PFPLSN5,
     &   PFPLSL,PFPLSN,'QWLSRAD' )
      ENDIF

!*
!     ------------------------------------------------------------------
!     V - COMPUTING CONVECTIVE PRECIPITATIONS, DEEP CONVECTIVE SCHEME
!     ------------------------------------------------------------------

      IF ( LCVRASP ) THEN
        CALL ACCONVAD ( KIDIA,KFDIA,KLON,KTDIA,KLEV,
     &   PAPHIF5,PAPRS5,PAPRSF5,PCVGQ5,
     &   PDELP5,PQ5,PRDELP5,PT5,PU5,PV5,
     &   PAPHIF,PAPRS,PAPRSF,PCVGQ,
     &   PDELP,PQ,PRDELP,PT,PU,PV,
     &   PTS,
     &   PDIFCQ5,PDIFCS5,PFPLCL5,PFPLCN5,
     &   PSTRCU5,PSTRCV5,
     &   PDIFCQ,PDIFCS,PFPLCL,PFPLCN,PSTRCU,PSTRCV,
     &   'CONVAD ')
      ENDIF

      IF ( LVDIFSP.AND.LCVRASP ) THEN
!        THE DYNAMIC TENDENCY OF Q IS MULTIPLIED BY CORRECTION FACTOR
!        OF LOCAL RESOLUTION OF THE MODEL AND BY ARGUMENT OF THE
!        EVAPORATION OF THE SURFACE

        DO JLEV=KLEV,KTDIA,-1
          DO JLON=KIDIA,KFDIA
            PRDELP(JLON,JLEV)=PRDELP(JLON,JLEV)-RG*(PDIFTQ5(JLON,JLEV)
     &       -PDIFTQ5(JLON,JLEV-1))*PCVGQ(JLON,JLEV)
            PDIFTQ(JLON,JLEV)=PDIFTQ(JLON,JLEV)
     &       -RG*PRDELP5(JLON,JLEV)*PCVGQ(JLON,JLEV)
            PDIFTQ(JLON,JLEV-1)=PDIFTQ(JLON,JLEV-1)
     &       +RG*PRDELP5(JLON,JLEV)*PCVGQ(JLON,JLEV)
            PCVGQ(JLON,JLEV)=PCVGQ(JLON,JLEV)/(1.+PGM(JLON)*TEQA)
          ENDDO
        ENDDO
      ENDIF

!*
!     ------------------------------------------------------------------
!     IV - COMPUTATION OF OROGRAPHIC GRAVITY WAVE DRAG
!     ------------------------------------------------------------------
      IF ( LGWDSP ) THEN
        CALL ACDRAGLAD (KIDIA,KFDIA,KLON,KTDIA,KLEV,
     &   PAPHI5,PAPHIF5,PAPRS5,PAPRSF5,PDELP5,PRDELP5,
     &   PU5,PV5,PT5,PQ5,
     &   PAPHI,PAPHIF,PAPRS,PAPRSF,PDELP,PRDELP,
     &   PU,PV,PT,PQ,
     &   PGETRL,PVRLAN,PVRLDI,PTS,PQS,
     &   PSTRDU5,PSTRDV5,
     &   PSTRDU,PSTRDV,'DRAGLAD')
      ENDIF

!*
!     ------------------------------------------------------------------
!     III - COMPUTATION OF VERTICAL TURBULENT EXCHANGE COEFFICIENTS 
!           AND SURFACE EXCHANGE COEFFICIENTS AND COMPUTATION OF
!           VERTICAL TURBULENT DIFFUSION
!     ------------------------------------------------------------------
      IF ( LVDIFSP) THEN
        DO JLON=KIDIA, KFDIA

          ZNTS(JLON)=PTS1(JLON)  

        ENDDO

        CALL ACDIFSPAD (KIDIA,KFDIA,KLON,KTDIA,KLEV,
     &   PAPHI5,PAPHIF5,PDELP5,PRDELP5,PT5,PQ5,
     &   PU5,PV5,PKTROV5,PKUROV5,PXTROV5,PXUROV5,
     &   PAPHI,PAPHIF,PDELP,PRDELP,PT,PQ,
     &   PU,PV,ZKTROV,ZKUROV,ZXTROV,ZXUROV,
     &   PCDROV5,PCHROV5,PXDROV5,PXHROV5,
     &   ZCDROV,ZCHROV,ZXDROV,ZXHROV,
     &   PITM,ZNEIJ,PQS,PTS,ZNTS,PTS1,PQS1,
     &   PDIFTQ5,PDIFTS5,PSTRTU5,PSTRTV5,
     &   PDIFTQ,PDIFTS,PSTRTU,PSTRTV,
     &   ZFCLL,ZFCLN,ZFCS,ZFEVL,ZFEVN,ZLHS,'DIFSPAD')

        CALL ACTSECAD (KIDIA,KFDIA,KLON,KTDIA,KLEV,
     &   PAPHI5,PAPHIF5,PAPRS5,PAPRSF5,PQ5,PT5,PU5,PV5,
     &   PAPHI,PAPHIF,PAPRS,PAPRSF,PQ,PT,PU,PV,
     &   PQS,PTS,ZGZ0,
     &   PKTROV5,PKUROV5,PXTROV5,PXUROV5,
     &   ZKTROV,ZKUROV,ZXTROV,ZXUROV,
     &   PCDROV5,PCHROV5,PXDROV5,PXHROV5, 
     &   ZCDROV,ZCHROV,ZXDROV,ZXHROV,'TSECAD ' )

      ENDIF

!*
!     ------------------------------------------------------------------
!     I - SET VARIABLES TO ZERO IN THE CASE OF NON-CALLING
!         PARAMETRIZATIONS.
!     ------------------------------------------------------------------

      DO JLEV = 0, KLEV
        DO JLON = KIDIA,KFDIA
          PDIFCQ(JLON,JLEV) = 0.
          PDIFCS(JLON,JLEV) = 0.
          PDIFTQ(JLON,JLEV) = 0.
          PDIFTS(JLON,JLEV) = 0.
          PFPLCL(JLON,JLEV) = 0.
          PFPLCN(JLON,JLEV) = 0.
          PFPLSL(JLON,JLEV) = 0.
          PFPLSN(JLON,JLEV) = 0.
          PFCCQN(JLON,JLEV) = 0.
          PFCCQL(JLON,JLEV) = 0.
          PFCSQN(JLON,JLEV) = 0.
          PFCSQL(JLON,JLEV) = 0.
          PSTRCU(JLON,JLEV) = 0.
          PSTRCV(JLON,JLEV) = 0.
          PSTRDU(JLON,JLEV) = 0.
          PSTRDV(JLON,JLEV) = 0.
          PSTRTU(JLON,JLEV) = 0.
          PSTRTV(JLON,JLEV) = 0.
        ENDDO
      ENDDO

      DO JSG  = 1, KSGST+1
        DO JLEV = 0, KLEV
          DO JLON = KIDIA,KFDIA
            PFRSO(JLON,JLEV,JSG) = 0.
            PFRTH(JLON,JLEV,JSG) = 0.
          ENDDO
        ENDDO
      ENDDO

      DO JLON = KIDIA,KFDIA
        ZFCLL(JLON) = 0.
        ZFCLN(JLON) = 0.
        ZFCS(JLON)  = 0.
        ZFEVL(JLON) = 0.
        ZFEVN(JLON) = 0.
        ZLHS(JLON)  = 0.
      ENDDO

!*
!     ------------------------------------------------------------------
!     0. 8 - Computation of the fluxes of enthalpy and sensible heat
!            (the function of the fluxes of precipitations and
!             condensation)
!     ------------------------------------------------------------------

!      - If it is not liquid water then
!                   the flux of condensation = the flux of precipitation

      IF (.NOT.LCONDWT) THEN
        DO JLEV = KTDIA, KLEV
          DO JLON = KIDIA, KFDIA
            PFCCQL5(JLON,JLEV) = PFPLCL5(JLON,JLEV)
            PFCCQN5(JLON,JLEV) = PFPLCN5(JLON,JLEV)
            PFCSQL5(JLON,JLEV) = PFPLSL5(JLON,JLEV)
            PFCSQN5(JLON,JLEV) = PFPLSN5(JLON,JLEV)
          ENDDO
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE APLPARSAD
