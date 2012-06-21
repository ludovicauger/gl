#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE CUASCNTL
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , PTSPHY
     &   , PTENH5,   PQENH5,   PUEN5,    PVEN5
     &   , PTEN5,    PQEN5,    PQSEN5
     &   , PGEO5,    PGEOH5,   PAP5,     PAPH5
     &   , PTENQ5,   PVERVEL5, KLWMIN
     &   , LDLAND,   LDCUM,    KTYPE,    KLAB
     &   , PTU5,     PQU5,     PLU5,     PUU5,     PVU5
     &   , PMFU5,    PMFUB5,   PENTR5,   PLGLAC5
     &   , PMFUS5,   PMFUQ5,   PMFUL5,   PLUDE5,   PDMFUP5
     &   , PDMFEN5
     &   , KCBOT,    KCTOP,    KCTOP0 
     &   , PTENH,    PQENH,    PUEN,     PVEN
     &   , PTEN,     PQEN,     PQSEN
     &   , PGEO,     PGEOH,    PAP,      PAPH
     &   , PTENQ,    PVERVEL
     &   , PTU,      PQU,      PLU,      PUU,      PVU
     &   , PMFU,     PMFUB,    PENTR,    PLGLAC
     &   , PMFUS,    PMFUQ,    PMFUL,    PLUDE,    PDMFUP )

!          THIS ROUTINE DOES THE CALCULATIONS FOR CLOUD ASCENTS
!          FOR CUMULUS PARAMETERIZATION
!          (Tangent linear)

!          J.F. MAHFOUF      E.C.M.W.F.     05/12/96

!          Adapted from

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!          PURPOSE.
!          --------
!          TO PRODUCE CLOUD ASCENTS FOR CU-PARAMETRIZATION
!          (VERTICAL PROFILES OF T,Q,L,U AND V AND CORRESPONDING
!           FLUXES AS WELL AS PRECIPITATION RATES)

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUMASTRTL*.

!          METHOD.
!          --------
!          LIFT SURFACE AIR DRY-ADIABATICALLY TO CLOUD BASE
!          AND THEN CALCULATE MOIST ASCENT FOR
!          ENTRAINING/DETRAINING PLUME.
!          ENTRAINMENT AND DETRAINMENT RATES DIFFER FOR
!          SHALLOW AND DEEP CUMULUS CONVECTION.
!          IN CASE THERE IS NO PENETRATIVE OR SHALLOW CONVECTION
!          CHECK FOR POSSIBILITY OF MID LEVEL CONVECTION
!          (CLOUD BASE VALUES CALCULATED IN *CUBASMC*)

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KLWMIN*       LEVEL OF MAXIMUM VERTICAL VELOCITY
!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KCBOT*        CLOUD BASE LEVEL

!    INPUT PARAMETERS (REAL):

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                      S
!    *PTENH5*       ENV. TEMPERATURE (T+1) ON HALF LEVELS       (Trajectory)
!    *PQENH5*       ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS    (Trajectory)
!    *PUEN5*        PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)    (Trajectory)
!    *PVEN5*        PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)    (Trajectory)
!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)   (Trajectory)
!    *PQEN5*        PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)(Trajectory)
!    *PQSEN5*       ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1) (Trajectory)
!    *PGEO5*        GEOPOTENTIAL                                (Trajectory)
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                 (Trajectory)
!    *PAP5*         PROVISIONAL PRESSURE ON FULL LEVELS         (Trajectory)
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS         (Trajectory)
!    *PTENQ5*       MOISTURE TENDENCY                           (Trajectory)
!    *PVERVEL5*     VERTICAL VELOCITY                           (Trajectory)

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS          K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS     KG/KG
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)      M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)      M/S
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)      K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1) KG/KG
!    *PQSEN*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)  KG/KG
!    *PGEO*         GEOPOTENTIAL                                 M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                  M2/S2
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS           PA
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS           PA
!    *PTENQ*        MOISTURE TENDENCY                            KG/(KG S)
!    *PVERVEL*      VERTICAL VELOCITY                            PA/S

!    INPUT PARAMETERS (LOGICAL):

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)
!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!    UPDATED PARAMETERS (INTEGER):

!    *KLAB*         FLAG KLAB=1 FOR SUBCLOUD LEVELS
!                        KLAB=2 FOR CLOUD LEVELS

!    UPDATED PARAMETERS (REAL):

!    *PTU5*         TEMPERATURE IN UPDRAFTS                    (Trajectory) 
!    *PQU5*         SPEC. HUMIDITY IN UPDRAFTS                 (Trajectory) 
!    *PLU5*         LIQUID WATER CONTENT IN UPDRAFTS           (Trajectory) 
!    *PUU5*         U-VELOCITY IN UPDRAFTS                     (Trajectory) 
!    *PVU5*         V-VELOCITY IN UPDRAFTS                     (Trajectory) 

!    *PTU*          TEMPERATURE IN UPDRAFTS                        K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                   KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS             KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                        M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                        M/S

!    OUTPUT PARAMETERS (INTEGER):

!    *KCTOP*        CLOUD TOP LEVEL
!    *KCTOP0*       FIRST GUESS OF CLOUD TOP LEVEL 

!    OUTPUT PARAMETERS (REAL):

!    *PMFU5*        MASSFLUX IN UPDRAFTS                       (Trajectory)
!    *PMFUB5*       MASSFLUX IN UPDRAFTS AT CLOUD BASE         (Trajectory)
!    *PENTR5*       FRACTIONAL MASS ENTRAINMENT RATE           (Trajectory)
!    *PMFUS5*       FLUX OF DRY STATIC ENERGY IN UPDRAFTS      (Trajectory)
!    *PMFUQ5*       FLUX OF SPEC. HUMIDITY IN UPDRAFTS         (Trajectory)
!    *PMFUL5*       FLUX OF LIQUID WATER IN UPDRAFTS           (Trajectory)
!    *PLUDE5*       DETRAINED LIQUID WATER                     (Trajectory)
!    *PLGLAC5*      FROZEN CLOUD WATER CONTENT                 (Trajectory)
!    *PDMFUP5*      FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS     (Trajectory)

!    *PMFU*         MASSFLUX IN UPDRAFTS                         KG/(M2*S)
!    *PMFUB*        MASSFLUX IN UPDRAFTS AT CLOUD BASE           KG/(M2*S)
!    *PENTR*        FRACTIONAL MASS ENTRAINMENT RATE              1/M
!    *PMFUS*        FLUX OF DRY STATIC ENERGY IN UPDRAFTS         J/(M2*S)
!    *PMFUQ*        FLUX OF SPEC. HUMIDITY IN UPDRAFTS           KG/(M2*S)
!    *PMFUL*        FLUX OF LIQUID WATER IN UPDRAFTS             KG/(M2*S)
!    *PLUDE*        DETRAINED LIQUID WATER                       KG/(M3*S)
!    *PLGLAC*       FROZEN CLOUD WATER CONTENT                   KG/KG
!    *PDMFUP*       FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS       KG/(M2*S)


!          EXTERNALS
!          ---------
!          *CUADJTQTL* ADJUST T AND Q DUE TO CONDENSATION IN ASCENT
!          *CUENTRTL*  CALCULATE ENTRAINMENT/DETRAINMENT RATES
!          *CUBASMCTL* CALCULATE CLOUD BASE VALUES FOR MIDLEVEL CONVECTION

!          REFERENCE
!          ---------
!          (TIEDTKE,1989)

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,RCPD     ,RETV     ,RLVTT    ,
     &            RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RALFDCP  ,RTWAT    ,RTBER    ,
     &            RTICE
      USE YOECUMF  , ONLY : RMFCMIN  ,RPRCON   ,LMFDUDV
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1

      IMPLICIT LOGICAL (L)


      REAL     PTENH5(KLON,KLEV),      PQENH5(KLON,KLEV),
     &         PUEN5(KLON,KLEV),       PVEN5(KLON,KLEV),
     &         PTEN5(KLON,KLEV),       PQEN5(KLON,KLEV),
     &         PGEO5(KLON,KLEV),       PGEOH5(KLON,KLEV+1),
     &         PAP5(KLON,KLEV),        PAPH5(KLON,KLEV+1),
     &         PQSEN5(KLON,KLEV),      PTENQ5(KLON,KLEV),
     &         PVERVEL5(KLON,KLEV)

      REAL     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),
     &         PUEN(KLON,KLEV),        PVEN(KLON,KLEV),
     &         PTEN(KLON,KLEV),        PQEN(KLON,KLEV),
     &         PGEO(KLON,KLEV),        PGEOH(KLON,KLEV+1),
     &         PAP(KLON,KLEV),         PAPH(KLON,KLEV+1),
     &         PQSEN(KLON,KLEV),       PTENQ(KLON,KLEV),
     &         PVERVEL(KLON,KLEV)

      REAL     PTU5(KLON,KLEV),        PQU5(KLON,KLEV),
     &         PUU5(KLON,KLEV),        PVU5(KLON,KLEV),
     &         PMFU5(KLON,KLEV),       PLGLAC5(KLON,KLEV),
     &         PMFUB5(KLON),           PENTR5(KLON),
     &         PMFUS5(KLON,KLEV),      PMFUQ5(KLON,KLEV),
     &         PLU5(KLON,KLEV),        PLUDE5(KLON,KLEV),
     &         PMFUL5(KLON,KLEV),      PDMFUP5(KLON,KLEV)

      REAL     PDMFEN5(KLON,KLEV)

      REAL     PTU(KLON,KLEV),         PQU(KLON,KLEV),
     &         PUU(KLON,KLEV),         PVU(KLON,KLEV),
     &         PMFU(KLON,KLEV),        PLGLAC(KLON,KLEV),
     &         PMFUB(KLON),            PENTR(KLON),
     &         PMFUS(KLON,KLEV),       PMFUQ(KLON,KLEV),
     &         PLU(KLON,KLEV),         PLUDE(KLON,KLEV),
     &         PMFUL(KLON,KLEV),       PDMFUP(KLON,KLEV)

      INTEGER  KLWMIN(KLON),           KTYPE(KLON),
     &         KLAB(KLON,KLEV),        KCBOT(KLON),
     &         KCTOP(KLON),            KCTOP0(KLON)
      LOGICAL  LDLAND(KLON),           LDCUM(KLON)

      REAL     ZDMFEN5(KLON),          ZDMFDE5(KLON),
     &         ZMFUU5(KLON),           ZMFUV5(KLON),
     &         ZPBASE5(KLON),          ZQOLD5(KLON),
     &         ZLRAIN5(KLON,KLEV),     ZKINE5(KLON,KLEV),
     &         ZBUO5(KLON,KLEV),       ZLUOLD5(KLON),
     &         ZPRECIP5(KLON)
      REAL     ZDLAND5(KLON)
      REAL     ZPH5(KLON)

      REAL     ZDMFEN(KLON),           ZDMFDE(KLON),
     &         ZMFUU(KLON),            ZMFUV(KLON),
     &         ZPBASE(KLON),           ZQOLD(KLON),
     &         ZLRAIN(KLON,KLEV),      ZKINE(KLON,KLEV),
     &         ZBUO(KLON,KLEV),        ZLUOLD(KLON),
     &         ZPRECIP(KLON)
      REAL     ZDLAND(KLON)
      REAL     ZPH(KLON)
      LOGICAL  LLFLAG(KLON),           LLO1(KLON),
     &         LLO2,                   LLO3


!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
!----------------------------------------------------------------------

!*    1.           SPECIFY PARAMETERS
!                  ------------------

!**************************************************************

!   TEMPORARY DEFINE RPRCON FOR NEW CLOUD SCHEME HERE

!**************************************************************

      RPRCON=1.E-3

!**************************************************************
      ZCONS2=1./(RG*PTSPHY)
      ZTGLACE=RTT  -13.
      ZFACBUO=0.5/(1.+0.5)
      ZPRCDGW=RPRCON/RG
      CLCRIT=0.5E-3
      CLDMAX=5.E-3
      CWIFRAC=0.5
      CPRC2=0.5
      CWDRAG=(3./8.)*0.506/0.2/RG


!----------------------------------------------------------------------

!     2.           SET DEFAULT VALUES
!                  ------------------

      LLO3=.FALSE.
      DO JL=KIDIA,KFDIA
        ZMFUU5(JL)=0.
        ZMFUV5(JL)=0.
        IF(.NOT.LDCUM(JL)) KTYPE(JL)=0
      ENDDO
      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          PLU5(JL,JK)=0.
          PMFU5(JL,JK)=0.
          PMFUS5(JL,JK)=0.
          PMFUQ5(JL,JK)=0.
          PMFUL5(JL,JK)=0.
          PLUDE5(JL,JK)=0.
          PLGLAC5(JL,JK)=0.
          PDMFUP5(JL,JK)=0.
          ZLRAIN5(JL,JK)=0.
          ZKINE5(JL,JK)=0.
          ZBUO5(JL,JK)=0.
          IF(.NOT.LDCUM(JL).OR.KTYPE(JL).EQ.3) KLAB(JL,JK)=0
          IF(.NOT.LDCUM(JL).AND.PAPH5(JL,JK).LT.4.E4) KCTOP0(JL)=JK

          PDMFEN5(JL,JK)=0.

        ENDDO
      ENDDO
!DIR$ IVDEP
!OCL NOVREC
      DO JL=KIDIA,KFDIA
        IF(LDLAND(JL)) THEN
          ZDLAND5(JL)=3.0E4
          ZDPHI5=PGEOH5(JL,KCTOP0(JL))-PGEOH5(JL,KCBOT(JL))
          IF(PTU5(JL,KCTOP0(JL)).GE.ZTGLACE) THEN
            ZDLAND5(JL)=ZDPHI5
          ENDIF   
!jfm         ZDLAND5(JL)=MAX(3.0E4,ZDLAND5(JL))
!jfm         ZDLAND5(JL)=MIN(5.0E4,ZDLAND5(JL))
          IF (ZDLAND5(JL).LT.3.0E4) THEN
            ZDLAND5(JL) = 3.0E4
          ELSEIF (ZDLAND5(JL).GT.5.0E4) THEN
            ZDLAND5(JL) = 5.0E4  
          ENDIF    
        ENDIF
      ENDDO


!----------------------------------------------------------------------

!     3.0          INITIALIZE VALUES AT LIFTING LEVEL
!                  ----------------------------------

      DO JL=KIDIA,KFDIA
        KCTOP(JL)=KLEV-1
        IF(.NOT.LDCUM(JL)) THEN
          KCBOT(JL)=KLEV-1
          PMFUB5(JL)=0.
          PQU5(JL,KLEV)=0.
        ENDIF
        PMFU5(JL,KLEV)=PMFUB5(JL)
        PMFUS5(JL,KLEV)=PMFUB5(JL)*(RCPD*PTU5(JL,KLEV)+PGEOH5(JL,KLEV))
        PMFUQ5(JL,KLEV)=PMFUB5(JL)*PQU5(JL,KLEV)
        IF(LMFDUDV) THEN
          ZMFUU5(JL)=PMFUB5(JL)*PUU5(JL,KLEV)
          ZMFUV5(JL)=PMFUB5(JL)*PVU5(JL,KLEV)
        ENDIF
      ENDDO
      DO JL=KIDIA,KFDIA
        LDCUM(JL)=.FALSE.
      ENDDO


!----------------------------------------------------------------------

!     4.           DO ASCENT: SUBCLOUD LAYER (KLAB=1) ,CLOUDS (KLAB=2)
!                  BY DOING FIRST DRY-ADIABATIC ASCENT AND THEN
!                  BY ADJUSTING T,Q AND L ACCORDINGLY IN *CUADJTQ*,
!                  THEN CHECK FOR BUOYANCY AND SET FLAGS ACCORDINGLY
!                  -------------------------------------------------

      DO JK=KLEV-1,3,-1

!                  SPECIFY CLOUD BASE VALUES FOR MIDLEVEL CONVECTION
!                  IN *CUBASMCNTL* IN CASE THERE IS NOT ALREADY CONVECTION
!                  ----------------------------------------------------

        IK=JK
        CALL CUBASMCNTL
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , IK
     &   , PTEN5,    PQEN5,    PQSEN5,   PUEN5,    PVEN5
     &   , PVERVEL5, PGEO5,    PGEOH5,   LDCUM,    KTYPE,    KLAB
     &   , KCBOT,    PMFU5,    PMFUB5,   PENTR5,   ZLRAIN5
     &   , PTU5,     PQU5,     PLU5,     PUU5,     PVU5
     &   , PMFUS5,   PMFUQ5,   PMFUL5,   PDMFUP5,  ZMFUU5,   ZMFUV5
     &   , PTEN,     PQEN,     PQSEN,    PUEN,     PVEN
     &   , PVERVEL,  PGEO,     PGEOH
     &   , PMFU,     PMFUB,    PENTR,    ZLRAIN
     &   , PTU,      PQU,      PLU,      PUU,      PVU
     &   , PMFUS,    PMFUQ,    PMFUL,    PDMFUP,   ZMFUU,    ZMFUV)

        IS=0
        DO JL=KIDIA,KFDIA
          ZPRECIP5(JL)=0.
          LLO1(JL)=.FALSE.
          IS=IS+KLAB(JL,JK+1)
          IF(KLAB(JL,JK+1).EQ.0) KLAB(JL,JK)=0
          IF(KLAB(JL,JK+1).GT.0) THEN
            LLFLAG(JL)=.TRUE.
          ELSE
            LLFLAG(JL)=.FALSE.
          ENDIF
          ZPH5(JL)=PAPH5(JL,JK)
          IF(KTYPE(JL).EQ.3.AND.JK.EQ.KCBOT(JL)) THEN
            ZMFMAX5=(PAPH5(JL,JK)-PAPH5(JL,JK-1))*ZCONS2
            IF(PMFUB5(JL).GT.ZMFMAX5) THEN
              ZFAC5=ZMFMAX5/PMFUB5(JL)
              PMFU5(JL,JK+1)=PMFU5(JL,JK+1)*ZFAC5
              PMFUS5(JL,JK+1)=PMFUS5(JL,JK+1)*ZFAC5
              PMFUQ5(JL,JK+1)=PMFUQ5(JL,JK+1)*ZFAC5
              ZMFUU5(JL)=ZMFUU5(JL)*ZFAC5
              ZMFUV5(JL)=ZMFUV5(JL)*ZFAC5
              PMFUB5(JL)=ZMFMAX5
            ENDIF
          ENDIF
        ENDDO

        IF(IS.GT.0) LLO3=.TRUE.


!*                  SPECIFY ENTRAINMENT RATES IN *CUENTRTL*
!                   ---------------------------------------

        IK=JK
        CALL CUENTRTL
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , IK,       KLWMIN,   KTYPE,    KCBOT,    KCTOP0
     &   , LDCUM,    LLO3
     &   , PTENH5,   PQENH5,   PTENQ5,   PAPH5,    PAP5
     &   , PMFU5,    PENTR5
     &   , ZPBASE5,  ZDMFEN5,  ZDMFDE5
     &   , PTENH,    PQENH,    PTENQ,    PAPH,     PAP
     &   , PMFU,     PENTR
     &   , ZPBASE,   ZDMFEN,   ZDMFDE )



!                  DO ADIABATIC ASCENT FOR ENTRAINING/DETRAINING PLUME
!                  ---------------------------------------------------

        IF(LLO3) THEN

          DO JL=KIDIA,KFDIA
            IF(LLFLAG(JL)) THEN
              IF(JK.LT.KCBOT(JL)) THEN
                ZMFTEST5=PMFU5(JL,JK+1)+ZDMFEN5(JL)-ZDMFDE5(JL)
!jfm               ZMFMAX5=MIN(ZMFTEST5,
!jfm     *                (PAPH5(JL,JK)-PAPH5(JL,JK-1))*ZCONS2)
                IF ((PAPH5(JL,JK)-PAPH5(JL,JK-1))*ZCONS2.LT.ZMFTEST5) 
     &           THEN
                  ZMFMAX5 = (PAPH5(JL,JK)-PAPH5(JL,JK-1))*ZCONS2
                ELSE
                  ZMFMAX5 = ZMFTEST5
                ENDIF   
!jfm               ZDMFEN5(JL)=MAX(ZDMFEN5(JL)-MAX(ZMFTEST5-ZMFMAX5,0.),0.)
                IF ((ZMFTEST5-ZMFMAX5).LT.0.) THEN
                  Z1S5 = 0.
                ELSE
                  Z1S5 = ZMFTEST5-ZMFMAX5   
                ENDIF   
                IF ((ZDMFEN5(JL)-Z1S5).LT.0.) THEN
                  ZDMFEN5(JL) = 0.
                ELSE   
                  ZDMFEN5(JL) = ZDMFEN5(JL)-Z1S5
                ENDIF   
              ENDIF
!jfm            ZDMFDE5(JL)=MIN(ZDMFDE5(JL),0.75*PMFU5(JL,JK+1))
              IF (ZDMFDE5(JL).GT.0.75*PMFU5(JL,JK+1)) THEN
                ZDMFDE5(JL) = 0.75*PMFU5(JL,JK+1)
              ENDIF   

              PDMFEN5(JL,JK) = ZDMFEN5(JL)-ZDMFDE5(JL)

              PMFU5(JL,JK)=PMFU5(JL,JK+1)+ZDMFEN5(JL)-ZDMFDE5(JL)
              ZQEEN5=PQENH5(JL,JK+1)*ZDMFEN5(JL)
              ZSEEN5=(RCPD*PTENH5(JL,JK+1)+PGEOH5(JL,JK+1))*ZDMFEN5(JL)
              ZSCDE5=(RCPD*PTU5(JL,JK+1)+PGEOH5(JL,JK+1))*ZDMFDE5(JL)
              ZQUDE5=PQU5(JL,JK+1)*ZDMFDE5(JL)
              PLUDE5(JL,JK)=PLU5(JL,JK+1)*ZDMFDE5(JL)
              ZMFUSK5=PMFUS5(JL,JK+1)+ZSEEN5-ZSCDE5
              ZMFUQK5=PMFUQ5(JL,JK+1)+ZQEEN5-ZQUDE5
              ZMFULK5=PMFUL5(JL,JK+1)    -PLUDE5(JL,JK)
!jfm            PLU5(JL,JK)=ZMFULK5*(1./MAX(RMFCMIN,PMFU5(JL,JK)))
!jfm            PQU5(JL,JK)=ZMFUQK5*(1./MAX(RMFCMIN,PMFU5(JL,JK)))
!jfm            PTU5(JL,JK)=(ZMFUSK5*(1./MAX(RMFCMIN,PMFU5(JL,JK)))-
!jfm     1               PGEOH5(JL,JK))/RCPD
!jfm            PTU5(JL,JK)=MAX(100.,PTU5(JL,JK))
!jfm            PTU5(JL,JK)=MIN(400.,PTU5(JL,JK))
              IF (PMFU5(JL,JK).LT.RMFCMIN) THEN
                Z2S5 = 1./RMFCMIN
              ELSE
                Z2S5 = 1./PMFU5(JL,JK)
              ENDIF      
              PLU5(JL,JK)=ZMFULK5*Z2S5
              PQU5(JL,JK)=ZMFUQK5*Z2S5 
              PTU5(JL,JK)=(ZMFUSK5*Z2S5-PGEOH5(JL,JK))/RCPD
              IF (PTU5(JL,JK).GT.400.) THEN
                PTU5(JL,JK) = 400.
              ELSEIF (PTU5(JL,JK).LT.100.) THEN
                PTU5(JL,JK) = 100.
              ENDIF    

              ZQOLD5(JL)=PQU5(JL,JK)
              ZLRAIN5(JL,JK)=ZLRAIN5(JL,JK+1)*
     &         (PMFU5(JL,JK+1)-ZDMFDE5(JL))*Z2S5
              ZLUOLD5(JL)=PLU5(JL,JK)
            ELSE
              ZQOLD5(JL)=0.0
            ENDIF
          ENDDO


!                  DO CORRECTIONS FOR MOIST ASCENT
!                  BY ADJUSTING T,Q AND L IN *CUADJTQTL*
!                  -------------------------------------

          IK=JK
          ICALL=1
!         CALL CUADJTQTL
!     *   ( KIDIA,    KFDIA,   KLON,     KTDIA,    KLEV
!     *   , IK
!     *   , ZPH5,     PTU5,    PQU5
!     *   , ZPH ,     PTU,     PQU,      LLFLAG,  ICALL )

          CALL CUADJTQ
     &     ( KIDIA,    KFDIA,   KLON,     KTDIA,    KLEV
     &     , IK
     &     , ZPH5,     PTU5,    PQU5,     LLFLAG,  ICALL )

!DIR$ IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            IF(LLFLAG(JL).AND.PQU5(JL,JK).NE.ZQOLD5(JL)) THEN
              IF (LPHYLIN) THEN
                ZOEALFA5  = 0.5*(TANH(RLPAL1*(PTU5(JL,JK  )-RLPTRC))+1.)
                ZOEALFAP5 = 0.5*(TANH(RLPAL1*(PTU5(JL,JK+1)-RLPTRC))+1.)
                PLGLAC5(JL,JK)=PLU5(JL,JK)*((1.-ZOEALFA5)-(1.-
     &           ZOEALFAP5))
              ELSE
                PLGLAC5(JL,JK)=PLU5(JL,JK)*((1.-FOEALFA(PTU5(JL,JK)))-
     &           (1.-FOEALFA(PTU5(JL,JK+1))))
              ENDIF   
              PTU5(JL,JK)=PTU5(JL,JK)+RALFDCP*PLGLAC5(JL,JK)
            ENDIF
          ENDDO
          DO JL=KIDIA,KFDIA
            IF(LLFLAG(JL).AND.PQU5(JL,JK).NE.ZQOLD5(JL)) THEN
              KLAB(JL,JK)=2
              PLU5(JL,JK)=PLU5(JL,JK)+ZQOLD5(JL)-PQU5(JL,JK)
              ZBC5=PTU5(JL,JK)*(1.+RETV*PQU5(JL,JK)-PLU5(JL,JK+1)-
     &         ZLRAIN5(JL,JK+1))
              ZBE5=PTENH5(JL,JK)*(1.+RETV*PQENH5(JL,JK))
              ZBUO5(JL,JK)=ZBC5-ZBE5
              IF(KLAB(JL,JK+1).EQ.1) THEN
                IF(ZBUO5(JL,JK).GT.-0.5) THEN
                  ZKINE5(JL,JK)=0.5
                  KCTOP(JL)=JK
                  LDCUM(JL)=.TRUE.
                ELSE
                  KLAB(JL,JK)=0
                  PMFU5(JL,JK)=0.
                  PLUDE5(JL,JK)=0.
                  PLU5(JL,JK)=0.
                ENDIF
              ELSE
                IF(ZBUO5(JL,JK).LT.0..AND.KLAB(JL,JK+1).EQ.2) THEN
                  PTENH5(JL,JK)=0.5*(PTEN5(JL,JK)+PTEN5(JL,JK-1))
                  PQENH5(JL,JK)=0.5*(PQEN5(JL,JK)+PQEN5(JL,JK-1))
                  ZBUO5(JL,JK)=ZBC5-PTENH5(JL,JK)*(1.+RETV*PQENH5(JL,
     &             JK))
                ENDIF
                ZBUOC5=(ZBUO5(JL,JK)/(PTENH5(JL,JK)*(1.+RETV*PQENH5(JL,
     &           JK)))
     &           +ZBUO5(JL,JK+1)/(PTENH5(JL,JK+1)*(1.+RETV*
     &           PQENH5(JL,JK+1))))*0.5
                ZDKBUO5=(PGEOH5(JL,JK)-PGEOH5(JL,JK+1))*ZFACBUO*ZBUOC5
!jfm            ZDKEN5=MIN(1.,(1 + RG*CWDRAG)* 
!jfm     1            ZDMFEN5(JL)/MAX(RMFCMIN,PMFU5(JL,JK+1)))
                IF (PMFU5(JL,JK+1).LT.RMFCMIN) THEN
                  Z3S5 = 1./RMFCMIN
                ELSE
                  Z3S5 = 1./PMFU5(JL,JK+1)
                ENDIF    
                IF (((1. + RG*CWDRAG)* ZDMFEN5(JL)*Z3S5).LT.1.) THEN
                  ZDKEN5 = (1. + RG*CWDRAG)* ZDMFEN5(JL)*Z3S5
                ELSE
                  ZDKEN5 = 1.
                ENDIF   
                ZKINE5(JL,JK)=(ZKINE5(JL,JK+1)*(1-ZDKEN5)+ZDKBUO5)/
     &           (1+ZDKEN5)
                IF(ZBUO5(JL,JK).LT.0..AND.KLAB(JL,JK+1).EQ.2) THEN
!jfm               ZKEDKE5=ZKINE5(JL,JK)/MAX(1.E-10,ZKINE5(JL,JK+1))
!jfm               ZKEDKE5=MAX(0.,MIN(1.,ZKEDKE5))
                  IF (ZKINE5(JL,JK+1).LT.1.E-10) THEN
                    Z4S5 = 1.E-10
                  ELSE
                    Z4S5 = ZKINE5(JL,JK+1)  
                  ENDIF   
                  ZKEDKE5= ZKINE5(JL,JK)/Z4S5
                  IF (ZKEDKE5.GT.1.) THEN
                    ZKEDKE5 = 1.
                  ELSEIF (ZKEDKE5.LT.0.) THEN
                    ZKEDKE5 = 0.
                  ENDIF   
                  ZMFUN5=SQRT(ZKEDKE5)*PMFU5(JL,JK+1)
!jfm               ZDMFDE5(JL)=MAX(ZDMFDE5(JL),PMFU5(JL,JK+1)-ZMFUN5)
                  IF ((PMFU5(JL,JK+1)-ZMFUN5).GT.ZDMFDE5(JL)) THEN
                    ZDMFDE5(JL) = PMFU5(JL,JK+1)-ZMFUN5
                  ENDIF
                  PLUDE5(JL,JK)=PLU5(JL,JK+1)*ZDMFDE5(JL)
                  PMFU5(JL,JK)=PMFU5(JL,JK+1)+ZDMFEN5(JL)-ZDMFDE5(JL)
                ENDIF
                IF(ZKINE5(JL,JK).GT.0..AND.PMFU5(JL,JK).GT.0.) THEN
                  KCTOP(JL)=JK
                  LLO1(JL)=.TRUE.
                ELSE
                  KLAB(JL,JK)=0
                  PMFU5(JL,JK)=0.
                  ZKINE5(JL,JK)=0.
                  ZDMFDE5(JL)=PMFU5(JL,JK+1)
                  PLUDE5(JL,JK)=PLU5(JL,JK+1)*ZDMFDE5(JL)
                ENDIF 
              ENDIF
            ENDIF
          ENDDO

!              CALCULATE PRECIPITATION RATE BY
!              ANALYTIC INTEGRATION OF EQUATION FOR L


          DO JL=KIDIA,KFDIA
            IF(LLO1(JL)) THEN
              IF(LDLAND(JL)) THEN
                ZDNOPRC5=ZDLAND5(JL)
              ELSE
                ZDNOPRC5=1.5E4
              ENDIF
              IF(ZPBASE5(JL)-PAPH5(JL,JK).GE.ZDNOPRC5) THEN
!jfm            ZWU5=MIN(10.,SQRT(2.*MAX(0.1,ZKINE5(JL,JK+1))))
                IF (ZKINE5(JL,JK+1).LT.0.1) THEN
                  Z6S5 = SQRT(2.*0.1)
                ELSE
                  Z6S5 = SQRT(2.*ZKINE5(JL,JK+1))
                ENDIF   
                IF (Z6S5.LT.10.) THEN
                  ZWU5 = Z6S5
                ELSE
                  ZWU5 = 10.
                ENDIF      
                ZPRCON5=ZPRCDGW/ZWU5

!           PARAMETERS FOR BERGERON-FINDEISEN PROCESS (T < -5C)

!jfm            ZDT5=MIN(RTBER-RTICE,MAX(RTBER-PTU5(JL,JK),0.))
                IF ((RTBER-PTU5(JL,JK)).GT.0.) THEN
                  Z7S5 = RTBER-PTU5(JL,JK)
                ELSE
                  Z7S5 = 0.
                ENDIF      
                IF ((RTBER-RTICE).LT.Z7S5) THEN
                  ZDT5 = RTBER-RTICE
                ELSE
                  ZDT5 = Z7S5 
                ENDIF    
                ZCBF5=1+CPRC2*SQRT(ZDT5)
                ZZCO5=ZPRCON5*ZCBF5
                ZLCRIT5=CLCRIT/ZCBF5

                ZDFI5=PGEOH5(JL,JK)-PGEOH5(JL,JK+1)
                ZC5=(PLU5(JL,JK)-ZLUOLD5(JL))
                ZD5=ZZCO5*(1.-EXP(-(PLU5(JL,JK)/ZLCRIT5)**2))*ZDFI5
                ZINT5=EXP(-ZD5)
                ZLNEW5=ZLUOLD5(JL)*ZINT5+ZC5/ZD5*(1.-ZINT5)
!jfm            ZLNEW5=MAX(0.,MIN(PLU5(JL,JK),ZLNEW5))
!jfm            ZLNEW5=MIN(CLDMAX,ZLNEW5)
!jfm            ZPRECIP5(JL)=MAX(0.,ZLUOLD5(JL)+ZC5-ZLNEW5)
                IF (PLU5(JL,JK).LT.ZLNEW5) THEN
                  Z8S5 = PLU5(JL,JK)
                ELSE
                  Z8S5 =  ZLNEW5
                ENDIF
                IF (Z8S5.LT.0.) THEN
                  ZLNEW5 = 0.
                ELSE
                  ZLNEW5 = Z8S5
                ENDIF           
                IF (ZLNEW5.GT.CLDMAX) THEN
                  ZLNEW5 = CLDMAX
                ENDIF  
                IF ((ZLUOLD5(JL)+ZC5-ZLNEW5).GT.0.) THEN
                  ZPRECIP5(JL) = ZLUOLD5(JL)+ZC5-ZLNEW5
                ELSE
                  ZPRECIP5(JL) = 0.
                ENDIF   
                PDMFUP5(JL,JK)=ZPRECIP5(JL)*PMFU5(JL,JK)
                ZLRAIN5(JL,JK)=ZLRAIN5(JL,JK)+ZPRECIP5(JL)
                PLU5(JL,JK)=ZLNEW5         
              ENDIF
            ENDIF
          ENDDO
          DO JL=KIDIA,KFDIA
            IF(LLO1(JL)) THEN
              IF(ZLRAIN5(JL,JK).GT.0.) THEN
                ZVW5=21.18*ZLRAIN5(JL,JK)**0.2
                ZVI5=CWIFRAC*ZVW5
                IF (LPHYLIN) THEN
                  ZALFAW5=0.5*(TANH(RLPAL1*(PTU5(JL,JK)-RLPTRC))+1.)
                ELSE
                  ZALFAW5=FOEALFA(PTU5(JL,JK))
                ENDIF   
                ZVV5=ZALFAW5*ZVW5+(1.-ZALFAW5)*ZVI5
                ZROLD5=ZLRAIN5(JL,JK)-ZPRECIP5(JL)
                ZC5=ZPRECIP5(JL)
!jfm            ZWU5=MIN(10.,SQRT(2.*MAX(0.1,ZKINE5(JL,JK))))
                IF (ZKINE5(JL,JK).LT.0.1) THEN
                  Z9S5 = SQRT(2.*0.1)
                ELSE
                  Z9S5 = SQRT(2.*ZKINE5(JL,JK))   
                ENDIF
                IF (Z9S5.GT.10.) THEN   
                  ZWU5 = 10.
                ELSE
                  ZWU5 = Z9S5  
                ENDIF   
                ZD5=ZVV5/ZWU5
                ZINT5=EXP(-ZD5)
                ZRNEW5=ZROLD5*ZINT5+ZC5/ZD5*(1.-ZINT5)
!jfm            ZRNEW5=MAX(0.,MIN(ZLRAIN5(JL,JK),ZRNEW5))
                IF (ZLRAIN5(JL,JK).LT.ZRNEW5) THEN
                  Z10S5 = ZLRAIN5(JL,JK)
                ELSE
                  Z10S5 = ZRNEW5
                ENDIF
                IF (Z10S5.GT.0.) THEN
                  ZRNEW5 = Z10S5
                ELSE
                  ZRNEW5 = 0.
                ENDIF            
                ZLRAIN5(JL,JK)=ZRNEW5
              ENDIF
            ENDIF
          ENDDO
          DO JL=KIDIA,KFDIA
            IF(LLFLAG(JL)) THEN
              PMFUL5(JL,JK)=PLU5(JL,JK)*PMFU5(JL,JK)
              PMFUS5(JL,JK)=(RCPD*PTU5(JL,JK)+PGEOH5(JL,JK))*PMFU5(JL,
     &         JK)
              PMFUQ5(JL,JK)=PQU5(JL,JK)*PMFU5(JL,JK)
            ENDIF
          ENDDO
          IF(LMFDUDV) THEN
            DO JL=KIDIA,KFDIA
              IF(LLFLAG(JL)) THEN
                IF(KTYPE(JL).EQ.1.OR.KTYPE(JL).EQ.3) THEN
                  IF(ZDMFEN5(JL).EQ.0.) THEN
                    ZZ5=3.
                  ELSE
                    ZZ5=2.
                  ENDIF
                ELSE
                  IF(ZDMFEN5(JL).EQ.0.) THEN
                    ZZ5=1.
                  ELSE
                    ZZ5=0.
                  ENDIF
                ENDIF
                ZDMFEU5=ZDMFEN5(JL)+ZZ5*ZDMFDE5(JL)
                ZDMFDU5=ZDMFDE5(JL)+ZZ5*ZDMFDE5(JL)
                ZMFUU5(JL)=ZMFUU5(JL)+
     &           ZDMFEU5*PUEN5(JL,JK)-ZDMFDU5*PUU5(JL,JK+1)
                ZMFUV5(JL)=ZMFUV5(JL)+
     &           ZDMFEU5*PVEN5(JL,JK)-ZDMFDU5*PVU5(JL,JK+1)
                IF(PMFU5(JL,JK).GT.0.001) THEN
                  PUU5(JL,JK)=ZMFUU5(JL)*(1./PMFU5(JL,JK))
                  PVU5(JL,JK)=ZMFUV5(JL)*(1./PMFU5(JL,JK))
                ENDIF
              ENDIF
            ENDDO
          ENDIF

        ENDIF
      ENDDO


!----------------------------------------------------------------------

!     5.           FINAL CALCULATIONS 
!                  ------------------


      DO JL=KIDIA,KFDIA
        IF(KCTOP(JL).EQ.KLEV-1) LDCUM(JL)=.FALSE.
        KCBOT(JL)=MAX(KCBOT(JL),KCTOP(JL))
      ENDDO


      RETURN
      END SUBROUTINE CUASCNTL
