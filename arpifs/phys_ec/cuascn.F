!OPTIONS XOPT(HSFUN)
      SUBROUTINE CUASCN
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , PTSPHY
     &   , PTENH,    PQENH,    PUEN,     PVEN
     &   , PTEN,     PQEN,     PQSEN
     &   , PGEO,     PGEOH,    PAP,      PAPH
     &   , PTENQ,    PVERVEL,  KLWMIN
     &   , LDLAND,   LDCUM,    KTYPE,    KLAB
     &   , PTU,      PQU,      PLU,      PUU,      PVU
     &   , PMFU,     PMFUB,    PENTR,    PLGLAC
     &   , PMFUS,    PMFUQ,    PMFUL,    PLUDE,    PDMFUP
     &   , PDMFEN
     &   , KCBOT,    KCTOP,    KCTOP0 )

!          THIS ROUTINE DOES THE CALCULATIONS FOR CLOUD ASCENTS
!          FOR CUMULUS PARAMETERIZATION

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!          PURPOSE.
!          --------
!          TO PRODUCE CLOUD ASCENTS FOR CU-PARAMETRIZATION
!          (VERTICAL PROFILES OF T,Q,L,U AND V AND CORRESPONDING
!           FLUXES AS WELL AS PRECIPITATION RATES)

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUMASTR*.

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

!    *PTU*          TEMPERATURE IN UPDRAFTS                        K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                   KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS             KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                        M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                        M/S

!    OUTPUT PARAMETERS (INTEGER):

!    *KCTOP*        CLOUD TOP LEVEL
!    *KCTOP0*       FIRST GUESS OF CLOUD TOP LEVEL 

!    OUTPUT PARAMETERS (REAL):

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
!          *CUADJTQ* ADJUST T AND Q DUE TO CONDENSATION IN ASCENT
!          *CUENTR*  CALCULATE ENTRAINMENT/DETRAINMENT RATES
!          *CUBASMC* CALCULATE CLOUD BASE VALUES FOR MIDLEVEL CONVECTION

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
     &            RTBERCU  ,RTICE    ,RTICECU
      USE YOECUMF  , ONLY : RMFCMIN  ,RPRCON   ,LMFDUDV
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1

      IMPLICIT LOGICAL (L)


      REAL     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),
     &         PUEN(KLON,KLEV),        PVEN(KLON,KLEV),
     &         PTEN(KLON,KLEV),        PQEN(KLON,KLEV),
     &         PGEO(KLON,KLEV),        PGEOH(KLON,KLEV+1),
     &         PAP(KLON,KLEV),         PAPH(KLON,KLEV+1),
     &         PQSEN(KLON,KLEV),       PTENQ(KLON,KLEV),
     &         PVERVEL(KLON,KLEV)

      REAL     PTU(KLON,KLEV),         PQU(KLON,KLEV),
     &         PUU(KLON,KLEV),         PVU(KLON,KLEV),
     &         PMFU(KLON,KLEV),        PLGLAC(KLON,KLEV),
     &         PMFUB(KLON),            PENTR(KLON),
     &         PMFUS(KLON,KLEV),       PMFUQ(KLON,KLEV),
     &         PLU(KLON,KLEV),         PLUDE(KLON,KLEV),
     &         PMFUL(KLON,KLEV),       PDMFUP(KLON,KLEV)

      REAL     PDMFEN(KLON,KLEV)

      INTEGER  KLWMIN(KLON),           KTYPE(KLON),
     &         KLAB(KLON,KLEV),        KCBOT(KLON),
     &         KCTOP(KLON),            KCTOP0(KLON)
      LOGICAL  LDLAND(KLON),           LDCUM(KLON)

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
        ZMFUU(JL)=0.
        ZMFUV(JL)=0.
        IF(.NOT.LDCUM(JL)) KTYPE(JL)=0
      ENDDO
      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          PLU(JL,JK)=0.
          PMFU(JL,JK)=0.
          PMFUS(JL,JK)=0.
          PMFUQ(JL,JK)=0.
          PMFUL(JL,JK)=0.
          PLUDE(JL,JK)=0.
          PLGLAC(JL,JK)=0.
          PDMFUP(JL,JK)=0.
          ZLRAIN(JL,JK)=0.
          ZKINE(JL,JK)=0.
          ZBUO(JL,JK)=0.
          IF(.NOT.LDCUM(JL).OR.KTYPE(JL).EQ.3) KLAB(JL,JK)=0
          IF(.NOT.LDCUM(JL).AND.PAPH(JL,JK).LT.4.E4) KCTOP0(JL)=JK
          PDMFEN(JL,JK)=0.
        ENDDO
      ENDDO
!DIR$ IVDEP
!OCL NOVREC
      DO JL=KIDIA,KFDIA
        IF(LDLAND(JL)) THEN
          ZDLAND(JL)=3.0E4
          ZDPHI=PGEOH(JL,KCTOP0(JL))-PGEOH(JL,KCBOT(JL))
          IF(PTU(JL,KCTOP0(JL)).GE.ZTGLACE) ZDLAND(JL)=ZDPHI
          ZDLAND(JL)=MAX(3.0E4,ZDLAND(JL))
          ZDLAND(JL)=MIN(5.0E4,ZDLAND(JL))
        ENDIF
      ENDDO


!----------------------------------------------------------------------

!     3.0          INITIALIZE VALUES AT LIFTING LEVEL
!                  ----------------------------------

      DO JL=KIDIA,KFDIA
        KCTOP(JL)=KLEV-1
        IF(.NOT.LDCUM(JL)) THEN
          KCBOT(JL)=KLEV-1
          PMFUB(JL)=0.
          PQU(JL,KLEV)=0.
        ENDIF
        PMFU(JL,KLEV)=PMFUB(JL)
        PMFUS(JL,KLEV)=PMFUB(JL)*(RCPD*PTU(JL,KLEV)+PGEOH(JL,KLEV))
        PMFUQ(JL,KLEV)=PMFUB(JL)*PQU(JL,KLEV)
        IF(LMFDUDV) THEN
          ZMFUU(JL)=PMFUB(JL)*PUU(JL,KLEV)
          ZMFUV(JL)=PMFUB(JL)*PVU(JL,KLEV)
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
!                  IN *CUBASMC* IN CASE THERE IS NOT ALREADY CONVECTION
!                  ----------------------------------------------------

        IK=JK
        CALL CUBASMCN
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , IK
     &   , PTEN,     PQEN,     PQSEN,    PUEN,     PVEN
     &   , PVERVEL,  PGEO,     PGEOH,    LDCUM,    KTYPE,    KLAB
     &   , KCBOT,    PMFU,     PMFUB,    PENTR,    ZLRAIN
     &   , PTU,      PQU,      PLU,      PUU,      PVU
     &   , PMFUS,    PMFUQ,    PMFUL,    PDMFUP,   ZMFUU,    ZMFUV)

        IS=0
        DO JL=KIDIA,KFDIA
          ZPRECIP(JL)=0.
          LLO1(JL)=.FALSE.
          IS=IS+KLAB(JL,JK+1)
          IF(KLAB(JL,JK+1).EQ.0) KLAB(JL,JK)=0
          IF(KLAB(JL,JK+1).GT.0) THEN
            LLFLAG(JL)=.TRUE.
          ELSE
            LLFLAG(JL)=.FALSE.
          ENDIF
          ZPH(JL)=PAPH(JL,JK)
          IF(KTYPE(JL).EQ.3.AND.JK.EQ.KCBOT(JL)) THEN
            ZMFMAX=(PAPH(JL,JK)-PAPH(JL,JK-1))*ZCONS2
            IF(PMFUB(JL).GT.ZMFMAX) THEN
              ZFAC=ZMFMAX/PMFUB(JL)
              PMFU(JL,JK+1)=PMFU(JL,JK+1)*ZFAC
              PMFUS(JL,JK+1)=PMFUS(JL,JK+1)*ZFAC
              PMFUQ(JL,JK+1)=PMFUQ(JL,JK+1)*ZFAC
              ZMFUU(JL)=ZMFUU(JL)*ZFAC
              ZMFUV(JL)=ZMFUV(JL)*ZFAC
              PMFUB(JL)=ZMFMAX
            ENDIF
          ENDIF
        ENDDO

        IF(IS.GT.0) LLO3=.TRUE.


!*                  SPECIFY ENTRAINMENT RATES IN *CUENTR*
!                   -------------------------------------

        IK=JK
        CALL CUENTR
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , IK,       KLWMIN,   KTYPE,    KCBOT,    KCTOP0
     &   , LDCUM,    LLO3
     &   , PTENH,    PQENH,    PTENQ,    PAPH,     PAP
     &   , PMFU,     PENTR
     &   , ZPBASE,   ZDMFEN,   ZDMFDE )



!                  DO ADIABATIC ASCENT FOR ENTRAINING/DETRAINING PLUME
!                  ---------------------------------------------------

        IF(LLO3) THEN

          DO JL=KIDIA,KFDIA
            IF(LLFLAG(JL)) THEN
              IF(JK.LT.KCBOT(JL)) THEN
                ZMFTEST=PMFU(JL,JK+1)+ZDMFEN(JL)-ZDMFDE(JL)
                ZMFMAX=MIN(ZMFTEST,(PAPH(JL,JK)-PAPH(JL,JK-1))*ZCONS2)
                ZDMFEN(JL)=MAX(ZDMFEN(JL)-MAX(ZMFTEST-ZMFMAX,0.),0.)
              ENDIF
              ZDMFDE(JL)=MIN(ZDMFDE(JL),0.75*PMFU(JL,JK+1))

              PDMFEN(JL,JK) = ZDMFEN(JL)-ZDMFDE(JL)

              PMFU(JL,JK)=PMFU(JL,JK+1)+ZDMFEN(JL)-ZDMFDE(JL)
              ZQEEN=PQENH(JL,JK+1)*ZDMFEN(JL)
              ZSEEN=(RCPD*PTENH(JL,JK+1)+PGEOH(JL,JK+1))*ZDMFEN(JL)
              ZSCDE=(RCPD*PTU(JL,JK+1)+PGEOH(JL,JK+1))*ZDMFDE(JL)
              ZQUDE=PQU(JL,JK+1)*ZDMFDE(JL)
              PLUDE(JL,JK)=PLU(JL,JK+1)*ZDMFDE(JL)
              ZMFUSK=PMFUS(JL,JK+1)+ZSEEN-ZSCDE
              ZMFUQK=PMFUQ(JL,JK+1)+ZQEEN-ZQUDE
              ZMFULK=PMFUL(JL,JK+1)    -PLUDE(JL,JK)
              PLU(JL,JK)=ZMFULK*(1./MAX(RMFCMIN,PMFU(JL,JK)))
              PQU(JL,JK)=ZMFUQK*(1./MAX(RMFCMIN,PMFU(JL,JK)))
              PTU(JL,JK)=(ZMFUSK*(1./MAX(RMFCMIN,PMFU(JL,JK)))-
     &         PGEOH(JL,JK))/RCPD
              PTU(JL,JK)=MAX(100.,PTU(JL,JK))
              PTU(JL,JK)=MIN(400.,PTU(JL,JK))
              ZQOLD(JL)=PQU(JL,JK)
              ZLRAIN(JL,JK)=ZLRAIN(JL,JK+1)*(PMFU(JL,JK+1)-ZDMFDE(JL))*
     &         (1./MAX(RMFCMIN,PMFU(JL,JK)))
              ZLUOLD(JL)=PLU(JL,JK)
            ELSE
              ZQOLD(JL)=0.0
            ENDIF
          ENDDO


!                  DO CORRECTIONS FOR MOIST ASCENT
!                  BY ADJUSTING T,Q AND L IN *CUADJTQ*
!                  -----------------------------------

          IK=JK
          ICALL=1
          CALL CUADJTQ
     &     ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &     , IK
     &     , ZPH,      PTU,      PQU,      LLFLAG,  ICALL )

!DIR$ IVDEP
!OCL NOVREC
          DO JL=KIDIA,KFDIA
            IF(LLFLAG(JL).AND.PQU(JL,JK).NE.ZQOLD(JL)) THEN
              IF (LPHYLIN) THEN
                ZOEALFA   = 0.5*(TANH(RLPAL1*(PTU(JL,JK  )-RLPTRC))+1.)
                ZOEALFAP  = 0.5*(TANH(RLPAL1*(PTU(JL,JK+1)-RLPTRC))+1.)
                PLGLAC(JL,JK)=PLU(JL,JK)*((1.-ZOEALFA)-(1.-ZOEALFAP))
              ELSE
                PLGLAC(JL,JK)=PLU(JL,JK)*((1.-FOEALFCU(PTU(JL,JK)))-
     &           (1.-FOEALFCU(PTU(JL,JK+1))))
              ENDIF   
              PTU(JL,JK)=PTU(JL,JK)+RALFDCP*PLGLAC(JL,JK)
            ENDIF
          ENDDO
          DO JL=KIDIA,KFDIA
            IF(LLFLAG(JL).AND.PQU(JL,JK).NE.ZQOLD(JL)) THEN
              KLAB(JL,JK)=2
              PLU(JL,JK)=PLU(JL,JK)+ZQOLD(JL)-PQU(JL,JK)
              ZBC=PTU(JL,JK)*(1.+RETV*PQU(JL,JK)-PLU(JL,JK+1)-
     &         ZLRAIN(JL,JK+1))
              ZBE=PTENH(JL,JK)*(1.+RETV*PQENH(JL,JK))
              ZBUO(JL,JK)=ZBC-ZBE
              IF(KLAB(JL,JK+1).EQ.1) THEN
                IF(ZBUO(JL,JK).GT.-0.5) THEN
                  ZKINE(JL,JK)=0.5
                  KCTOP(JL)=JK
                  LDCUM(JL)=.TRUE.
                ELSE
                  KLAB(JL,JK)=0
                  PMFU(JL,JK)=0.
                  PLUDE(JL,JK)=0.
                  PLU(JL,JK)=0.
                ENDIF
              ELSE
                IF(ZBUO(JL,JK).LT.0..AND.KLAB(JL,JK+1).EQ.2) THEN
                  PTENH(JL,JK)=0.5*(PTEN(JL,JK)+PTEN(JL,JK-1))
                  PQENH(JL,JK)=0.5*(PQEN(JL,JK)+PQEN(JL,JK-1))
                  ZBUO(JL,JK)=ZBC-PTENH(JL,JK)*(1.+RETV*PQENH(JL,JK))
                ENDIF
                ZBUOC=(ZBUO(JL,JK)/(PTENH(JL,JK)*(1.+RETV*PQENH(JL,JK)))
     &           +ZBUO(JL,JK+1)/(PTENH(JL,JK+1)*(1.+RETV*
     &           PQENH(JL,JK+1))))*0.5
                ZDKBUO=(PGEOH(JL,JK)-PGEOH(JL,JK+1))*ZFACBUO*ZBUOC
                ZDKEN=MIN(1.,(1 + RG*CWDRAG)* 
     &           ZDMFEN(JL)/MAX(RMFCMIN,PMFU(JL,JK+1)))
                ZKINE(JL,JK)=(ZKINE(JL,JK+1)*(1-ZDKEN)+ZDKBUO)/(1+ZDKEN)
                IF(ZBUO(JL,JK).LT.0..AND.KLAB(JL,JK+1).EQ.2) THEN
                  ZKEDKE=ZKINE(JL,JK)/MAX(1.E-10,ZKINE(JL,JK+1))
                  ZKEDKE=MAX(0.,MIN(1.,ZKEDKE))
                  ZMFUN=SQRT(ZKEDKE)*PMFU(JL,JK+1)
                  ZDMFDE(JL)=MAX(ZDMFDE(JL),PMFU(JL,JK+1)-ZMFUN)
                  PLUDE(JL,JK)=PLU(JL,JK+1)*ZDMFDE(JL)
                  PMFU(JL,JK)=PMFU(JL,JK+1)+ZDMFEN(JL)-ZDMFDE(JL)
                ENDIF
                IF(ZKINE(JL,JK).GT.0..AND.PMFU(JL,JK).GT.0.) THEN
                  KCTOP(JL)=JK
                  LLO1(JL)=.TRUE.
                ELSE
                  KLAB(JL,JK)=0
                  PMFU(JL,JK)=0.
                  ZKINE(JL,JK)=0.
                  ZDMFDE(JL)=PMFU(JL,JK+1)
                  PLUDE(JL,JK)=PLU(JL,JK+1)*ZDMFDE(JL)
                ENDIF 
              ENDIF
            ENDIF
          ENDDO

!              CALCULATE PRECIPITATION RATE BY
!              ANALYTIC INTEGRATION OF EQUATION FOR L


          DO JL=KIDIA,KFDIA
            IF(LLO1(JL)) THEN
              IF(LDLAND(JL)) THEN
                ZDNOPRC=ZDLAND(JL)
              ELSE
                ZDNOPRC=1.5E4
              ENDIF
              IF(ZPBASE(JL)-PAPH(JL,JK).GE.ZDNOPRC) THEN
                ZWU=MIN(10.,SQRT(2.*MAX(0.1,ZKINE(JL,JK+1))))
                ZPRCON=ZPRCDGW/ZWU

!           PARAMETERS FOR BERGERON-FINDEISEN PROCESS (T < -5C)

                ZDT=MIN(RTBERCU-RTICECU,MAX(RTBER-PTU(JL,JK),0.))
                ZCBF=1+CPRC2*SQRT(ZDT)
                ZZCO=ZPRCON*ZCBF
                ZLCRIT=CLCRIT/ZCBF

                ZDFI=PGEOH(JL,JK)-PGEOH(JL,JK+1)
                ZC=(PLU(JL,JK)-ZLUOLD(JL))
                ZD=ZZCO*(1.-EXP(-(PLU(JL,JK)/ZLCRIT)**2))*ZDFI
                ZINT=EXP(-ZD)
                ZLNEW=ZLUOLD(JL)*ZINT+ZC/ZD*(1.-ZINT)
                ZLNEW=MAX(0.,MIN(PLU(JL,JK),ZLNEW))
                ZLNEW=MIN(CLDMAX,ZLNEW)
                ZPRECIP(JL)=MAX(0.,ZLUOLD(JL)+ZC-ZLNEW)
                PDMFUP(JL,JK)=ZPRECIP(JL)*PMFU(JL,JK)
                ZLRAIN(JL,JK)=ZLRAIN(JL,JK)+ZPRECIP(JL)
                PLU(JL,JK)=ZLNEW         
              ENDIF
            ENDIF
          ENDDO
          DO JL=KIDIA,KFDIA
            IF(LLO1(JL)) THEN
              IF(ZLRAIN(JL,JK).GT.0.) THEN
                ZVW=21.18*ZLRAIN(JL,JK)**0.2
                ZVI=CWIFRAC*ZVW
                IF (LPHYLIN) THEN
                  ZALFAW=0.5*(TANH(RLPAL1*(PTU(JL,JK)-RLPTRC))+1.)
                ELSE
                  ZALFAW=FOEALFCU(PTU(JL,JK))
                ENDIF   
                ZVV=ZALFAW*ZVW+(1.-ZALFAW)*ZVI
                ZROLD=ZLRAIN(JL,JK)-ZPRECIP(JL)
                ZC=ZPRECIP(JL)
                ZWU=MIN(10.,SQRT(2.*MAX(0.1,ZKINE(JL,JK))))
                ZD=ZVV/ZWU
                ZINT=EXP(-ZD)
                ZRNEW=ZROLD*ZINT+ZC/ZD*(1.-ZINT)
                ZRNEW=MAX(0.,MIN(ZLRAIN(JL,JK),ZRNEW))
                ZLRAIN(JL,JK)=ZRNEW
              ENDIF
            ENDIF
          ENDDO
          DO JL=KIDIA,KFDIA
            IF(LLFLAG(JL)) THEN
              PMFUL(JL,JK)=PLU(JL,JK)*PMFU(JL,JK)
              PMFUS(JL,JK)=(RCPD*PTU(JL,JK)+PGEOH(JL,JK))*PMFU(JL,JK)
              PMFUQ(JL,JK)=PQU(JL,JK)*PMFU(JL,JK)
            ENDIF
          ENDDO
          IF(LMFDUDV) THEN
            DO JL=KIDIA,KFDIA
              IF(LLFLAG(JL)) THEN
                IF(KTYPE(JL).EQ.1.OR.KTYPE(JL).EQ.3) THEN
                  IF(ZDMFEN(JL).EQ.0.) THEN
                    ZZ=3.
                  ELSE
                    ZZ=2.
                  ENDIF
                ELSE
                  IF(ZDMFEN(JL).EQ.0.) THEN
                    ZZ=1.
                  ELSE
                    ZZ=0.
                  ENDIF
                ENDIF
                ZDMFEU=ZDMFEN(JL)+ZZ*ZDMFDE(JL)
                ZDMFDU=ZDMFDE(JL)+ZZ*ZDMFDE(JL)
                ZMFUU(JL)=ZMFUU(JL)+
     &           ZDMFEU*PUEN(JL,JK)-ZDMFDU*PUU(JL,JK+1)
                ZMFUV(JL)=ZMFUV(JL)+
     &           ZDMFEU*PVEN(JL,JK)-ZDMFDU*PVU(JL,JK+1)
                IF(PMFU(JL,JK).GT.0.001) THEN
                  PUU(JL,JK)=ZMFUU(JL)*(1./PMFU(JL,JK))
                  PVU(JL,JK)=ZMFUV(JL)*(1./PMFU(JL,JK))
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
      END SUBROUTINE CUASCN
