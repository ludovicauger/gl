SUBROUTINE CUDLFSN &
    &(KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
     &KCBOT,    KCTOP,    LDLAND,   LDCUM,&
     &PTENH,    PQENH,    PUEN,     PVEN,&
     &PTEN,     PQSEN,    PGEO,&
     &PGEOH,    PAPH,     PTU,      PQU,      PLU,&
     &PUU,      PVU,      PMFUB,    PRFL,&
     &PTD,      PQD,      PUD,      PVD,&
     &PMFD,     PMFDS,    PMFDQ,    PDMFDP,&
     &KDTOP,    LDDRAF)

!          THIS ROUTINE CALCULATES LEVEL OF FREE SINKING FOR
!          CUMULUS DOWNDRAFTS AND SPECIFIES T,Q,U AND V VALUES

!          M.TIEDTKE         E.C.M.W.F.    12/86 MODIF. 12/89


!          PURPOSE.
!          --------
!          TO PRODUCE LFS-VALUES FOR CUMULUS DOWNDRAFTS
!          FOR MASSFLUX CUMULUS PARAMETERIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTR*.
!          INPUT ARE ENVIRONMENTAL VALUES OF T,Q,U,V,P,PHI
!          AND UPDRAFT VALUES T,Q,U AND V AND ALSO
!          CLOUD BASE MASSFLUX AND CU-PRECIPITATION RATE.
!          IT RETURNS T,Q,U AND V VALUES AND MASSFLUX AT LFS.

!          METHOD.

!          CHECK FOR NEGATIVE BUOYANCY OF AIR OF EQUAL PARTS OF
!          MOIST ENVIRONMENTAL AIR AND CLOUD AIR.

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KCBOT*        CLOUD BASE LEVEL
!    *KCTOP*        CLOUD TOP LEVEL

!    INPUT PARAMETERS (LOGICAL):

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)
!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS

!    INPUT PARAMETERS (REAL):

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS          K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS     KG/KG
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)      M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)      M/S
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQSEN*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)   KG/KG
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                  M2/S2
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS           PA
!    *PTU*          TEMPERATURE IN UPDRAFTS                        K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                   KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS             KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                        M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                        M/S
!    *PMFUB*        MASSFLUX IN UPDRAFTS AT CLOUD BASE           KG/(M2*S)

!    UPDATED PARAMETERS (REAL):

!    *PRFL*         PRECIPITATION RATE                           KG/(M2*S)

!    OUTPUT PARAMETERS (REAL):

!    *PTD*          TEMPERATURE IN DOWNDRAFTS                      K
!    *PQD*          SPEC. HUMIDITY IN DOWNDRAFTS                 KG/KG
!    *PUD*          U-VELOCITY IN DOWNDRAFTS                      M/S
!    *PVD*          V-VELOCITY IN DOWNDRAFTS                      M/S
!    *PMFD*         MASSFLUX IN DOWNDRAFTS                       KG/(M2*S)
!    *PMFDS*        FLUX OF DRY STATIC ENERGY IN DOWNDRAFTS       J/(M2*S)
!    *PMFDQ*        FLUX OF SPEC. HUMIDITY IN DOWNDRAFTS         KG/(M2*S)
!    *PDMFDP*       FLUX DIFFERENCE OF PRECIP. IN DOWNDRAFTS     KG/(M2*S)

!    OUTPUT PARAMETERS (INTEGER):

!    *KDTOP*        TOP LEVEL OF DOWNDRAFTS

!    OUTPUT PARAMETERS (LOGICAL):

!    *LDDRAF*       .TRUE. IF DOWNDRAFTS EXIST

!          EXTERNALS
!          ---------
!          *CUADJTQ* FOR CALCULATING WET BULB T AND Q AT LFS

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE
!             99-06-04 : Optimisation        D.SALMOND 

!----------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCST   , ONLY : RCPD     ,RETV     ,RLVTT    ,RLSTT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
            &R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
            &RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
            &RTWAT_RTICE_R      ,RTWAT_RTICECU_R
USE YOECUMF  , ONLY : RMFDEPS  ,LMFDD    ,LMFDUDV
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA




REAL_B ::     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),&
         &PUEN(KLON,KLEV),        PVEN(KLON,KLEV),&
         &PTEN(KLON,KLEV),        PQSEN(KLON,KLEV),&
         &PGEO(KLON,KLEV),&
         &PGEOH(KLON,KLEV+1),     PAPH(KLON,KLEV+1),&
         &PTU(KLON,KLEV),         PQU(KLON,KLEV),&
         &PUU(KLON,KLEV),         PVU(KLON,KLEV),&
         &PLU(KLON,KLEV),&
         &PMFUB(KLON),            PRFL(KLON)

REAL_B ::     PTD(KLON,KLEV),         PQD(KLON,KLEV),&
         &PUD(KLON,KLEV),         PVD(KLON,KLEV),&
         &PMFD(KLON,KLEV),        PMFDS(KLON,KLEV),&
         &PMFDQ(KLON,KLEV),       PDMFDP(KLON,KLEV)
INTEGER_M ::  KCBOT(KLON),            KCTOP(KLON),&
         &KDTOP(KLON),            IKHSMIN(KLON)
LOGICAL  LDLAND(KLON),           LDCUM(KLON),LDDRAF(KLON)

REAL_B ::     ZTENWB(KLON,KLEV),      ZQENWB(KLON,KLEV),&
         &ZCOND(KLON),            ZPH(KLON),&
         &ZHSMIN(KLON)
LOGICAL  LLO2(KLON)

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICALL, IK, IKE, IS, JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZBUO, ZFOEEWI, ZFOEEWL, ZHSK, ZMFTOP, ZOEALFA,&
          &ZOELHM, ZQTEST, ZTARG, ZTTEST


#include "fcttre.h"
!----------------------------------------------------------------------

!     1.           SET DEFAULT VALUES FOR DOWNDRAFTS
!                  ---------------------------------


DO JL=KIDIA,KFDIA
  LDDRAF(JL)=.FALSE.
  KDTOP(JL)=KLEV+1
  IKHSMIN(JL)=KLEV+1
  ZHSMIN(JL)=1.E8_JPRB
ENDDO

!orig IF(.NOT.LMFDD) GO TO 300
IF(LMFDD) THEN


!----------------------------------------------------------------------

!     2.           DETERMINE LEVEL OF FREE SINKING:
!                  DOWNDRAFTS SHALL START AT MODEL LEVEL OF MINIMUM
!                  OF SATURATION MOIST STATIC ENERGY OR BELOW
!                  RESPECTIVELY

!                  FOR EVERY POINT AND PROCEED AS FOLLOWS:

!                    (1) DETERMINE LEVEL OF MINIMUM OF HS
!                    (2) DETERMINE WET BULB ENVIRONMENTAL T AND Q
!                    (3) DO MIXING WITH CUMULUS CLOUD AIR
!                    (4) CHECK FOR NEGATIVE BUOYANCY
!                    (5) IF BUOYANCY>0 REPEAT (2) TO (4) FOR NEXT
!                        LEVEL BELOW

!                  THE ASSUMPTION IS THAT AIR OF DOWNDRAFTS IS MIXTURE
!                  OF 50% CLOUD AIR + 50% ENVIRONMENTAL AIR AT WET BULB
!                  TEMPERATURE (I.E. WHICH BECAME SATURATED DUE TO
!                  EVAPORATION OF RAIN AND CLOUD WATER)
!                  ----------------------------------------------------


  DO JK=3,KLEV-2

   IF (LPHYLIN) THEN

    DO JL=KIDIA,KFDIA
        ZTARG=PTEN(JL,JK)
        ZOEALFA=_HALF_*(TANH(RLPAL1*(ZTARG-RLPTRC))+_ONE_)
        ZFOEEWL=R2ES*EXP(R3LES*(ZTARG-RTT)/(ZTARG-R4LES))
        ZFOEEWI=R2ES*EXP(R3IES*(ZTARG-RTT)/(ZTARG-R4IES))
        ZOELHM =ZOEALFA*ZFOEEWL+(_ONE_-ZOEALFA)*ZFOEEWI
        ZHSK=RCPD*PTEN(JL,JK)+PGEO(JL,JK)+ZOELHM             *PQSEN(JL,JK)
      IF(ZHSK < ZHSMIN(JL)) THEN
        ZHSMIN(JL)=ZHSK
        IKHSMIN(JL)=JK
      ENDIF
    ENDDO

   ELSE

    DO JL=KIDIA,KFDIA
        ZHSK=RCPD*PTEN(JL,JK)+PGEO(JL,JK)+FOELHMCU(PTEN(JL,JK))*PQSEN(JL,JK)
      IF(ZHSK < ZHSMIN(JL)) THEN
        ZHSMIN(JL)=ZHSK
        IKHSMIN(JL)=JK
      ENDIF
    ENDDO

   ENDIF


  ENDDO
  IKE=KLEV-3
  DO JK=3,IKE


!     2.1          CALCULATE WET-BULB TEMPERATURE AND MOISTURE
!                  FOR ENVIRONMENTAL AIR IN *CUADJTQ*
!                  -------------------------------------------

    IS=0
    DO JL=KIDIA,KFDIA
      ZTENWB(JL,JK)=PTENH(JL,JK)
      ZQENWB(JL,JK)=PQENH(JL,JK)
      ZPH(JL)=PAPH(JL,JK)
      LLO2(JL)=LDCUM(JL).AND.PRFL(JL) > _ZERO_.AND..NOT.LDDRAF(JL).AND.&
       &(JK < KCBOT(JL).AND.JK > KCTOP(JL)).AND.&
       &JK >= IKHSMIN(JL)
      IF(LLO2(JL))THEN
        IS=IS+1
      ENDIF
    ENDDO
!orig   IF(IS.EQ.0) GO TO 290
    IF(IS == 0) CYCLE

    IK=JK
    ICALL=2
    CALL CUADJTQ &
     &( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
     &, IK &
     &, ZPH,      ZTENWB,   ZQENWB,   LLO2,     ICALL)


!     2.2          DO MIXING OF CUMULUS AND ENVIRONMENTAL AIR
!                  AND CHECK FOR NEGATIVE BUOYANCY.
!                  THEN SET VALUES FOR DOWNDRAFT AT LFS.
!                  ----------------------------------------

!DIR$ IVDEP
!OCL NOVREC
    DO JL=KIDIA,KFDIA
      IF(LLO2(JL)) THEN
        ZTTEST=_HALF_*(PTU(JL,JK)+ZTENWB(JL,JK))
        ZQTEST=_HALF_*(PQU(JL,JK)+ZQENWB(JL,JK))
        ZBUO=ZTTEST*(_ONE_+RETV  *ZQTEST)-&
         &PTENH(JL,JK)*(_ONE_+RETV  *PQENH(JL,JK))
        ZCOND(JL)=PQENH(JL,JK)-ZQENWB(JL,JK)
        ZMFTOP=-RMFDEPS*PMFUB(JL)
        IF(ZBUO < _ZERO_.AND.PRFL(JL) > 10._JPRB*ZMFTOP*ZCOND(JL)) THEN
          KDTOP(JL)=JK
          LDDRAF(JL)=.TRUE.
          PTD(JL,JK)=ZTTEST
          PQD(JL,JK)=ZQTEST
          PMFD(JL,JK)=ZMFTOP
          PMFDS(JL,JK)=PMFD(JL,JK)*(RCPD*PTD(JL,JK)+PGEOH(JL,JK))
          PMFDQ(JL,JK)=PMFD(JL,JK)*PQD(JL,JK)
          PDMFDP(JL,JK-1)=-_HALF_*PMFD(JL,JK)*ZCOND(JL)
          PRFL(JL)=PRFL(JL)+PDMFDP(JL,JK-1)
        ENDIF
      ENDIF
    ENDDO
    IF(LMFDUDV) THEN
      DO JL=KIDIA,KFDIA
        IF(PMFD(JL,JK) < _ZERO_) THEN
          PUD(JL,JK)=_HALF_*(PUU(JL,JK)+PUEN(JL,JK-1))
          PVD(JL,JK)=_HALF_*(PVU(JL,JK)+PVEN(JL,JK-1))
        ENDIF
      ENDDO
    ENDIF

! 290   continue
  ENDDO

!300  CONTINUE
ENDIF

RETURN
END SUBROUTINE CUDLFSN
