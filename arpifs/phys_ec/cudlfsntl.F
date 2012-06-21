      SUBROUTINE CUDLFSNTL
     &    (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,
     &     KCBOT,    KCTOP,    LDLAND,   LDCUM,
     &     PTENH5,   PQENH5,   PUEN5,    PVEN5,
     &     PTEN5,    PQSEN5,   PGEO5,
     &     PGEOH5,   PAPH5,    PTU5,     PQU5,     PLU5,
     &     PUU5,     PVU5,     PMFUB5,   PRFL5,
     &     PTD5,     PQD5,     PUD5,     PVD5,
     &     PMFD5,    PMFDS5,   PMFDQ5,   PDMFDP5,
     &     KDTOP,    LDDRAF,
     &     PTENH,    PQENH,    PUEN,     PVEN,
     &     PTEN,     PQSEN,    PGEO,
     &     PGEOH,    PAPH,     PTU,      PQU,      PLU,
     &     PUU,      PVU,      PMFUB,    PRFL,
     &     PTD,      PQD,      PUD,      PVD,
     &     PMFD,     PMFDS,    PMFDQ,    PDMFDP         )

!          THIS ROUTINE CALCULATES LEVEL OF FREE SINKING FOR
!          CUMULUS DOWNDRAFTS AND SPECIFIES T,Q,U AND V VALUES
!          (Tangent linear)

!          J.F. MAHFOUF      E.C.M.W.F.    05/12/96

!          Adapted from

!          M.TIEDTKE         E.C.M.W.F.    12/86 MODIF. 12/89

!          PURPOSE.
!          --------
!          TO PRODUCE LFS-VALUES FOR CUMULUS DOWNDRAFTS
!          FOR MASSFLUX CUMULUS PARAMETERIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTRNTL*.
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

!    *PTENH5*       ENV. TEMPERATURE (T+1) ON HALF LEVELS       (Trajectory)
!    *PQENH5*       ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS    (Trajectory)
!    *PUEN5*        PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)    (Trajectory)
!    *PVEN5*        PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)    (Trajectory)
!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)   (Trajectory)
!    *PQSEN5*       ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1) (Trajectory)
!    *PGEO5*        GEOPOTENTIAL                                (Trajectory)
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                 (Trajectory)
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS         (Trajectory)
!    *PTU5*         TEMPERATURE IN UPDRAFTS                     (Trajectory)
!    *PQU5*         SPEC. HUMIDITY IN UPDRAFTS                  (Trajectory)
!    *PLU5*         LIQUID WATER CONTENT IN UPDRAFTS            (Trajectory)
!    *PUU5*         U-VELOCITY IN UPDRAFTS                      (Trajectory)
!    *PVU5*         V-VELOCITY IN UPDRAFTS                      (Trajectory)
!    *PMFUB5*       MASSFLUX IN UPDRAFTS AT CLOUD BASE          (Trajectory)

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

!    *PRFL5*        PRECIPITATION RATE                          (Trajectory)
!    *PRFL*         PRECIPITATION RATE                           KG/(M2*S)

!    OUTPUT PARAMETERS (REAL):

!    *PTD5*         TEMPERATURE IN DOWNDRAFTS                  (Trajectory) 
!    *PQD5*         SPEC. HUMIDITY IN DOWNDRAFTS               (Trajectory) 
!    *PUD5*         U-VELOCITY IN DOWNDRAFTS                   (Trajectory) 
!    *PVD5*         V-VELOCITY IN DOWNDRAFTS                   (Trajectory) 
!    *PMFD5*        MASSFLUX IN DOWNDRAFTS                     (Trajectory) 
!    *PMFDS5*       FLUX OF DRY STATIC ENERGY IN DOWNDRAFTS    (Trajectory) 
!    *PMFDQ5*       FLUX OF SPEC. HUMIDITY IN DOWNDRAFTS       (Trajectory) 
!    *PDMFDP5*      FLUX DIFFERENCE OF PRECIP. IN DOWNDRAFTS   (Trajectory) 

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
!          *CUADJTQTL* FOR CALCULATING WET BULB T AND Q AT LFS

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RCPD     ,RETV     ,RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOECUMF  , ONLY : RMFDEPS  ,LMFDD    ,LMFDUDV
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1

      IMPLICIT LOGICAL (L)


      REAL     PTENH5(KLON,KLEV),      PQENH5(KLON,KLEV),
     &         PUEN5(KLON,KLEV),       PVEN5(KLON,KLEV),
     &         PTEN5(KLON,KLEV),       PQSEN5(KLON,KLEV),
     &         PGEO5(KLON,KLEV),
     &         PGEOH5(KLON,KLEV+1),    PAPH5(KLON,KLEV+1),
     &         PTU5(KLON,KLEV),        PQU5(KLON,KLEV),
     &         PUU5(KLON,KLEV),        PVU5(KLON,KLEV),
     &         PLU5(KLON,KLEV),
     &         PMFUB5(KLON),           PRFL5(KLON)

      REAL     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),
     &         PUEN(KLON,KLEV),        PVEN(KLON,KLEV),
     &         PTEN(KLON,KLEV),        PQSEN(KLON,KLEV),
     &         PGEO(KLON,KLEV),
     &         PGEOH(KLON,KLEV+1),     PAPH(KLON,KLEV+1),
     &         PTU(KLON,KLEV),         PQU(KLON,KLEV),
     &         PUU(KLON,KLEV),         PVU(KLON,KLEV),
     &         PLU(KLON,KLEV),
     &         PMFUB(KLON),            PRFL(KLON)

      REAL     PTD5(KLON,KLEV),        PQD5(KLON,KLEV),
     &         PUD5(KLON,KLEV),        PVD5(KLON,KLEV),
     &         PMFD5(KLON,KLEV),       PMFDS5(KLON,KLEV),
     &         PMFDQ5(KLON,KLEV),      PDMFDP5(KLON,KLEV)

      REAL     PTD(KLON,KLEV),         PQD(KLON,KLEV),
     &         PUD(KLON,KLEV),         PVD(KLON,KLEV),
     &         PMFD(KLON,KLEV),        PMFDS(KLON,KLEV),
     &         PMFDQ(KLON,KLEV),       PDMFDP(KLON,KLEV)

      INTEGER  KCBOT(KLON),            KCTOP(KLON),
     &         KDTOP(KLON),            IKHSMIN(KLON)
      LOGICAL  LDLAND(KLON),           LDCUM(KLON),
     &         LDDRAF(KLON)

      REAL     ZTENWB5(KLON,KLEV),     ZQENWB5(KLON,KLEV),
     &         ZCOND5(KLON),           ZPH5(KLON),
     &         ZHSMIN5(KLON)

      REAL     ZTENWB(KLON,KLEV),      ZQENWB(KLON,KLEV),
     &         ZCOND(KLON),            ZPH(KLON),
     &         ZHSMIN(KLON)
      LOGICAL  LLO2(KLON)

#include "fcttre.h"
!----------------------------------------------------------------------

!     1.           SET DEFAULT VALUES FOR DOWNDRAFTS
!                  ---------------------------------


      DO JL=KIDIA,KFDIA
        LDDRAF(JL)=.FALSE.
        KDTOP(JL)=KLEV+1
        IKHSMIN(JL)=KLEV+1
        ZHSMIN5(JL)=1.E8
      ENDDO

      IF(.NOT.LMFDD) GO TO 300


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
        DO JL=KIDIA,KFDIA
          IF (LPHYLIN) THEN
            ZTARG5=PTEN5(JL,JK)
            ZOEALFA5=0.5*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.)
            ZFOEEWL5=R2ES*EXP(R3LES*(ZTARG5-RTT)/(ZTARG5-R4LES))
            ZFOEEWI5=R2ES*EXP(R3IES*(ZTARG5-RTT)/(ZTARG5-R4IES)) 
            ZOELHM5 =ZOEALFA5*ZFOEEWL5+(1.-ZOEALFA5)*ZFOEEWI5 
            ZHSK5=RCPD*PTEN5(JL,JK)+PGEO5(JL,JK)+
     &       ZOELHM5           *PQSEN5(JL,JK)
          ELSE
            ZHSK5=RCPD*PTEN5(JL,JK)+PGEO5(JL,JK)+
     &       FOELHM(PTEN5(JL,JK))*PQSEN5(JL,JK)
          ENDIF
          IF(ZHSK5.LT.ZHSMIN5(JL)) THEN
            ZHSMIN5(JL)=ZHSK5
            IKHSMIN(JL)=JK
          ENDIF
        ENDDO
      ENDDO
      IKE=KLEV-3
      DO JK=3,IKE


!     2.1          CALCULATE WET-BULB TEMPERATURE AND MOISTURE
!                  FOR ENVIRONMENTAL AIR IN *CUADJTQ*
!                  -------------------------------------------

        IS=0
        DO JL=KIDIA,KFDIA
          ZTENWB5(JL,JK)=PTENH5(JL,JK)
          ZQENWB5(JL,JK)=PQENH5(JL,JK)
          ZPH5(JL)=PAPH5(JL,JK)
          LLO2(JL)=
     &     LDCUM(JL).AND.PRFL5(JL).GT.0..AND..NOT.LDDRAF(JL).AND.
     &     (JK.LT.KCBOT(JL).AND.JK.GT.KCTOP(JL)).AND.
     &     JK.GE.IKHSMIN(JL)
          IF(LLO2(JL))THEN
            IS=IS+1
          ENDIF
        ENDDO
        IF(IS.EQ.0) CYCLE

        IK=JK
        ICALL=2
!      CALL CUADJTQTL
!     *   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
!     *   , IK
!     *   , ZPH5,     ZTENWB5,  ZQENWB5
!     *   , ZPH,      ZTENWB,   ZQENWB,   LLO2,     ICALL)

        CALL CUADJTQ
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , IK
     &   , ZPH5,     ZTENWB5,  ZQENWB5,  LLO2,     ICALL)

!     2.2          DO MIXING OF CUMULUS AND ENVIRONMENTAL AIR
!                  AND CHECK FOR NEGATIVE BUOYANCY.
!                  THEN SET VALUES FOR DOWNDRAFT AT LFS.
!                  ----------------------------------------

!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LLO2(JL)) THEN
            ZTTEST5=0.5*(PTU5(JL,JK)+ZTENWB5(JL,JK))
            ZQTEST5=0.5*(PQU5(JL,JK)+ZQENWB5(JL,JK))
            ZBUO5=ZTTEST5*(1.+RETV  *ZQTEST5)-
     &       PTENH5(JL,JK)*(1.+RETV  *PQENH5(JL,JK))
            ZCOND5(JL)=PQENH5(JL,JK)-ZQENWB5(JL,JK)
            ZMFTOP5=-RMFDEPS*PMFUB5(JL)
            IF(ZBUO5.LT.0..AND.PRFL5(JL).GT.10.*ZMFTOP5*ZCOND5(JL)) THEN
              KDTOP(JL)=JK
              LDDRAF(JL)=.TRUE.
              PTD5(JL,JK)=ZTTEST5
              PQD5(JL,JK)=ZQTEST5
              PMFD5(JL,JK)=ZMFTOP5
              PMFDS5(JL,JK)=PMFD5(JL,JK)*(RCPD*PTD5(JL,JK)+PGEOH5(JL,
     &         JK))
              PMFDQ5(JL,JK)=PMFD5(JL,JK)*PQD5(JL,JK)
              PDMFDP5(JL,JK-1)=-0.5*PMFD5(JL,JK)*ZCOND5(JL)
              PRFL5(JL)=PRFL5(JL)+PDMFDP5(JL,JK-1)
            ENDIF
          ENDIF
        ENDDO
        IF(LMFDUDV) THEN
          DO JL=KIDIA,KFDIA
            IF(PMFD5(JL,JK).LT.0.) THEN
              PUD5(JL,JK)=0.5*(PUU5(JL,JK)+PUEN5(JL,JK-1))
              PVD5(JL,JK)=0.5*(PVU5(JL,JK)+PVEN5(JL,JK-1))
            ENDIF
          ENDDO
        ENDIF

      ENDDO

 300  CONTINUE

      RETURN
      END SUBROUTINE CUDLFSNTL
