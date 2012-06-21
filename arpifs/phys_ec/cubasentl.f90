      SUBROUTINE CUBASENTL
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , PTENH5,   PQENH5,   PGEOH5,   PAPH5
     &   , PTEN5,    PQEN5,    PGEO5
     &   , PUEN5,    PVEN5
     &   , PTU5,     PQU5,     PLU5,     PUU5,     PVU5
     &   , KLAB,     LDCUM,    LDSC,     KCBOT,    KBOTSC   
     &   , PTENH,    PQENH,    PGEOH,    PAPH
     &   , PTEN,     PQEN,     PGEO
     &   , PUEN,     PVEN
     &   , PTU,      PQU,      PLU,      PUU,      PVU      )

!          THIS ROUTINE CALCULATES CLOUD BASE VALUES (T AND Q)
!          FOR CUMULUS PARAMETERIZATION
!          (Tangent linear)

!          J.F. MAHFOUF      E.C.M.W.F.     05/11/96

!          Adapted from 

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!          PURPOSE.
!          --------
!          TO PRODUCE CLOUD BASE VALUES FOR CU-PARAMETRIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTRNTL*.
!          INPUT ARE ENVIRONM. VALUES OF T,Q,P,PHI AT HALF LEVELS.
!          IT RETURNS CLOUD BASE VALUES AND FLAGS AS FOLLOWS;
!                 KLAB=1 FOR SUBCLOUD LEVELS
!                 KLAB=2 FOR CONDENSATION LEVEL

!          METHOD.
!          --------
!          LIFT SURFACE AIR DRY-ADIABATICALLY TO CLOUD BASE
!          (NON ENTRAINING PLUME,I.E.CONSTANT MASSFLUX)

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (REAL):

!    *PTENH5*       ENV. TEMPERATURE (T+1) ON HALF LEVELS        (Trajectory)   K
!    *PQENH5*       ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS     (Trajectory) KG/KG
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                  (Trajectory) M2/S2
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS          (Trajectory)
!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)    (Trajectory)
!    *PQEN5*        PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1) (Trajectory)
!    *PGEO5*        GEOPOTENTIAL                                 (Trajectory)
!    *PUEN5*        PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)     (Trajectory)
!    *PVEN5*        PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)     (Trajectory)

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS           K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS      KG/KG
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS             PA
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)       M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)       M/S

!    UPDATED PARAMETERS (REAL):

!    *PTU5*         TEMPERATURE IN UPDRAFTS                      (Trajectory)
!    *PQU5*         SPEC. HUMIDITY IN UPDRAFTS                   (Trajectory)
!    *PLU5*         LIQUID WATER CONTENT IN UPDRAFTS             (Trajectory)
!    *PUU5*         U-VELOCITY IN UPDRAFTS                       (Trajectory)
!    *PVU5*         V-VELOCITY IN UPDRAFTS                       (Trajectory)

!    *PTU*          TEMPERATURE IN UPDRAFTS                         K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                    KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS              KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                         M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                         M/S

!    UPDATED PARAMETERS (INTEGER):

!    *KLAB*         FLAG KLAB=1 FOR SUBCLOUD LEVELS
!                        KLAB=2 FOR CLOUD LEVELS

!    OUTPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 
!    *LDSC*         FLAG: .TRUE. IF BL-CLOUDS EXIST

!    OUTPUT PARAMETERS (INTEGER):

!    *KCBOT*        CLOUD BASE LEVEL
!    *KBOTSC*       CLOUD BASE LEVEL OF BL-CLOUDS


!          EXTERNALS
!          ---------
!          *CUADJTQTL* FOR ADJUSTING T AND Q DUE TO CONDENSATION IN ASCENT

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RCPD     ,RETV
      USE YOECUMF  , ONLY : LMFDUDV

      IMPLICIT LOGICAL (L)


      REAL     PTENH5(KLON,KLEV),      PQENH5(KLON,KLEV),
     &         PGEOH5(KLON,KLEV+1),    PAPH5(KLON,KLEV+1)
      REAL     PTEN5(KLON,KLEV),       PQEN5(KLON,KLEV),
     &         PGEO5(KLON,KLEV)

      REAL     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),
     &         PGEOH(KLON,KLEV+1),     PAPH(KLON,KLEV+1)
      REAL     PTEN(KLON,KLEV),        PQEN(KLON,KLEV),
     &         PGEO(KLON,KLEV)

      REAL     PTU5(KLON,KLEV),        PQU5(KLON,KLEV),
     &         PLU5(KLON,KLEV)
      REAL     PUEN5(KLON,KLEV),       PVEN5(KLON,KLEV),
     &         PUU5(KLON,KLEV),        PVU5(KLON,KLEV)

      REAL     PTU(KLON,KLEV),         PQU(KLON,KLEV),
     &         PLU(KLON,KLEV)
      REAL     PUEN(KLON,KLEV),        PVEN(KLON,KLEV),
     &         PUU(KLON,KLEV),         PVU(KLON,KLEV)

      INTEGER  KLAB(KLON,KLEV),        KCBOT(KLON),
     &         KBOTSC(KLON)
      LOGICAL  LDCUM(KLON),            LDSC(KLON),
     &         LLO1,                   LLO2

      REAL     ZQOLD5(KLON)
      REAL     ZPH5(KLON)

      REAL     ZQOLD(KLON)
      REAL     ZPH(KLON)
      LOGICAL  LLFLAG(KLON),           ldbase(klon)




!----------------------------------------------------------------------

!     1.           INITIALIZE VALUES AT LIFTING LEVEL
!                  AND CLOUD BASE VALUES FOR
!                  STRATOCUMULUS CASE IN CLOUD SCHEME
!                  ----------------------------------


      DO JL=KIDIA,KFDIA
        KLAB(JL,KLEV)=1
        KCBOT(JL)=KLEV-1
        LDCUM(JL)=.FALSE.
        KBOTSC(JL)=KLEV+1
        LDSC(JL)=.FALSE.
        ldbase(jl)=.false.
        PUU5(JL,KLEV)=PUEN5(JL,KLEV)*(PAPH5(JL,KLEV+1)-PAPH5(JL,KLEV))
        PVU5(JL,KLEV)=PVEN5(JL,KLEV)*(PAPH5(JL,KLEV+1)-PAPH5(JL,KLEV))
      ENDDO


!----------------------------------------------------------------------

!     2.0          DO ASCENT IN SUBCLOUD LAYER,
!                  CHECK FOR EXISTENCE OF CONDENSATION LEVEL,
!                  ADJUST T,Q AND L ACCORDINGLY IN *CUADJTQ*,
!                  CHECK FOR BUOYANCY AND SET FLAGS
!                  -------------------------------------

      DO JK=KLEV-1,2,-1
        IS=0
        DO JL=KIDIA,KFDIA
          LLO1=KLAB(JL,JK+1).EQ.1.OR.(LDCUM(JL).AND.KCBOT(JL).EQ.JK+1)
          IF(LLO1) THEN
            IS=IS+1
            LLFLAG(JL)=.TRUE.
          ELSE
            LLFLAG(JL)=.FALSE.
          ENDIF
          ZPH5(JL)=PAPH5(JL,JK)
        ENDDO
        IF(IS.EQ.0) CYCLE

!             CALCULATE AVERAGES OF U AND V FOR SUBCLOUD ARA,.
!             THE VALUES WILL BE USED TO DEFINE CLOUD BASE VALUES.

        IF(LMFDUDV) THEN
          DO JL=KIDIA,KFDIA
            IF(.not.ldbase(jl)) THEN
              PUU5(JL,KLEV)=PUU5(JL,KLEV)+
     &         PUEN5(JL,JK)*(PAPH5(JL,JK+1)-PAPH5(JL,JK))
              PVU5(JL,KLEV)=PVU5(JL,KLEV)+
     &         PVEN5(JL,JK)*(PAPH5(JL,JK+1)-PAPH5(JL,JK))
            ENDIF
          ENDDO
        ENDIF
        DO JL=KIDIA,KFDIA
          IF(LLFLAG(JL)) THEN
            PQU5(JL,JK)=PQU5(JL,JK+1)
            PTU5(JL,JK)=(RCPD*PTU5(JL,JK+1)+PGEOH5(JL,JK+1)
     &       -PGEOH5(JL,JK))/RCPD
            ZQOLD5(JL)=PQU5(JL,JK)
          ENDIF
        ENDDO

        IK=JK
        ICALL=1
!      CALL CUADJTQTL
!     *   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
!     *   , IK
!     *   , ZPH5,     PTU5,     PQU5
!     *   , ZPH,      PTU,      PQU,      LLFLAG,   ICALL)

        CALL CUADJTQ
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , IK
     &   , ZPH5,     PTU5,     PQU5,     LLFLAG,   ICALL)

!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LLFLAG(JL)) THEN
            IF(PQU5(JL,JK).EQ.ZQOLD5(JL)) THEN
!         PTENH(JL,JK)=(MAX(RCPD*PTEN(JL,JK-1)+PGEO(JL,JK-1),
!     1         RCPD*PTEN(JL,JK)+PGEO(JL,JK))-PGEOH(JL,JK))/RCPD
!         PQENH(JL,JK)=PQEN(JL,JK-1)
              ZBUO5=PTU5(JL,JK)*(1+RETV*PQU5(JL,JK))-
     &         PTENH5(JL,JK)*(1+RETV*PQENH5(JL,JK))+0.5
              IF(ZBUO5.GT.0) KLAB(JL,JK)=1
            ELSE
              KLAB(JL,JK)=2
              PLU5(JL,JK)=PLU5(JL,JK)+ZQOLD5(JL)-PQU5(JL,JK)
              ZBUO5=PTU5(JL,JK)*(1.+RETV  *PQU5(JL,JK))-
     &         PTENH5(JL,JK)*(1.+RETV  *PQENH5(JL,JK))+0.5
              LLO1=ZBUO5.GT.0..AND.KLAB(JL,JK+1).EQ.1
              IF(LLO1) THEN
                ldbase(jl)=.true.
                LDSC(JL)=.TRUE.
                KBOTSC(JL)=JK
                KCBOT(JL)=JK
                LDCUM(JL)=.TRUE.
              ENDIF
            ENDIF
          ENDIF
        ENDDO

      ENDDO

      IF(LMFDUDV) THEN
        DO JL=KIDIA,KFDIA
          IF(LDCUM(JL)) THEN
            IKB=KCBOT(JL)
            ZZ5=1./(PAPH5(JL,KLEV+1)-PAPH5(JL,IKB))
            PUU5(JL,KLEV)=PUU5(JL,KLEV)*ZZ5
            PVU5(JL,KLEV)=PVU5(JL,KLEV)*ZZ5
          ELSE
            PUU5(JL,KLEV)=PUEN5(JL,KLEV-1)
            PVU5(JL,KLEV)=PVEN5(JL,KLEV-1)
          ENDIF
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE CUBASENTL
