      SUBROUTINE CUBASEN
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , PTENH,    PQENH,    PGEOH,    PAPH
     &   , PTEN,     PQEN,     PGEO
     &   , PUEN,     PVEN
     &   , PTU,      PQU,      PLU,      PUU,      PVU
     &   , KLAB,     LDCUM,    LDSC,     KCBOT,    KBOTSC   )

!          THIS ROUTINE CALCULATES CLOUD BASE VALUES (T AND Q)
!          FOR CUMULUS PARAMETERIZATION

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!          PURPOSE.
!          --------
!          TO PRODUCE CLOUD BASE VALUES FOR CU-PARAMETRIZATION

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTR*.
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
!          *CUADJTQ* FOR ADJUSTING T AND Q DUE TO CONDENSATION IN ASCENT

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RCPD     ,RETV
      USE YOECUMF  , ONLY : LMFDUDV

      IMPLICIT LOGICAL (L)


      REAL     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),
     &         PGEOH(KLON,KLEV+1),     PAPH(KLON,KLEV+1)
      REAL     PTEN(KLON,KLEV),        PQEN(KLON,KLEV),
     &         PGEO(KLON,KLEV)

      REAL     PTU(KLON,KLEV),         PQU(KLON,KLEV),
     &         PLU(KLON,KLEV)
      REAL     PUEN(KLON,KLEV),        PVEN(KLON,KLEV),
     &         PUU(KLON,KLEV),         PVU(KLON,KLEV)
      INTEGER  KLAB(KLON,KLEV),        KCBOT(KLON),
     &         KBOTSC(KLON)
      LOGICAL  LDCUM(KLON),            LDSC(KLON),
     &         LLO1,                   LLO2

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
        PUU(JL,KLEV)=PUEN(JL,KLEV)*(PAPH(JL,KLEV+1)-PAPH(JL,KLEV))
        PVU(JL,KLEV)=PVEN(JL,KLEV)*(PAPH(JL,KLEV+1)-PAPH(JL,KLEV))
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
          ZPH(JL)=PAPH(JL,JK)
        ENDDO
        IF(IS.EQ.0) CYCLE

!             CALCULATE AVERAGES OF U AND V FOR SUBCLOUD ARA,.
!             THE VALUES WILL BE USED TO DEFINE CLOUD BASE VALUES.

        IF(LMFDUDV) THEN
          DO JL=KIDIA,KFDIA
            IF(.not.ldbase(jl)) THEN
              PUU(JL,KLEV)=PUU(JL,KLEV)+
     &         PUEN(JL,JK)*(PAPH(JL,JK+1)-PAPH(JL,JK))
              PVU(JL,KLEV)=PVU(JL,KLEV)+
     &         PVEN(JL,JK)*(PAPH(JL,JK+1)-PAPH(JL,JK))
            ENDIF
          ENDDO
        ENDIF
        DO JL=KIDIA,KFDIA
          IF(LLFLAG(JL)) THEN
            PQU(JL,JK)=PQU(JL,JK+1)
            PTU(JL,JK)=(RCPD*PTU(JL,JK+1)+PGEOH(JL,JK+1)
     &       -PGEOH(JL,JK))/RCPD
            ZQOLD(JL)=PQU(JL,JK)
          ENDIF
        ENDDO

        IK=JK
        ICALL=1
        CALL CUADJTQ
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , IK
     &   , ZPH,      PTU,      PQU,      LLFLAG,   ICALL)

!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LLFLAG(JL)) THEN
            IF(PQU(JL,JK).EQ.ZQOLD(JL)) THEN
!         PTENH(JL,JK)=(MAX(RCPD*PTEN(JL,JK-1)+PGEO(JL,JK-1),
!     1         RCPD*PTEN(JL,JK)+PGEO(JL,JK))-PGEOH(JL,JK))/RCPD
!         PQENH(JL,JK)=PQEN(JL,JK-1)
              ZBUO=PTU(JL,JK)*(1+RETV*PQU(JL,JK))-
     &         PTENH(JL,JK)*(1+RETV*PQENH(JL,JK))+0.5
              IF(ZBUO.GT.0) KLAB(JL,JK)=1
            ELSE
              KLAB(JL,JK)=2
              PLU(JL,JK)=PLU(JL,JK)+ZQOLD(JL)-PQU(JL,JK)
              ZBUO=PTU(JL,JK)*(1.+RETV  *PQU(JL,JK))-
     &         PTENH(JL,JK)*(1.+RETV  *PQENH(JL,JK))+0.5
              LLO1=ZBUO.GT.0..AND.KLAB(JL,JK+1).EQ.1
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
            ZZ=1./(PAPH(JL,KLEV+1)-PAPH(JL,IKB))
            PUU(JL,KLEV)=PUU(JL,KLEV)*ZZ
            PVU(JL,KLEV)=PVU(JL,KLEV)*ZZ
          ELSE
            PUU(JL,KLEV)=PUEN(JL,KLEV-1)
            PVU(JL,KLEV)=PVEN(JL,KLEV-1)
          ENDIF
        ENDDO
      ENDIF

      RETURN
      END SUBROUTINE CUBASEN
