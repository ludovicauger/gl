      SUBROUTINE CUDDRAF
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , LDDRAF
     &   , PTENH,    PQENH,    PUEN,     PVEN
     &   , PGEOH,    PAPH,     PRFL
     &   , PTD,      PQD,      PUD,      PVD
     &   , PMFD,     PMFDS,    PMFDQ,    PDMFDP )

!          THIS ROUTINE CALCULATES CUMULUS DOWNDRAFT DESCENT

!          M.TIEDTKE         E.C.M.W.F.    12/86 MODIF. 12/89

!          PURPOSE.
!          --------
!          TO PRODUCE THE VERTICAL PROFILES FOR CUMULUS DOWNDRAFTS
!          (I.E. T,Q,U AND V AND FLUXES)

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUMASTR*.
!          INPUT IS T,Q,P,PHI,U,V AT HALF LEVELS.
!          IT RETURNS FLUXES OF S,Q AND EVAPORATION RATE
!          AND U,V AT LEVELS WHERE DOWNDRAFT OCCURS

!          METHOD.
!          --------
!          CALCULATE MOIST DESCENT FOR ENTRAINING/DETRAINING PLUME BY
!          A) MOVING AIR DRY-ADIABATICALLY TO NEXT LEVEL BELOW AND
!          B) CORRECTING FOR EVAPORATION TO OBTAIN SATURATED STATE.

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!    INPUT PARAMETERS (LOGICAL):

!    *LDDRAF*       .TRUE. IF DOWNDRAFTS EXIST

!    INPUT PARAMETERS (REAL):

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS          K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS     KG/KG
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)      M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)      M/S
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                  M2/S2
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS           PA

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

!          EXTERNALS
!          ---------
!          *CUADJTQ* FOR ADJUSTING T AND Q DUE TO EVAPORATION IN
!          SATURATED DESCENT

!          REFERENCE
!          ---------
!          (TIEDTKE,1989)

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV
      USE YOECUMF  , ONLY : ENTRDD   ,RMFCMIN  ,LMFDUDV

      IMPLICIT LOGICAL (L)


      REAL     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),
     &         PUEN(KLON,KLEV),        PVEN(KLON,KLEV),
     &         PGEOH(KLON,KLEV),       PAPH(KLON,KLEV+1)

      REAL     PTD(KLON,KLEV),         PQD(KLON,KLEV),
     &         PUD(KLON,KLEV),         PVD(KLON,KLEV),
     &         PMFD(KLON,KLEV),        PMFDS(KLON,KLEV),
     &         PMFDQ(KLON,KLEV),       PDMFDP(KLON,KLEV),
     &         PRFL(KLON)
      LOGICAL  LDDRAF(KLON)

      REAL     ZDMFEN(KLON),           ZDMFDE(KLON),
     &         ZCOND(KLON)
      REAL     ZPH(KLON)
      LOGICAL  LLO2(KLON)
      LOGICAL  LLO1


!----------------------------------------------------------------------

!     1.           CALCULATE MOIST DESCENT FOR CUMULUS DOWNDRAFT BY
!                     (A) CALCULATING ENTRAINMENT RATES, ASSUMING
!                         LINEAR DECREASE OF MASSFLUX IN PBL
!                     (B) DOING MOIST DESCENT - EVAPORATIVE COOLING
!                         AND MOISTENING IS CALCULATED IN *CUADJTQ*
!                     (C) CHECKING FOR NEGATIVE BUOYANCY AND
!                         SPECIFYING FINAL T,Q,U,V AND DOWNWARD FLUXES
!                    -------------------------------------------------

      DO JK=3,KLEV
        IS=0
        DO JL=KIDIA,KFDIA
          ZPH(JL)=PAPH(JL,JK)
          LLO2(JL)=LDDRAF(JL).AND.PMFD(JL,JK-1).LT.0.
          IF(LLO2(JL)) THEN
            IS=IS+1
          ENDIF
        ENDDO
        IF(IS.EQ.0) CYCLE
        DO JL=KIDIA,KFDIA
          IF(LLO2(JL)) THEN
            ZENTR=ENTRDD*PMFD(JL,JK-1)*RD*PTENH(JL,JK-1)/
     &       (RG*PAPH(JL,JK-1))*(PAPH(JL,JK)-PAPH(JL,JK-1))
            ZDMFEN(JL)=ZENTR
            ZDMFDE(JL)=ZENTR
          ENDIF
        ENDDO
        ITOPDE=KLEV-2
        IF(JK.GT.ITOPDE) THEN
          DO JL=KIDIA,KFDIA
            IF(LLO2(JL)) THEN
              ZDMFEN(JL)=0.
              ZDMFDE(JL)=PMFD(JL,ITOPDE)*
     &         (PAPH(JL,JK)-PAPH(JL,JK-1))/
     &         (PAPH(JL,KLEV+1)-PAPH(JL,ITOPDE))
            ENDIF
          ENDDO
        ENDIF

        DO JL=KIDIA,KFDIA
          IF(LLO2(JL)) THEN
            PMFD(JL,JK)=PMFD(JL,JK-1)+ZDMFEN(JL)-ZDMFDE(JL)
            ZSEEN=(RCPD*PTENH(JL,JK-1)+PGEOH(JL,JK-1))*ZDMFEN(JL)
            ZQEEN=PQENH(JL,JK-1)*ZDMFEN(JL)
            ZSDDE=(RCPD*PTD(JL,JK-1)+PGEOH(JL,JK-1))*ZDMFDE(JL)
            ZQDDE=PQD(JL,JK-1)*ZDMFDE(JL)
            ZMFDSK=PMFDS(JL,JK-1)+ZSEEN-ZSDDE
            ZMFDQK=PMFDQ(JL,JK-1)+ZQEEN-ZQDDE
            PQD(JL,JK)=ZMFDQK*(1./MIN(-RMFCMIN,PMFD(JL,JK)))
            PTD(JL,JK)=(ZMFDSK*(1./MIN(-RMFCMIN,PMFD(JL,JK)))-
     &                  PGEOH(JL,JK))/RCPD
            PTD(JL,JK)=MIN(400.,PTD(JL,JK))
            PTD(JL,JK)=MAX(100.,PTD(JL,JK))
            ZCOND(JL)=PQD(JL,JK)
          ENDIF
        ENDDO

        IK=JK
        ICALL=2
        CALL CUADJTQ
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , IK
     &   , ZPH,      PTD,      PQD,      LLO2,     ICALL )

        DO JL=KIDIA,KFDIA
          IF(LLO2(JL)) THEN
            ZCOND(JL)=ZCOND(JL)-PQD(JL,JK)
            ZBUO=PTD(JL,JK)*(1.+RETV  *PQD(JL,JK))-
     &      PTENH(JL,JK)*(1.+RETV  *PQENH(JL,JK))
            IF(ZBUO.GE.0..OR.PRFL(JL).LE.(PMFD(JL,JK)*ZCOND(JL))) THEN
              PMFD(JL,JK)=0.
            ENDIF
            PMFDS(JL,JK)=(RCPD*PTD(JL,JK)+PGEOH(JL,JK))*PMFD(JL,JK)
            PMFDQ(JL,JK)=PQD(JL,JK)*PMFD(JL,JK)
            ZDMFDP=-PMFD(JL,JK)*ZCOND(JL)
            PDMFDP(JL,JK-1)=ZDMFDP
            PRFL(JL)=PRFL(JL)+ZDMFDP
          ENDIF
        ENDDO
        IF(LMFDUDV) THEN
          DO JL=KIDIA,KFDIA
            IF(LLO2(JL).AND.PMFD(JL,JK).LT.0.) THEN
              ZMFDUK=PMFD(JL,JK-1)*PUD(JL,JK-1)+
     &         ZDMFEN(JL)*PUEN(JL,JK-1)-ZDMFDE(JL)*PUD(JL,JK-1)
              ZMFDVK=PMFD(JL,JK-1)*PVD(JL,JK-1)+
     &         ZDMFEN(JL)*PVEN(JL,JK-1)-ZDMFDE(JL)*PVD(JL,JK-1)
              PUD(JL,JK)=ZMFDUK*(1./MIN(-RMFCMIN,PMFD(JL,JK)))
              PVD(JL,JK)=ZMFDVK*(1./MIN(-RMFCMIN,PMFD(JL,JK)))
            ENDIF
          ENDDO
        ENDIF

      ENDDO

      RETURN
      END SUBROUTINE CUDDRAF
