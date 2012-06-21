      SUBROUTINE CUENTR
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , KK,       KLWMIN,   KTYPE,    KCBOT,    KCTOP0
     &   , LDCUM,    LDWORK
     &   , PTENH,    PQENH,    PTENQ,    PAPH,     PAP
     &   , PMFU,     PENTR
     &   , PCBASE,   PDMFEN,   PDMFDE )

!          M.TIEDTKE         E.C.M.W.F.     12/89

!          PURPOSE.
!          --------
!          THIS ROUTINE CALCULATES ENTRAINMENT/DETRAINMENT RATES
!          FOR UPDRAFTS IN CUMULUS PARAMETERIZATION

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUASC*.
!          INPUT ARE ENVIRONMENTAL VALUES T,Q ETC
!          AND UPDRAFT VALUES T,Q ETC
!          IT RETURNS ENTRAINMENT/DETRAINMENT RATES

!          METHOD.
!          --------
!          S. TIEDTKE (1989)

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KK*           CURRENT LEVEL
!    *KLWMIN*       LEVEL OF MAXIMUM VERTICAL VELOCITY
!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KCBOT*        CLOUD BASE LEVEL
!    *KCTOP0*       FIRST GUESS OF CLOUD TOP LEVEL

!    INPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS

!    INPUT PARAMETERS (REAL):

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS         K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS    KG/KG
!    *PTENQ*        MOISTURE TENDENCY                           KG/(KG S)
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS          PA
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS          PA
!    *PMFU*         MASSFLUX IN UPDRAFTS                        KG/(M2*S)
!    *PENTR*        FRACTIONAL MASS ENTRAINMENT RATE             1/M

!    OUTPUT PARAMETERS (REAL):

!    *PCBASE*       PRESSURE AT CLOUD BASE                       PA
!    *PDMFEN*       ENTRAINMENT RATE                            KG/(M2*S)
!    *PDMFDE*       DETRAINMENT RATE                            KG/(M2*S)

!          EXTERNALS
!          ---------
!          NONE


!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,RD

      IMPLICIT LOGICAL (L)


      REAL     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),
     &         PAP(KLON,KLEV),         PAPH(KLON,KLEV+1),
     &         PTENQ(KLON,KLEV),       PMFU(KLON,KLEV),
     &         PENTR(KLON),            PCBASE(KLON)
      INTEGER  KLWMIN(KLON),           KTYPE(KLON),
     &         KCBOT(KLON),            KCTOP0(KLON)
      LOGICAL  LDCUM(KLON)

      REAL     PDMFEN(KLON),           PDMFDE(KLON)

      REAL     ZRHO(KLON),             ZPTOP(KLON)

      LOGICAL  LLO1,LLO2,LDWORK


!----------------------------------------------------------------------

!*    1.           CALCULATE ENTRAINMENT AND DETRAINMENT RATES
!                  -------------------------------------------

      IF(LDWORK) THEN

        DO JL=KIDIA,KFDIA
          PDMFEN(JL)=0.
          PDMFDE(JL)=0.
          ZRHO(JL)=PAPH(JL,KK+1)/(RD*PTENH(JL,KK+1))
          PCBASE(JL)=PAPH(JL,KCBOT(JL))
          ZPTOP(JL)=PAPH(JL,KCTOP0(JL))
        ENDDO


!*    1.1          SPECIFY ENTRAINMENT RATES FOR SHALLOW CLOUDS
!                  --------------------------------------------



!*    1.2          SPECIFY ENTRAINMENT RATES FOR DEEP CLOUDS
!                  -----------------------------------------

        DO JL=KIDIA,KFDIA
          IF(LDCUM(JL)) THEN
            ZDPRHO=(PAPH(JL,KK+1)-PAPH(JL,KK))/(RG*ZRHO(JL))
            ZENTR=PENTR(JL)*PMFU(JL,KK+1)*ZDPRHO
            LLO1=KK.LT.KCBOT(JL)
            IF(LLO1) PDMFDE(JL)=ZENTR
            ZPMID=0.5*(PCBASE(JL)+ZPTOP(JL))
            LLO2=LLO1.AND.KTYPE(JL).EQ.2.AND.
     &       (PCBASE(JL)-PAPH(JL,KK).LT.0.2E5.OR.
     &       PAPH(JL,KK).GT.ZPMID)
            IF(LLO2) PDMFEN(JL)=ZENTR
            IKLWMIN=MAX(KLWMIN(JL),KCTOP0(JL)+2)
            LLO2=LLO1.AND.(KTYPE(JL).EQ.1.OR.KTYPE(JL).EQ.3).AND.
     &       (KK.GE.IKLWMIN.OR.PAP(JL,KK).GT.ZPMID)
            IF(LLO2) PDMFEN(JL)=ZENTR
            LLO1=PDMFEN(JL).GT.0..AND.(KTYPE(JL).EQ.1.OR.KTYPE(JL).EQ.2)
            IF(LLO1) THEN
              ZENTR=ZENTR*
     &         (1.+3.*(1.-MIN(1.,(PCBASE(JL)-PAP(JL,KK))/1.5E4)))
              PDMFEN(JL)=PDMFEN(JL)*
     &         (1.+3.*(1.-MIN(1.,(PCBASE(JL)-PAP(JL,KK))/1.5E4)))
              PDMFDE(JL)=PDMFDE(JL)*
     &         (1.+3.*(1.-MIN(1.,(PCBASE(JL)-PAP(JL,KK))/1.5E4)))
            ENDIF
            IF(LLO2.AND.PQENH(JL,KK+1).GT.1.E-5)
     &       PDMFEN(JL)=ZENTR+MAX(PTENQ(JL,KK),0.)/PQENH(JL,KK+1)*
     &       ZRHO(JL)*ZDPRHO
          ENDIF
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE CUENTR
