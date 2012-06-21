      SUBROUTINE CUENTRTL
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , KK,       KLWMIN,   KTYPE,    KCBOT,    KCTOP0
     &   , LDCUM,    LDWORK
     &   , PTENH5,   PQENH5,   PTENQ5,   PAPH5,    PAP5
     &   , PMFU5,    PENTR5
     &   , PCBASE5,  PDMFEN5,  PDMFDE5 
     &   , PTENH,    PQENH,    PTENQ,    PAPH,     PAP
     &   , PMFU,     PENTR
     &   , PCBASE,   PDMFEN,   PDMFDE )

!          J.F. MAHFOUF      E.C.M.W.F.     06/12/96

!          Adapted from

!          M.TIEDTKE         E.C.M.W.F.     12/89

!          PURPOSE.
!          --------
!          THIS ROUTINE CALCULATES ENTRAINMENT/DETRAINMENT RATES
!          FOR UPDRAFTS IN CUMULUS PARAMETERIZATION

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUASCTL*.
!          INPUT ARE ENVIRONMENTAL VALUES T,Q ETC
!          AND UPDRAFT VALUES T,Q ETC
!          IT RETURNS ENTRAINMENT/DETRAINMENT RATES

!          METHOD.
!          --------
!          M. TIEDTKE (1989)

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

!    *PTENH5*       ENV. TEMPERATURE (T+1) ON HALF LEVELS      (Trajectory) 
!    *PQENH5*       ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS   (Trajectory) 
!    *PTENQ5*       MOISTURE TENDENCY                          (Trajectory) 
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS        (Trajectory) 
!    *PAP5*         PROVISIONAL PRESSURE ON FULL LEVELS        (Trajectory) 
!    *PMFU5*        MASSFLUX IN UPDRAFTS                       (Trajectory) 
!    *PENTR5*       FRACTIONAL MASS ENTRAINMENT RATE           (Trajectory) 

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS         K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS    KG/KG
!    *PTENQ*        MOISTURE TENDENCY                           KG/(KG S)
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS          PA
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS          PA
!    *PMFU*         MASSFLUX IN UPDRAFTS                        KG/(M2*S)
!    *PENTR*        FRACTIONAL MASS ENTRAINMENT RATE             1/M

!    OUTPUT PARAMETERS (REAL):

!    *PCBASE5*      PRESSURE AT CLOUD BASE                     (Trajectory)
!    *PDMFEN5*      ENTRAINMENT RATE                           (Trajectory)
!    *PDMFDE5*      DETRAINMENT RATE                           (Trajectory)

!    *PCBASE*       PRESSURE AT CLOUD BASE                       PA
!    *PDMFEN*       ENTRAINMENT RATE                            KG/(M2*S)
!    *PDMFDE*       DETRAINMENT RATE                            KG/(M2*S)

!          EXTERNALS
!          ---------
!          NONE


!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,RD

      IMPLICIT LOGICAL (L)


      REAL     PTENH5(KLON,KLEV),      PQENH5(KLON,KLEV),
     &         PAP5(KLON,KLEV),        PAPH5(KLON,KLEV+1),
     &         PTENQ5(KLON,KLEV),      PMFU5(KLON,KLEV),
     &         PENTR5(KLON),           PCBASE5(KLON)

      REAL     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),
     &         PAP(KLON,KLEV),         PAPH(KLON,KLEV+1),
     &         PTENQ(KLON,KLEV),       PMFU(KLON,KLEV),
     &         PENTR(KLON),            PCBASE(KLON)

      INTEGER  KLWMIN(KLON),           KTYPE(KLON),
     &         KCBOT(KLON),            KCTOP0(KLON)
      LOGICAL  LDCUM(KLON)

      REAL     PDMFEN5(KLON),          PDMFDE5(KLON)

      REAL     PDMFEN(KLON),           PDMFDE(KLON)

      REAL     ZRHO5(KLON),            ZPTOP5(KLON)

      REAL     ZRHO(KLON),             ZPTOP(KLON)

      LOGICAL  LLO1,LLO2,LDWORK


!----------------------------------------------------------------------

!*    1.           CALCULATE ENTRAINMENT AND DETRAINMENT RATES
!                  -------------------------------------------

      IF(LDWORK) THEN

        DO JL=KIDIA,KFDIA
          PDMFEN5(JL)=0.
          PDMFDE5(JL)=0.
          ZRHO5(JL)=PAPH5(JL,KK+1)/(RD*PTENH5(JL,KK+1))
          PCBASE5(JL)=PAPH5(JL,KCBOT(JL))
          ZPTOP5(JL)=PAPH5(JL,KCTOP0(JL))
        ENDDO


!*    1.1          SPECIFY ENTRAINMENT RATES FOR SHALLOW CLOUDS
!                  --------------------------------------------



!*    1.2          SPECIFY ENTRAINMENT RATES FOR DEEP CLOUDS
!                  -----------------------------------------

        DO JL=KIDIA,KFDIA
          IF(LDCUM(JL)) THEN
            ZDPRHO5=(PAPH5(JL,KK+1)-PAPH5(JL,KK))/(RG*ZRHO5(JL))
            ZENTR5=PENTR5(JL)*PMFU5(JL,KK+1)*ZDPRHO5
            LLO1=KK.LT.KCBOT(JL)
            IF(LLO1) PDMFDE5(JL)=ZENTR5
            ZPMID5=0.5*(PCBASE5(JL)+ZPTOP5(JL))
            LLO2=LLO1.AND.KTYPE(JL).EQ.2.AND.
     &       (PCBASE5(JL)-PAPH5(JL,KK).LT.0.2E5.OR.
     &       PAPH5(JL,KK).GT.ZPMID5)
            IF(LLO2) PDMFEN5(JL)=ZENTR5
            IKLWMIN=MAX(KLWMIN(JL),KCTOP0(JL)+2)
            LLO2=LLO1.AND.(KTYPE(JL).EQ.1.OR.KTYPE(JL).EQ.3).AND.
     &       (KK.GE.IKLWMIN.OR.PAP5(JL,KK).GT.ZPMID5)
            IF(LLO2) PDMFEN5(JL)=ZENTR5
            LLO1=
     &       PDMFEN5(JL).GT.0..AND.(KTYPE(JL).EQ.1.OR.KTYPE(JL).EQ.2)
            IF(LLO1) THEN
!jfm            ZENTR5=ZENTR5*
!jfm     1        (1.+3.*(1.-MIN(1.,(PCBASE5(JL)-PAP5(JL,KK))/1.5E4)))
!jfm            PDMFEN5(JL)=PDMFEN5(JL)*
!jfm     1        (1.+3.*(1.-MIN(1.,(PCBASE5(JL)-PAP5(JL,KK))/1.5E4)))
!jfm            PDMFDE5(JL)=PDMFDE5(JL)*
!jfm     1        (1.+3.*(1.-MIN(1.,(PCBASE5(JL)-PAP5(JL,KK))/1.5E4)))
              IF ((PCBASE5(JL)-PAP5(JL,KK))/1.5E4.LT.1.) THEN
                Z1S5 = 1.+ 3.*(1.-(PCBASE5(JL)-PAP5(JL,KK))/1.5E4)
              ELSE
                Z1S5 = 1.
              ENDIF
              ZENTR5=ZENTR5*Z1S5
              PDMFEN5(JL)=PDMFEN5(JL)*Z1S5 
              PDMFDE5(JL)=PDMFDE5(JL)*Z1S5
            ENDIF
            IF(LLO2.AND.PQENH5(JL,KK+1).GT.1.E-5)THEN
!jfm         IF(LLO2.AND.PQENH5(JL,KK+1).GT.1.E-5)
!jfm     1   PDMFEN5(JL)=ZENTR5+MAX(PTENQ5(JL,KK),0.)/PQENH5(JL,KK+1)*
!jfm     1              ZRHO5(JL)*ZDPRHO5
              IF (PTENQ5(JL,KK).LT.0.) THEN
                Z2S5 = 0.
              ELSE
                Z2S5 = PTENQ5(JL,KK)   
              ENDIF   
              PDMFEN5(JL)=ZENTR5+Z2S5/PQENH5(JL,KK+1)*ZRHO5(JL)*ZDPRHO5
            ENDIF   
          ENDIF
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE CUENTRTL
