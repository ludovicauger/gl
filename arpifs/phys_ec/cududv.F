      SUBROUTINE CUDUDV
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , KTOPM2,   KTYPE,    KCBOT,    LDCUM,    PAPH
     &   , PUEN,     PVEN,     PMFU,     PMFD 
     &   , PUU,      PUD,      PVU,      PVD
     &   , PTENU,    PTENV  )


!**** *CUDUDV* - UPDATES U AND V TENDENCIES,
!                DOES GLOBAL DIAGNOSTIC OF DISSIPATION

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!**   INTERFACE.
!     ----------

!          *CUDUDV* IS CALLED FROM *CUMASTR*

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KCBOT*        CLOUD BASE LEVEL

!    INPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!    INPUT PARAMETERS (REAL):

!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS            PA
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)       M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)       M/S
!    *PMFU*         MASSFLUX UPDRAFTS                             KG/(M2*S)
!    *PMFD*         MASSFLUX DOWNDRAFTS                           KG/(M2*S)
!    *PUU*          U-VELOCITY IN UPDRAFTS                         M/S
!    *PUD*          U-VELOCITY IN DOWNDRAFTS                       M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                         M/S
!    *PVD*          V-VELOCITY IN DOWNDRAFTS                       M/S

!    UPDATED PARAMETERS (REAL):

!    *PTENU*        TENDENCY OF U-COMP. OF WIND                    M/S2
!    *PTENV*        TENDENCY OF V-COMP. OF WIND                    M/S2

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE
!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG

      IMPLICIT LOGICAL (L)



      REAL     PUEN(KLON,KLEV),        PVEN(KLON,KLEV),
     &         PTENV(KLON,KLEV),       PTENU(KLON,KLEV),
     &         PAPH(KLON,KLEV+1)
      REAL     PUU(KLON,KLEV),         PUD(KLON,KLEV),
     &         PVU(KLON,KLEV),         PVD(KLON,KLEV),
     &         PMFU(KLON,KLEV),        PMFD(KLON,KLEV)
      INTEGER  KTYPE(KLON),            KCBOT(KLON)
      LOGICAL  LDCUM(KLON)

      REAL     ZMFUU(KLON,KLEV),       ZMFDU(KLON,KLEV),
     &         ZMFUV(KLON,KLEV),       ZMFDV(KLON,KLEV)

!----------------------------------------------------------------------

!*    1.0          CALCULATE FLUXES AND UPDATE U AND V TENDENCIES
!                  ----------------------------------------------

      DO JK=KTOPM2,KLEV
        IK=JK-1
        DO JL=KIDIA,KFDIA
          IF(LDCUM(JL)) THEN
            ZMFUU(JL,JK)=PMFU(JL,JK)*(PUU(JL,JK)-PUEN(JL,IK))
            ZMFUV(JL,JK)=PMFU(JL,JK)*(PVU(JL,JK)-PVEN(JL,IK))
            ZMFDU(JL,JK)=PMFD(JL,JK)*(PUD(JL,JK)-PUEN(JL,IK))
            ZMFDV(JL,JK)=PMFD(JL,JK)*(PVD(JL,JK)-PVEN(JL,IK))
          ENDIF
        ENDDO
      ENDDO
      DO JK=KTOPM2,KLEV
!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDCUM(JL).AND.JK.GT.KCBOT(JL)) THEN
            IKB=KCBOT(JL)
            ZZP=((PAPH(JL,KLEV+1)-PAPH(JL,JK))/
     &       (PAPH(JL,KLEV+1)-PAPH(JL,IKB)))
            IF(KTYPE(JL).EQ.3) THEN
              ZZP=ZZP**2
            ENDIF
            ZMFUU(JL,JK)=ZMFUU(JL,IKB)*ZZP
            ZMFUV(JL,JK)=ZMFUV(JL,IKB)*ZZP
            ZMFDU(JL,JK)=ZMFDU(JL,IKB)*ZZP
            ZMFDV(JL,JK)=ZMFDV(JL,IKB)*ZZP
          ENDIF
        ENDDO
      ENDDO


      DO JK=KTOPM2,KLEV

        IF(JK.LT.KLEV) THEN
          DO JL=KIDIA,KFDIA
            IF(LDCUM(JL)) THEN
              ZDUDT=(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*
     &         (ZMFUU(JL,JK+1)-ZMFUU(JL,JK)+
     &         ZMFDU(JL,JK+1)-ZMFDU(JL,JK))
              ZDVDT=(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*
     &         (ZMFUV(JL,JK+1)-ZMFUV(JL,JK)+
     &         ZMFDV(JL,JK+1)-ZMFDV(JL,JK))
              PTENU(JL,JK)=PTENU(JL,JK)+ZDUDT
              PTENV(JL,JK)=PTENV(JL,JK)+ZDVDT
            ENDIF
          ENDDO

        ELSE
          DO JL=KIDIA,KFDIA
            IF(LDCUM(JL)) THEN
              ZDUDT=-(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*
     &         (ZMFUU(JL,JK)+ZMFDU(JL,JK))
              ZDVDT=-(RG/(PAPH(JL,JK+1)-PAPH(JL,JK)))*
     &         (ZMFUV(JL,JK)+ZMFDV(JL,JK))
              PTENU(JL,JK)=PTENU(JL,JK)+ZDUDT
              PTENV(JL,JK)=PTENV(JL,JK)+ZDVDT
            ENDIF
          ENDDO
        ENDIF

      ENDDO


      RETURN
      END SUBROUTINE CUDUDV
