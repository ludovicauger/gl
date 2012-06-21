      SUBROUTINE CUININ
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , PTEN,     PQEN,     PQSEN,    PUEN,     PVEN
     &   , PVERVEL,  PGEO,     PAPH,     PAP
     &   , KLWMIN,   KLAB     
     &   , PTENH,    PQENH,    PQSENH,   PGEOH
     &   , PTU,      PQU,      PTD,      PQD
     &   , PUU,      PVU,      PUD,      PVD
     &   , PLU  )

!          M.TIEDTKE         E.C.M.W.F.     12/89

!          PURPOSE
!          -------

!          THIS ROUTINE INTERPOLATES LARGE-SCALE FIELDS OF T,Q ETC.
!          TO HALF LEVELS (I.E. GRID FOR MASSFLUX SCHEME),
!          DETERMINES LEVEL OF MAXIMUM VERTICAL VELOCITY
!          AND INITIALIZES VALUES FOR UPDRAFTS AND DOWNDRAFTS

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTR*.

!          METHOD.
!          --------
!          FOR EXTRAPOLATION TO HALF LEVELS SEE TIEDTKE(1989)


!     PARAMETER     DESCRIPTION                                   UNITS 
!     ---------     -----------                                   ----- 
!     INPUT PARAMETERS (INTEGER): 

!    *KIDIA*        START POINT 
!    *KFDIA*        END POINT 
!    *KLON*         NUMBER OF GRID POINTS PER PACKET 
!    *KTDIA*        START OF THE VERTICAL LOOP 
!    *KLEV*         NUMBER OF LEVELS 

!    INPUT PARAMETERS (REAL): 

!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K 
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG 
!    *PQSEN*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)   KG/KG 
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)       M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)       M/S
!    *PVERVEL*      VERTICAL VELOCITY                             PA/S
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS             PA
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS             PA

!    OUTPUT PARAMETERS (INTEGER):

!    *KLWMIN*       LEVEL OF MAXIMUM VERTICAL VELOCITY 
!    *KLAB*         FLAG KLAB=1 FOR SUBCLOUD LEVELS
!                        KLAB=2 FOR CONDENSATION LEVEL

!    OUTPUT PARAMETERS (REAL):

!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS         K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS    KG/KG
!    *PQSENH*       ENV. SPEC. SATURATION HUMIDITY (T+1)
!                   ON HALF LEVELS                              KG/KG
!    *PTU*          TEMPERATURE IN UPDRAFTS                       K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                  KG/KG
!    *PTD*          TEMPERATURE IN DOWNDRAFTS                     K
!    *PQU*          SPEC. HUMIDITY IN DOWNDRAFTS                KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                       M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                       M/S
!    *PUD*          U-VELOCITY IN DOWNDRAFTS                     M/S
!    *PVD*          V-VELOCITY IN DOWNDRAFTS                     M/S
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS            KG/KG


!          EXTERNALS
!          ---------
!          *CUADJTQ* TO SPECIFY QS AT HALF LEVELS

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RCPD
      USE YOEPHLI  , ONLY : LPHYLIN

      IMPLICIT LOGICAL (L)


      REAL     PTEN(KLON,KLEV),        PQEN(KLON,KLEV),
     &         PUEN(KLON,KLEV),        PVEN(KLON,KLEV),
     &         PQSEN(KLON,KLEV),       PVERVEL(KLON,KLEV),
     &         PGEO(KLON,KLEV),        PGEOH(KLON,KLEV+1),
     &         PAPH(KLON,KLEV+1),      PTENH(KLON,KLEV),
     &         PQENH(KLON,KLEV),       PQSENH(KLON,KLEV),
     &         PAP(KLON,KLEV)

      REAL     PTU(KLON,KLEV),         PQU(KLON,KLEV),
     &         PTD(KLON,KLEV),         PQD(KLON,KLEV),
     &         PUU(KLON,KLEV),         PVU(KLON,KLEV),
     &         PUD(KLON,KLEV),         PVD(KLON,KLEV),
     &         PLU(KLON,KLEV)
      INTEGER  KLAB(KLON,KLEV),        KLWMIN(KLON)

      REAL     ZWMAX(KLON)
      REAL     ZPH(KLON)
      LOGICAL  LLFLAG(KLON)

!----------------------------------------------------------------------

!*    1.           SPECIFY LARGE SCALE PARAMETERS AT HALF LEVELS
!*                 ADJUST TEMPERATURE FIELDS IF STATICLY UNSTABLE
!*                 FIND LEVEL OF MAXIMUM VERTICAL VELOCITY
!                  ----------------------------------------------

      ZALFA=LOG(2.)
      DO JK=2,KLEV
        DO JL=KIDIA,KFDIA
          PTENH(JL,JK)=(MAX(RCPD*PTEN(JL,JK-1)+PGEO(JL,JK-1),
     &     RCPD*PTEN(JL,JK)+PGEO(JL,JK))-PGEOH(JL,JK))/RCPD
          PQENH(JL,JK)=PQEN(JL,JK-1)
          PQSENH(JL,JK)=PQSEN(JL,JK-1)
          ZPH(JL)=PAPH(JL,JK)
          LLFLAG(JL)=.TRUE.
        ENDDO

!orig   IF(JK.GE.KLEV-1) GO TO 130
        IF(JK.GE.KLEV-1) CYCLE
        IK=JK
        if(lphylin)then
          icall=0
          CALL CUADJTQS
     &     ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &     , IK
     &     , ZPH,      PTENH,    PQSENH,   LLFLAG,   ICALL)
        else
          ICALL=3
          CALL CUADJTQ
     &     ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &     , IK
     &     , ZPH,      PTENH,    PQSENH,   LLFLAG,   ICALL)
        end if

        DO JL=KIDIA,KFDIA
          PQENH(JL,JK)=MIN(PQEN(JL,JK-1),PQSEN(JL,JK-1))
     &     +(PQSENH(JL,JK)-PQSEN(JL,JK-1))
          PQENH(JL,JK)=MAX(PQENH(JL,JK),0.)
        ENDDO
!orig  130   continue
      ENDDO

      DO JL=KIDIA,KFDIA
        PTENH(JL,KLEV)=(RCPD*PTEN(JL,KLEV)+PGEO(JL,KLEV)-
     &   PGEOH(JL,KLEV))/RCPD
        PQENH(JL,KLEV)=PQEN(JL,KLEV)
        PTENH(JL,1)=PTEN(JL,1)
        PQENH(JL,1)=PQEN(JL,1)
        KLWMIN(JL)=KLEV
        ZWMAX(JL)=0.
      ENDDO

      DO JK=KLEV-1,2,-1
        DO JL=KIDIA,KFDIA
          ZZS=MAX(RCPD*PTENH(JL,JK)+PGEOH(JL,JK),
     &     RCPD*PTENH(JL,JK+1)+PGEOH(JL,JK+1))
          PTENH(JL,JK)=(ZZS-PGEOH(JL,JK))/RCPD
        ENDDO
      ENDDO

      DO JK=KLEV,3,-1
!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(PVERVEL(JL,JK).LT.ZWMAX(JL)) THEN
            ZWMAX(JL)=PVERVEL(JL,JK)
            KLWMIN(JL)=JK
          ENDIF
        ENDDO
      ENDDO


!-----------------------------------------------------------------------

!*    2.0          INITIALIZE VALUES FOR UPDRAFTS AND DOWNDRAFTS
!*                 ---------------------------------------------

      DO JK=1,KLEV
        IK=JK-1
        IF(JK.EQ.1) IK=1
        DO JL=KIDIA,KFDIA
          PTU(JL,JK)=PTENH(JL,JK)
          PTD(JL,JK)=PTENH(JL,JK)
          PQU(JL,JK)=PQENH(JL,JK)
          PQD(JL,JK)=PQENH(JL,JK)
          PLU(JL,JK)=0.
          PUU(JL,JK)=PUEN(JL,IK)
          PUD(JL,JK)=PUEN(JL,IK)
          PVU(JL,JK)=PVEN(JL,IK)
          PVD(JL,JK)=PVEN(JL,IK)
          KLAB(JL,JK)=0
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE CUININ
