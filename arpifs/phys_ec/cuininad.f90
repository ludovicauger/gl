      SUBROUTINE CUININAD
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , PTEN5,    PQEN5,    PQSEN5,   PUEN5,    PVEN5
     &   , PVERVEL5, PGEO5,    PAPH5,    PAP5
     &   , KLWMIN,   KLAB     
     &   , PTENH5,   PQENH5,   PQSENH5,  PGEOH5
     &   , PTU5,     PQU5,     PTD5,     PQD5
     &   , PUU5,     PVU5,     PUD5,     PVD5
     &   , PLU5
     &   , PTEN,     PQEN,     PQSEN,    PUEN,     PVEN
     &   , PVERVEL,  PGEO,     PAPH,     PAP
     &   , PTENH,    PQENH,    PQSENH,   PGEOH
     &   , PTU,      PQU,      PTD,      PQD
     &   , PUU,      PVU,      PUD,      PVD
     &   , PLU  )

!          J.F. MAHFOUF      E.C.M.W.F.     20/01/97

!          Adapted from 

!          M.TIEDTKE         E.C.M.W.F.     12/89

!          PURPOSE
!          -------

!          THIS ROUTINE INTERPOLATES LARGE-SCALE FIELDS OF T,Q ETC.
!          TO HALF LEVELS (I.E. GRID FOR MASSFLUX SCHEME),
!          DETERMINES LEVEL OF MAXIMUM VERTICAL VELOCITY
!          AND INITIALIZES VALUES FOR UPDRAFTS AND DOWNDRAFTS
!          (Adjoint)

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTRNAD*.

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

!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)    (Trajectory)
!    *PQEN5*        PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1) (Trajectory)
!    *PQSEN5*       ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)  (Trajectory)
!    *PUEN5*        PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)     (Trajectory)
!    *PVEN5*        PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)     (Trajectory) 
!    *PVERVEL5*     VERTICAL VELOCITY                            (Trajectory) 
!    *PGEO5*        GEOPOTENTIAL                                 (Trajectory) 
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                  (Trajectory) 
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS          (Trajectory) 
!    *PAP5*         PROVISIONAL PRESSURE ON FULL LEVELS          (Trajectory) 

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

!    *PTENH5*       ENV. TEMPERATURE (T+1) ON HALF LEVELS     (Trajectory)
!    *PQENH5*       ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS  (Trajectory)
!    *PQSENH5*      ENV. SPEC. SATURATION HUMIDITY (T+1)      (Trajectory)
!                   ON HALF LEVELS                       
!    *PTU5*         TEMPERATURE IN UPDRAFTS                   (Trajectory)
!    *PQU5*         SPEC. HUMIDITY IN UPDRAFTS                (Trajectory)
!    *PTD5*         TEMPERATURE IN DOWNDRAFTS                 (Trajectory)
!    *PQU5*         SPEC. HUMIDITY IN DOWNDRAFTS              (Trajectory)
!    *PUU5*         U-VELOCITY IN UPDRAFTS                    (Trajectory)
!    *PVU5*         V-VELOCITY IN UPDRAFTS                    (Trajectory)
!    *PUD5*         U-VELOCITY IN DOWNDRAFTS                  (Trajectory)
!    *PVD5*         V-VELOCITY IN DOWNDRAFTS                  (Trajectory)  
!    *PLU5*         LIQUID WATER CONTENT IN UPDRAFTS          (Trajectory)   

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
!          *CUADJTQAD* TO SPECIFY QS AT HALF LEVELS

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RCPD

      IMPLICIT LOGICAL (L)


      REAL     PTEN5(KLON,KLEV),       PQEN5(KLON,KLEV),
     &         PUEN5(KLON,KLEV),       PVEN5(KLON,KLEV),
     &         PQSEN5(KLON,KLEV),      PVERVEL5(KLON,KLEV),
     &         PGEO5(KLON,KLEV),       PGEOH5(KLON,KLEV+1),
     &         PAPH5(KLON,KLEV+1),     PTENH5(KLON,KLEV),
     &         PQENH5(KLON,KLEV),      PQSENH5(KLON,KLEV),
     &         PAP5(KLON,KLEV)

      REAL     PTEN(KLON,KLEV),        PQEN(KLON,KLEV),
     &         PUEN(KLON,KLEV),        PVEN(KLON,KLEV),
     &         PQSEN(KLON,KLEV),       PVERVEL(KLON,KLEV),
     &         PGEO(KLON,KLEV),        PGEOH(KLON,KLEV+1),
     &         PAPH(KLON,KLEV+1),      PTENH(KLON,KLEV),
     &         PQENH(KLON,KLEV),       PQSENH(KLON,KLEV),
     &         PAP(KLON,KLEV)

      REAL     PTU5(KLON,KLEV),        PQU5(KLON,KLEV),
     &         PTD5(KLON,KLEV),        PQD5(KLON,KLEV),
     &         PUU5(KLON,KLEV),        PVU5(KLON,KLEV),
     &         PUD5(KLON,KLEV),        PVD5(KLON,KLEV),
     &         PLU5(KLON,KLEV)

      REAL     PTU(KLON,KLEV),         PQU(KLON,KLEV),
     &         PTD(KLON,KLEV),         PQD(KLON,KLEV),
     &         PUU(KLON,KLEV),         PVU(KLON,KLEV),
     &         PUD(KLON,KLEV),         PVD(KLON,KLEV),
     &         PLU(KLON,KLEV)

      INTEGER  KLAB(KLON,KLEV),        KLWMIN(KLON)

      REAL     ZWMAX5(KLON)
      REAL     ZPH5(KLON)

      REAL     ZWMAX(KLON)
      REAL     ZPH(KLON)
      LOGICAL  LLFLAG(KLON)

      REAL ZTENH55(KLON,KLEV),        ZQSENH55(KLON,KLEV)
      LOGICAL LLTES1(KLON,KLEV),      LLTES2(KLON,KLEV),
     &        LLTES3(KLON,KLEV),      LLTES4(KLON,KLEV),
     &        LLTES5(KLON,KLEV)

!-----------------------------------------------------------------------

!              --------  TRAJECTORY COMPUTATIONS  --------

!-----------------------------------------------------------------------

!*    1.           SPECIFY LARGE SCALE PARAMETERS AT HALF LEVELS
!*                 ADJUST TEMPERATURE FIELDS IF STATICLY UNSTABLE
!*                 FIND LEVEL OF MAXIMUM VERTICAL VELOCITY
!                  ----------------------------------------------

      ZALFA=LOG(2.)
      DO JK=2,KLEV
        DO JL=KIDIA,KFDIA
!jfm      PTENH5(JL,JK)=(MAX(RCPD*PTEN5(JL,JK-1)+PGEO5(JL,JK-1),
!jfm     1             RCPD*PTEN5(JL,JK)+PGEO5(JL,JK))-PGEOH5(JL,JK))/RCPD
          LLTES5(JL,JK) = 
     &     (RCPD*PTEN5(JL,JK-1)+PGEO5(JL,JK-1)).GT.
     &     (RCPD*PTEN5(JL,JK  )+PGEO5(JL,JK  ))
          IF ((RCPD*PTEN5(JL,JK-1)+PGEO5(JL,JK-1)).GT.
     &     (RCPD*PTEN5(JL,JK  )+PGEO5(JL,JK  ))) THEN
            Z1S5 = RCPD*PTEN5(JL,JK-1)+PGEO5(JL,JK-1)
          ELSE
            Z1S5 = RCPD*PTEN5(JL,JK  )+PGEO5(JL,JK  )
          ENDIF
          PTENH5(JL,JK)=(Z1S5-PGEOH5(JL,JK))/RCPD
          PQENH5(JL,JK)=PQEN5(JL,JK-1)
          PQSENH5(JL,JK)=PQSEN5(JL,JK-1)
          ZTENH55(JL,JK)=PTENH5(JL,JK)
          ZQSENH55(JL,JK)=PQSENH5(JL,JK)
          ZPH5(JL)=PAPH5(JL,JK)
          LLFLAG(JL)=.TRUE.
        ENDDO

        IF(JK.GE.KLEV-1) CYCLE
        IK=JK
        ICALL=0
        CALL CUADJTQS
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , IK
     &   , ZPH5,     PTENH5,   PQSENH5,   LLFLAG,   ICALL)

        DO JL=KIDIA,KFDIA
!jfm      PQENH5(JL,JK)=MIN(PQEN5(JL,JK-1),PQSEN5(JL,JK-1))
!jfm     1            +(PQSENH5(JL,JK)-PQSEN5(JL,JK-1))
!jfm      PQENH5(JL,JK)=MAX(PQENH5(JL,JK),0.)
          LLTES4(JL,JK)=PQEN5(JL,JK-1).GT.PQSEN5(JL,JK-1)
          IF (PQEN5(JL,JK-1).GT.PQSEN5(JL,JK-1)) THEN
            Z3S5 = PQSEN5(JL,JK-1)
          ELSE
            Z3S5 = PQEN5(JL,JK-1)
          ENDIF
          PQENH5(JL,JK)=Z3S5+(PQSENH5(JL,JK)-PQSEN5(JL,JK-1))
          LLTES3(JL,JK)=PQENH5(JL,JK).LT.0.
          IF (PQENH5(JL,JK).LT.0.) THEN
            PQENH5(JL,JK) = 0.
          ENDIF   
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        PTENH5(JL,KLEV)=(RCPD*PTEN5(JL,KLEV)+PGEO5(JL,KLEV)-
     &   PGEOH5(JL,KLEV))/RCPD
        PQENH5(JL,KLEV)=PQEN5(JL,KLEV)
        PTENH5(JL,1)=PTEN5(JL,1)
        PQENH5(JL,1)=PQEN5(JL,1)
        KLWMIN(JL)=KLEV
        ZWMAX5(JL)=0.
      ENDDO

      DO JK=KLEV-1,2,-1
        DO JL=KIDIA,KFDIA
!jfm      ZZS5=MAX(RCPD*PTENH5(JL,JK)+PGEOH5(JL,JK),
!jfm     1        RCPD*PTENH5(JL,JK+1)+PGEOH5(JL,JK+1))
          LLTES2(JL,JK)=
     &     (RCPD*PTENH5(JL,JK  )+PGEOH5(JL,JK  )).GT.
     &     (RCPD*PTENH5(JL,JK+1)+PGEOH5(JL,JK+1))
          IF ((RCPD*PTENH5(JL,JK  )+PGEOH5(JL,JK  )).GT.
     &     (RCPD*PTENH5(JL,JK+1)+PGEOH5(JL,JK+1))) THEN
            ZZS5 = RCPD*PTENH5(JL,JK  )+PGEOH5(JL,JK  )
          ELSE
            ZZS5 = RCPD*PTENH5(JL,JK+1)+PGEOH5(JL,JK+1)
          ENDIF        
          PTENH5(JL,JK)=(ZZS5-PGEOH5(JL,JK))/RCPD
        ENDDO
      ENDDO

      DO JK=KLEV,3,-1
!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          LLTES1(JL,JK)=PVERVEL5(JL,JK).LT.ZWMAX5(JL)
          IF(PVERVEL5(JL,JK).LT.ZWMAX5(JL)) THEN
            ZWMAX5(JL)=PVERVEL5(JL,JK)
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
          PTU5(JL,JK)=PTENH5(JL,JK)
          PTD5(JL,JK)=PTENH5(JL,JK)
          PQU5(JL,JK)=PQENH5(JL,JK)
          PQD5(JL,JK)=PQENH5(JL,JK)
          PLU5(JL,JK)=0.
          PUU5(JL,JK)=PUEN5(JL,IK)
          PUD5(JL,JK)=PUEN5(JL,IK)
          PVU5(JL,JK)=PVEN5(JL,IK)
          PVD5(JL,JK)=PVEN5(JL,IK)
          KLAB(JL,JK)=0
        ENDDO
      ENDDO

!------------------------------------------------------------------------

!                --------  ADJOINT COMPUTATIONS  --------

!------------------------------------------------------------------------

!*                           INITIALISATIONS
!                            ---------------

      ZWMAX(:) = 0.
      ZPH  (:) = 0.

!-----------------------------------------------------------------------

!*    2.0          INITIALIZE VALUES FOR UPDRAFTS AND DOWNDRAFTS
!*                 ---------------------------------------------

      DO JK=KLEV,1,-1
        IK=JK-1
        IF(JK.EQ.1) IK=1
        DO JL=KIDIA,KFDIA
          PVEN (JL,IK) = PVEN (JL,IK) + PVD (JL,JK)
          PVD (JL,JK) = 0.
          PVEN (JL,IK) = PVEN (JL,IK) + PVU (JL,JK)
          PVU (JL,JK) = 0.
          PUEN (JL,IK) = PUEN (JL,IK) + PUD (JL,JK)
          PUD (JL,JK) = 0.
          PUEN (JL,IK) = PUEN (JL,IK) + PUU (JL,JK)
          PUU (JL,JK) = 0.
          PLU (JL,JK) = 0.
          PQENH (JL,JK) = PQENH (JL,JK) + PQD (JL,JK)
          PQD (JL,JK) = 0.
          PQENH (JL,JK) = PQENH (JL,JK) + PQU (JL,JK)
          PQU (JL,JK) = 0.
          PTENH (JL,JK) = PTENH (JL,JK) + PTD (JL,JK)
          PTD (JL,JK) = 0.
          PTENH (JL,JK) = PTENH (JL,JK) + PTU (JL,JK)
          PTU (JL,JK) = 0.
        ENDDO
      ENDDO

!----------------------------------------------------------------------

!*    1.           SPECIFY LARGE SCALE PARAMETERS AT HALF LEVELS
!*                 ADJUST TEMPERATURE FIELDS IF STATICLY UNSTABLE
!*                 FIND LEVEL OF MAXIMUM VERTICAL VELOCITY
!                  ----------------------------------------------


      DO JK=KLEV,3,-1
!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LLTES1(JL,JK)) THEN
            PVERVEL (JL,JK)=PVERVEL (JL,JK) + ZWMAX (JL)
            ZWMAX (JL) = 0.
          ENDIF
        ENDDO
      ENDDO

      DO JK=2,KLEV-1
        DO JL=KIDIA,KFDIA
          ZZS=0.
          ZZS = ZZS + PTENH (JL,JK)/RCPD
          PGEOH (JL,JK) = PGEOH (JL,JK) - PTENH (JL,JK)/RCPD
          PTENH (JL,JK) = 0.
          IF (LLTES2(JL,JK)) THEN
            PGEOH (JL,JK) = PGEOH (JL,JK) + ZZS
            PTENH (JL,JK) = PTENH (JL,JK) + RCPD*ZZS
          ELSE
            PGEOH (JL,JK+1) = PGEOH (JL,JK+1) + ZZS
            PTENH (JL,JK+1) = PTENH (JL,JK+1) + RCPD*ZZS
          ENDIF        
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        ZWMAX (JL) = 0.
        PQEN (JL,1) = PQEN (JL,1) + PQENH (JL,1)
        PQENH (JL,1) = 0.
        PTEN (JL,1) = PTEN (JL,1) + PTENH (JL,1)
        PTENH (JL,1) = 0.
        PQEN (JL,KLEV) = PQEN (JL,KLEV) + PQENH (JL,KLEV)
        PQENH (JL,KLEV) = 0.
        PTEN (JL,KLEV) = PTEN (JL,KLEV) + PTENH (JL,KLEV)
        PGEO (JL,KLEV) = PGEO (JL,KLEV) + PTENH (JL,KLEV)/RCPD
        PGEOH (JL,KLEV) = PGEOH (JL,KLEV) - PTENH (JL,KLEV)/RCPD
        PTENH (JL,KLEV) = 0.
      ENDDO

      DO JK=KLEV,2,-1
        IF(JK.LT.KLEV-1) THEN
          IK=JK
          ICALL=0
          DO JL=KIDIA,KFDIA
            IF (LLTES3(JL,JK)) THEN
              PQENH (JL,JK) = 0.
            ENDIF  
            Z3S = 0.
            Z3S = Z3S + PQENH (JL,JK)
            PQSENH (JL,JK) = PQSENH (JL,JK) + PQENH (JL,JK)
            PQSEN (JL,JK-1) = PQSEN (JL,JK-1) - PQENH (JL,JK)
            PQENH (JL,JK) = 0.
            IF (LLTES4(JL,JK)) THEN
              PQSEN (JL,JK-1) = PQSEN (JL,JK-1) + Z3S
            ELSE
              PQEN (JL,JK-1) = PQEN (JL,JK-1) + Z3S
            ENDIF
            ZPH5(JL)=PAPH5(JL,JK)
          ENDDO

          CALL CUADJTQSAD
     &     ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &     , IK
     &     , ZPH5,     ZTENH55,  ZQSENH55 
     &     , ZPH,      PTENH,    PQSENH,   LLFLAG,   ICALL)

        ENDIF

        DO JL=KIDIA,KFDIA
          Z1S = 0.
          PAPH (JL,JK) = PAPH (JL,JK) + ZPH(JL)
          ZPH (JL) = 0.
          PQSEN (JL,JK-1) = PQSEN (JL,JK-1) + PQSENH (JL,JK)
          PQSENH (JL,JK) = 0.
          PQEN (JL,JK-1) = PQEN (JL,JK-1) + PQENH (JL,JK)
          PQENH (JL,JK) = 0.
          Z1S = Z1S + PTENH (JL,JK)/RCPD
          PGEOH (JL,JK) = PGEOH (JL,JK) - PTENH (JL,JK)/RCPD
          PTENH (JL,JK) = 0.
          IF (LLTES5(JL,JK)) THEN
            PTEN (JL,JK-1) = PTEN (JL,JK-1) + Z1S*RCPD
            PGEO (JL,JK-1) = PGEO (JL,JK-1) + Z1S 
          ELSE
            PTEN (JL,JK  ) = PTEN (JL,JK  ) + Z1S*RCPD
            PGEO (JL,JK  ) = PGEO (JL,JK  ) + Z1S
          ENDIF
        ENDDO

      ENDDO
      RETURN
      END SUBROUTINE CUININAD
