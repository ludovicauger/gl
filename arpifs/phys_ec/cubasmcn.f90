      SUBROUTINE CUBASMCN
     &    (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,
     &     KK,
     &     PTEN,     PQEN,     PQSEN,    PUEN,     PVEN,
     &     PVERVEL,  PGEO,     PGEOH,    LDCUM,    KTYPE,    KLAB,
     &     KCBOT,    PMFU,     PMFUB,    PENTR,    PLRAIN,
     &     PTU,      PQU,      PLU,      PUU,      PVU,
     &     PMFUS,    PMFUQ,    PMFUL,    PDMFUP,   PMFUU,    PMFUV)

!          M.TIEDTKE         E.C.M.W.F.     12/89

!          PURPOSE.
!          --------
!          THIS ROUTINE CALCULATES CLOUD BASE VALUES
!          FOR MIDLEVEL CONVECTION

!          INTERFACE
!          ---------

!          THIS ROUTINE IS CALLED FROM *CUASC*.
!          INPUT ARE ENVIRONMENTAL VALUES T,Q ETC
!          IT RETURNS CLOUDBASE VALUES FOR MIDLEVEL CONVECTION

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
!    *KK*           ACTUAL LEVEL

!    INPUT PARAMETERS (REAL):

!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG
!    *PQSEN*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)   KG/KG
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)       M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)       M/S
!    *PVERVEL*      VERTICAL VELOCITY                             PA/S
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2
!    *PLRAIN*       RAIN WATER CONTENT IN UPDRAFTS                KG/KG

!    INPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!    UPDATED PARAMETERS (INTEGER):

!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KLAB*         FLAG KLAB=1 FOR SUBCLOUD LEVELS
!                        KLAB=2 FOR CLOUD LEVELS
!    *KCBOT*        CLOUD BASE LEVEL

!    OUTPUT PARAMETERS (REAL):

!    *PMFU*         MASSFLUX IN UPDRAFTS                          KG/(M2*S)
!    *PMFUB*        MASSFLUX IN UPDRAFTS AT CLOUD BASE            KG/(M2*S)
!    *PENTR*        FRACTIONAL MASS ENTRAINMENT RATE               1/M
!    *PTU*          TEMPERATURE IN UPDRAFTS                         K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                    KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS              KG/KG
!    *PUU*          U-VELOCITY IN UPDRAFTS                         M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                         M/S
!    *PMFUS*        FLUX OF DRY STATIC ENERGY IN UPDRAFTS          J/(M2*S)
!    *PMFUQ*        FLUX OF SPEC. HUMIDITY IN UPDRAFTS            KG/(M2*S)
!    *PMFUL*        FLUX OF LIQUID WATER IN UPDRAFTS              KG/(M2*S)
!    *PDMFUP*       FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS        KG/(M2*S)
!    *PMFUU*        FLUX OF U-MOMENTUM IN UPDRAFTS          (M/S)*KG/(M2*S)
!    *PMFUV*        FLUX OF V-MOMENTUM IN UPDRAFTS          (M/S)*KG/(M2*S)

!          EXTERNALS
!          ---------
!          NONE


!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,RCPD
      USE YOECUMF  , ONLY : ENTRMID  ,RMFCMAX  ,RMFCMIN  ,LMFMID   ,
     &            LMFDUDV

      IMPLICIT LOGICAL (L)


      REAL     PTEN(KLON,KLEV),        PQEN(KLON,KLEV),
     &         PUEN(KLON,KLEV),        PVEN(KLON,KLEV),
     &         PQSEN(KLON,KLEV),       PVERVEL(KLON,KLEV),
     &         PGEO(KLON,KLEV),        PGEOH(KLON,KLEV+1)

      REAL     PTU(KLON,KLEV),         PQU(KLON,KLEV),
     &         PUU(KLON,KLEV),         PVU(KLON,KLEV),
     &         PLU(KLON,KLEV),         PMFU(KLON,KLEV),
     &         PMFUB(KLON),            PENTR(KLON),
     &         PMFUS(KLON,KLEV),       PMFUQ(KLON,KLEV),
     &         PMFUL(KLON,KLEV),       PDMFUP(KLON,KLEV),
     &         PLRAIN(KLON,KLEV),
     &         PMFUU(KLON),            PMFUV(KLON)
      INTEGER  KTYPE(KLON),            KCBOT(KLON),
     &         KLAB(KLON,KLEV)
      LOGICAL  LDCUM(KLON)

      LOGICAL  LLO2


!----------------------------------------------------------------------

!*    1.           CALCULATE ENTRAINMENT AND DETRAINMENT RATES
!                  -------------------------------------------

!DIR$ IVDEP
!OCL NOVREC
      DO JL=KIDIA,KFDIA
        IF(LMFMID.AND.PGEO(JL,KK).GT.5000..AND.KK.GT.KLEV/2) THEN
          IF(.NOT.LDCUM(JL).AND.KLAB(JL,KK+1).EQ.0.
     &     .AND.PQEN(JL,KK).GT.0.80*PQSEN(JL,KK)) THEN
            PTU(JL,KK+1)=(RCPD*PTEN(JL,KK)+PGEO(JL,KK)-PGEOH(JL,KK+1))
     &                          /RCPD
            PQU(JL,KK+1)=PQEN(JL,KK)
            PLU(JL,KK+1)=0.
            ZZZMB=MAX(RMFCMIN,-PVERVEL(JL,KK)/RG)
            ZZZMB=MIN(ZZZMB,RMFCMAX)
            PMFUB(JL)=ZZZMB
            PMFU(JL,KK+1)=PMFUB(JL)
            PMFUS(JL,KK+1)=PMFUB(JL)*(RCPD*PTU(JL,KK+1)+PGEOH(JL,KK+1))
            PMFUQ(JL,KK+1)=PMFUB(JL)*PQU(JL,KK+1)
            PMFUL(JL,KK+1)=0.
            PDMFUP(JL,KK+1)=0.
            PLRAIN(JL,KK+1)=0.
            KCBOT(JL)=KK
            KLAB(JL,KK+1)=1
            KTYPE(JL)=3
            PENTR(JL)=ENTRMID
            IF(LMFDUDV) THEN
              PUU(JL,KK+1)=PUEN(JL,KK)
              PVU(JL,KK+1)=PVEN(JL,KK)
              PMFUU(JL)=PMFUB(JL)*PUU(JL,KK+1)
              PMFUV(JL)=PMFUB(JL)*PVU(JL,KK+1)
            ENDIF
          ENDIF
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE CUBASMCN
