!OPTIONS XOPT(HSFUN)
      SUBROUTINE CUFLXNTL
     &  (  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV
     &  ,  PTSPHY
     &  ,  PTEN5,    PQEN5,    PQSEN5,   PTENH5,   PQENH5
     &  ,  PAPH5,    PAP5,     PGEOH5,   LDLAND,   LDCUM
     &  ,  KCBOT,    KCTOP,    KDTOP,    KTOPM2
     &  ,  KTYPE,    LDDRAF
     &  ,  PMFU5,    PMFD5,    PMFUS5,   PMFDS5
     &  ,  PMFUQ5,   PMFDQ5,   PMFUL5,   PLUDE5
     &  ,  PDMFUP5,  PDMFDP5,  PDPMEL5,  PLGLAC5  
     &  ,  PMFLXR5,  PMFLXS5,  PRAIN5
     &  ,  PTEN,     PQEN,     PQSEN,    PTENH,    PQENH
     &  ,  PAPH,     PAP,      PGEOH
     &  ,  PMFU,     PMFD,     PMFUS,    PMFDS
     &  ,  PMFUQ,    PMFDQ,    PMFUL,    PLUDE
     &  ,  PDMFUP,   PDMFDP,   PDPMEL,   PLGLAC   
     &  ,  PMFLXR,   PMFLXS,   PRAIN )

!          J.F. MAHFOUF      E.C.M.W.F.     06/12/96

!          Adapted from

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!          PURPOSE
!          -------

!          THIS ROUTINE DOES THE FINAL CALCULATION OF CONVECTIVE
!          FLUXES IN THE CLOUD LAYER AND IN THE SUBCLOUD LAYER
!          (Tangent linear)

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTRNTL*.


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
!    *KDTOP*        TOP LEVEL OF DOWNDRAFTS

!    INPUT PARAMETERS (LOGICAL):

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)
!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS

!    INPUT PARAMETERS (REAL):

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                       S
!    *PTEN5*        PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)    (Trajectory)
!    *PQEN5*        PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1) (Trajectory)
!    *PQSEN5*       ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)  (Trajectory)
!    *PTENH5*       ENV. TEMPERATURE (T+1) ON HALF LEVELS        (Trajectory)
!    *PQENH5*       ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS     (Trajectory)
!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS          (Trajectory)
!    *PAP5*         PROVISIONAL PRESSURE ON FULL LEVELS          (Trajectory)
!    *PGEOH5*       GEOPOTENTIAL ON HALF LEVELS                  (Trajectory)

!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG
!    *PQSEN*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)   KG/KG
!    *PTENH*        ENV. TEMPERATURE (T+1) ON HALF LEVELS           K
!    *PQENH*        ENV. SPEC. HUMIDITY (T+1) ON HALF LEVELS      KG/KG
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS            PA
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS            PA
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2

!    UPDATED PARAMETERS (INTEGER):

!    *KTYPE*        SET TO ZERO IF LDCUM=.FALSE.

!    UPDATED PARAMETERS (LOGICAL):

!    *LDDRAF*       SET TO .FALSE. IF LDCUM=.FALSE. OR KDTOP<KCTOP   

!    UPDATED PARAMETERS (REAL):

!    *PMFU5*        MASSFLUX IN UPDRAFTS                        (Trajectory)  
!    *PMFD5*        MASSFLUX IN DOWNDRAFTS                      (Trajectory)  
!    *PMFUS5*       FLUX OF DRY STATIC ENERGY IN UPDRAFTS       (Trajectory)  
!    *PMFDS5*       FLUX OF DRY STATIC ENERGY IN DOWNDRAFTS     (Trajectory)
!    *PMFUQ5*       FLUX OF SPEC. HUMIDITY IN UPDRAFTS          (Trajectory)  
!    *PMFDQ5*       FLUX OF SPEC. HUMIDITY IN DOWNDRAFTS        (Trajectory)  
!    *PMFUL5*       FLUX OF LIQUID WATER IN UPDRAFTS            (Trajectory)  
!    *PLUDE5*       DETRAINED LIQUID WATER                      (Trajectory)  
!    *PDMFUP5*      FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS      (Trajectory)  
!    *PDMFDP5*      FLUX DIFFERENCE OF PRECIP. IN DOWNDRAFTS    (Trajectory)  

!    *PMFU*         MASSFLUX IN UPDRAFTS                          KG/(M2*S)
!    *PMFD*         MASSFLUX IN DOWNDRAFTS                        KG/(M2*S)
!    *PMFUS*        FLUX OF DRY STATIC ENERGY IN UPDRAFTS          J/(M2*S)
!    *PMFDS*        FLUX OF DRY STATIC ENERGY IN DOWNDRAFTS        J/(M2*S)
!    *PMFUQ*        FLUX OF SPEC. HUMIDITY IN UPDRAFTS            KG/(M2*S)
!    *PMFDQ*        FLUX OF SPEC. HUMIDITY IN DOWNDRAFTS          KG/(M2*S)
!    *PMFUL*        FLUX OF LIQUID WATER IN UPDRAFTS              KG/(M2*S)
!    *PLUDE*        DETRAINED LIQUID WATER                        KG/(M3*S)
!    *PDMFUP*       FLUX DIFFERENCE OF PRECIP. IN UPDRAFTS        KG/(M2*S)
!    *PDMFDP*       FLUX DIFFERENCE OF PRECIP. IN DOWNDRAFTS      KG/(M2*S)

!    OUTPUT PARAMETERS (REAL):

!    *PDPMEL5*      CHANGE IN PRECIP.-FLUXES DUE TO MELTING     (Trajectory) 
!    *PLGLAC5*      FLUX OF FROZEN CLOUD WATER IN UPDRAFTS      (Trajectory) 
!    *PMFLXR5*      CONVECTIVE RAIN FLUX                        (Trajectory) 
!    *PMFLXS5*      CONVECTIVE SNOW FLUX                        (Trajectory) 
!    *PRAIN5*       TOTAL PRECIP. PRODUCED IN CONV. UPDRAFTS    (Trajectory) 
!                   (NO EVAPORATION IN DOWNDRAFTS)       

!    *PDPMEL*       CHANGE IN PRECIP.-FLUXES DUE TO MELTING       KG/(M2*S)
!    *PLGLAC*       FLUX OF FROZEN CLOUD WATER IN UPDRAFTS        KG/(M2*S)
!    *PMFLXR*       CONVECTIVE RAIN FLUX                          KG/(M2*S)
!    *PMFLXS*       CONVECTIVE SNOW FLUX                          KG/(M2*S)
!    *PRAIN*        TOTAL PRECIP. PRODUCED IN CONV. UPDRAFTS      KG/(M2*S)
!                   (NO EVAPORATION IN DOWNDRAFTS)

!          EXTERNALS
!          ---------
!          NONE


!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,RCPD     ,RLVTT    ,RLSTT    ,
     &            RLMLT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOEPHLI  , ONLY : LPHYLIN  ,RLPTRC   ,RLPAL1

      IMPLICIT LOGICAL (L)


      REAL     PTEN5(KLON,KLEV),       PTENH5(KLON,KLEV),
     &         PQEN5(KLON,KLEV),       PQSEN5(KLON,KLEV),
     &         PQENH5(KLON,KLEV),      PAP5(KLON,KLEV),
     &         PAPH5(KLON,KLEV+1),     PGEOH5(KLON,KLEV+1),
     &         PLGLAC5(KLON,KLEV)

      REAL     PTEN(KLON,KLEV),        PTENH(KLON,KLEV),
     &         PQEN(KLON,KLEV),        PQSEN(KLON,KLEV),
     &         PQENH(KLON,KLEV),       PAP(KLON,KLEV),
     &         PAPH(KLON,KLEV+1),      PGEOH(KLON,KLEV+1),
     &         PLGLAC(KLON,KLEV)

      REAL     PMFU5(KLON,KLEV),       PMFD5(KLON,KLEV),
     &         PMFUS5(KLON,KLEV),      PMFDS5(KLON,KLEV),
     &         PMFUQ5(KLON,KLEV),      PMFDQ5(KLON,KLEV),
     &         PDMFUP5(KLON,KLEV),     PDMFDP5(KLON,KLEV),
     &         PDPMEL5(KLON,KLEV),     PRAIN5(KLON),
     &         PMFUL5(KLON,KLEV),      PLUDE5(KLON,KLEV),
     &         PMFLXR5(KLON,KLEV+1),   PMFLXS5(KLON,KLEV+1)

      REAL     PMFU(KLON,KLEV),        PMFD(KLON,KLEV),
     &         PMFUS(KLON,KLEV),       PMFDS(KLON,KLEV),
     &         PMFUQ(KLON,KLEV),       PMFDQ(KLON,KLEV),
     &         PDMFUP(KLON,KLEV),      PDMFDP(KLON,KLEV),
     &         PDPMEL(KLON,KLEV),      PRAIN(KLON),
     &         PMFUL(KLON,KLEV),       PLUDE(KLON,KLEV),
     &         PMFLXR(KLON,KLEV+1),    PMFLXS(KLON,KLEV+1)

      INTEGER  KCBOT(KLON),            KCTOP(KLON),
     &         KDTOP(KLON),            KTYPE(KLON)
      LOGICAL  LDDRAF(KLON),           LDLAND(KLON),
     &         LDCUM(KLON)
!DIR$ VFUNCTION EXPHF
#include "fcttre.h"

!--------------------------------------------------------------------
!*             SPECIFY CONSTANTS

      ZTMST=PTSPHY
      ZTAUMEL=5.*3.6E3
      ZCONS1A=RCPD/(RLMLT*RG*ZTAUMEL)
      ZCONS2=1./(RG*ZTMST)
      ZCUCOV=0.05

      ZCPECONS=5.44E-4/RG


!*    1.0          DETERMINE FINAL CONVECTIVE FLUXES
!                  ---------------------------------

      ITOP=KLEV
      DO JL=KIDIA,KFDIA
        PRAIN5(JL)=0.
        ITOP=MIN(ITOP,KCTOP(JL))
        IF(.NOT.LDCUM(JL).OR.KDTOP(JL).LT.KCTOP(JL)) LDDRAF(JL)=.FALSE.
        IF(.NOT.LDCUM(JL)) KTYPE(JL)=0
      ENDDO
      KTOPM2=MAX(2,ITOP-2)
! TO GET IDENTICAL RESULTS FOR DIFFERENT NPROMA FORCE KTOPM2 TO 2
      KTOPM2=2
      DO JK=KTOPM2,KLEV
!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDCUM(JL).AND.JK.GE.KCTOP(JL)-1) THEN
            PMFUS5(JL,JK)=PMFUS5(JL,JK)-PMFU5(JL,JK)*
     &       (RCPD*PTENH5(JL,JK)+PGEOH5(JL,JK))
            PMFUQ5(JL,JK)=PMFUQ5(JL,JK)-PMFU5(JL,JK)*PQENH5(JL,JK)
            PLGLAC5(JL,JK)=PMFU5(JL,JK)*PLGLAC5(JL,JK)
            IF(LDDRAF(JL).AND.JK.GE.KDTOP(JL)) THEN
              PMFDS5(JL,JK)=PMFDS5(JL,JK)-PMFD5(JL,JK)*
     &         (RCPD*PTENH5(JL,JK)+PGEOH5(JL,JK))
              PMFDQ5(JL,JK)=PMFDQ5(JL,JK)-PMFD5(JL,JK)*PQENH5(JL,JK)
            ELSE
              PMFD5(JL,JK)=0.
              PMFDS5(JL,JK)=0.
              PMFDQ5(JL,JK)=0.
              PDMFDP5(JL,JK-1)=0.
            ENDIF
          ELSE
            PMFU5(JL,JK)=0.
            PMFD5(JL,JK)=0.
            PMFUS5(JL,JK)=0.
            PMFDS5(JL,JK)=0.
            PMFUQ5(JL,JK)=0.
            PMFDQ5(JL,JK)=0.
            PMFUL5(JL,JK)=0.
            PLGLAC5(JL,JK)=0.
            PDMFUP5(JL,JK-1)=0.
            PDMFDP5(JL,JK-1)=0.
            PLUDE5(JL,JK-1)=0.
          ENDIF
        ENDDO
      ENDDO
!DIR$ IVDEP
!OCL NOVREC
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL)) THEN
          IKB=KCBOT(JL)
          IK=IKB+1
          ZZP5=((PAPH5(JL,KLEV+1)-PAPH5(JL,IK))/
     &     (PAPH5(JL,KLEV+1)-PAPH5(JL,IKB)))
          IF(KTYPE(JL).EQ.3) THEN
            ZZP5=ZZP5**2
          ENDIF
          PMFU5(JL,IK)=PMFU5(JL,IKB)*ZZP5
          IF (LPHYLIN) THEN
            ZTARG5=PTENH5(JL,IKB)
            ZOEALFA5=0.5*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.)
            ZOELHM5=ZOEALFA5*RLVTT+(1.-ZOEALFA5)*RLSTT
            PMFUS5(JL,IK)=(PMFUS5(JL,IKB)-
     &         ZOELHM5               *PMFUL5(JL,IKB))*ZZP5
          ELSE
            PMFUS5(JL,IK)=(PMFUS5(JL,IKB)-
     &         FOELHM(PTENH5(JL,IKB))*PMFUL5(JL,IKB))*ZZP5
          ENDIF
          PMFUQ5(JL,IK)=(PMFUQ5(JL,IKB)+PMFUL5(JL,IKB))*ZZP5
          PMFUL5(JL,IK)=0.
        ENDIF
      ENDDO
      DO JK=KTOPM2,KLEV
!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDCUM(JL).AND.JK.GT.KCBOT(JL)+1) THEN
            IKB=KCBOT(JL)+1
            ZZP5=((PAPH5(JL,KLEV+1)-PAPH5(JL,JK))/
     &       (PAPH5(JL,KLEV+1)-PAPH5(JL,IKB)))
            IF(KTYPE(JL).EQ.3) THEN
              ZZP5=ZZP5**2
            ENDIF
            PMFU5(JL,JK)=PMFU5(JL,IKB)*ZZP5
            PMFUS5(JL,JK)=PMFUS5(JL,IKB)*ZZP5
            PMFUQ5(JL,JK)=PMFUQ5(JL,IKB)*ZZP5
            PMFUL5(JL,JK)=0.
            IF(LDDRAF(JL).AND.PMFD5(JL,IKB+1).EQ.0.) THEN
              PMFD5(JL,JK)=PMFD5(JL,IKB)*ZZP5
              PMFDS5(JL,JK)=PMFDS5(JL,IKB)*ZZP5
              PMFDQ5(JL,JK)=PMFDQ5(JL,IKB)*ZZP5
            ENDIF 
          ENDIF
        ENDDO
      ENDDO
!*    2.            CALCULATE RAIN/SNOW FALL RATES
!*                  CALCULATE MELTING OF SNOW
!*                  CALCULATE EVAPORATION OF PRECIP
!                   -------------------------------

      DO JK=KTOPM2,KLEV
        DO JL=KIDIA,KFDIA
          IF(LDCUM(JL)) THEN
            PRAIN5(JL)=PRAIN5(JL)+PDMFUP5(JL,JK)
            IF(PMFLXS5(JL,JK).GT.0..AND.PTEN5(JL,JK).GT.RTT) THEN
              ZCONS15=ZCONS1A*(1.+0.5*(PTEN5(JL,JK)-RTT))
              ZFAC5=ZCONS15*(PAPH5(JL,JK+1)-PAPH5(JL,JK))
!jfm            ZSNMLT5=MIN(PMFLXS5(JL,JK),ZFAC5*(PTEN5(JL,JK)-RTT))
              IF (PMFLXS5(JL,JK).LT.ZFAC5*(PTEN5(JL,JK)-RTT)) THEN
                ZSNMLT5 = PMFLXS5(JL,JK)
              ELSE
                ZSNMLT5 = ZFAC5*(PTEN5(JL,JK)-RTT)
              ENDIF
              PDPMEL5(JL,JK)=ZSNMLT5
              IF (LPHYLIN) THEN
                ZTARG5=PTEN5(JL,JK)-ZSNMLT5/ZFAC5
                ZOEALFA5=0.5*(TANH(RLPAL1*(ZTARG5-RLPTRC))+1.)
                ZFOEEWL5=R2ES*EXP(R3LES*(ZTARG5-RTT)/(ZTARG5-R4LES))
                ZFOEEWI5=R2ES*EXP(R3IES*(ZTARG5-RTT)/(ZTARG5-R4IES)) 
                ZOEEWM5=ZOEALFA5*ZFOEEWL5 + (1.-ZOEALFA5)*ZFOEEWI5
                PQSEN5(JL,JK)=ZOEEWM5/PAP5(JL,JK)
              ELSE
                PQSEN5(JL,JK)=FOEEWM(PTEN5(JL,JK)-ZSNMLT5/ZFAC5)/
     &           PAP5(JL,JK)
              ENDIF
            ENDIF
            IF (LPHYLIN) THEN
              ZALFAW5=0.5*(TANH(RLPAL1*(PTEN5(JL,JK)-RLPTRC))+1.)
            ELSE   
              ZALFAW5=FOEALFA(PTEN5(JL,JK))
            ENDIF   
            PMFLXR5(JL,JK+1)=PMFLXR5(JL,JK)+ZALFAW5*
     &       (PDMFUP5(JL,JK)+PDMFDP5(JL,JK))+PDPMEL5(JL,JK)
            PMFLXS5(JL,JK+1)=PMFLXS5(JL,JK)+(1.-ZALFAW5)*
     &       (PDMFUP5(JL,JK)+PDMFDP5(JL,JK))-PDPMEL5(JL,JK)
            IF(PMFLXR5(JL,JK+1)+PMFLXS5(JL,JK+1).LT.0.0) THEN
              PDMFDP5(JL,JK)=-(PMFLXR5(JL,JK)+PMFLXS5(JL,JK)+
     &         PDMFUP5(JL,JK))
              PMFLXR5(JL,JK+1)=0.0
              PMFLXS5(JL,JK+1)=0.0
              PDPMEL5(JL,JK)  =0.0
            ENDIF   
          ENDIF
        ENDDO
      ENDDO
      DO JK=KTOPM2,KLEV
        DO JL=KIDIA,KFDIA
          IF(LDCUM(JL).AND.JK.GE.KCBOT(JL).AND.
     &     PQEN5(JL,JK).LT.0.8*PQSEN5(JL,JK)) THEN 
            ZRFL5=PMFLXR5(JL,JK)+PMFLXS5(JL,JK)
            IF(ZRFL5.GT.1.E-20) THEN
!jfm            ZDRFL15=ZCPECONS*MAX(0.,PQSEN5(JL,JK)-PQEN5(JL,JK))*ZCUCOV*
!jfm     1             (SQRT(PAPH5(JL,JK)/PAPH5(JL,KLEV+1))/5.09E-3*
!jfm     2             ZRFL5/ZCUCOV)**0.5777*
!jfm     3             (PAPH5(JL,JK+1)-PAPH5(JL,JK))
              IF ((PQSEN5(JL,JK)-PQEN5(JL,JK)).GT.0.) THEN
                Z1S5 = PQSEN5(JL,JK)-PQEN5(JL,JK)
              ELSE
                Z1S5 = 0.
              ENDIF   
              ZDRFL15=ZCPECONS*Z1S5*ZCUCOV*
     &         (SQRT(PAPH5(JL,JK)/PAPH5(JL,KLEV+1))/5.09E-3*
     &         ZRFL5/ZCUCOV)**0.5777*
     &         (PAPH5(JL,JK+1)-PAPH5(JL,JK))
              ZRNEW5=ZRFL5-ZDRFL15
!jfm            ZRMIN5=ZRFL5-ZCUCOV*MAX(0.,0.8*PQSEN5(JL,JK)-PQEN5(JL,JK))
!jfm     1            *ZCONS2*(PAPH5(JL,JK+1)-PAPH5(JL,JK))
!jfm            ZRNEW5=MAX(ZRNEW5,ZRMIN5)
!jfm            ZRFLN5=MAX(ZRNEW5,0.)
!jfm            ZDRFL5=MIN(0.,ZRFLN5-ZRFL5)
!jfm            ZDENOM5=1./MAX(1.E-20,PMFLXR5(JL,JK)+PMFLXS5(JL,JK))
              IF ((0.8*PQSEN5(JL,JK)-PQEN5(JL,JK)).GT.0.) THEN
                Z2S5 = 0.8*PQSEN5(JL,JK)-PQEN5(JL,JK)
              ELSE
                Z2S5 = 0.
              ENDIF      
              ZRMIN5=ZRFL5-ZCUCOV*Z2S5*ZCONS2*
     &         (PAPH5(JL,JK+1)-PAPH5(JL,JK))
              IF (ZRNEW5.LT.ZRMIN5) THEN
                ZRNEW5 = ZRMIN5
              ENDIF   
              IF (ZRNEW5.GT.0.) THEN
                ZRFLN5 = ZRNEW5
              ELSE
                ZRFLN5 = 0.
              ENDIF      
              IF ((ZRFLN5-ZRFL5).LT.0.) THEN
                ZDRFL5 = ZRFLN5-ZRFL5
              ELSE
                ZDRFL5 = 0.
              ENDIF   
              IF ((PMFLXR5(JL,JK)+PMFLXS5(JL,JK)).GT.1.E-20) THEN
                ZDENOM5 = 1./(PMFLXR5(JL,JK)+PMFLXS5(JL,JK))
              ELSE
                ZDENOM5 = 1.E+20
              ENDIF   
              IF (LPHYLIN) THEN
                ZALFAW5=0.5*(TANH(RLPAL1*(PTEN5(JL,JK)-RLPTRC))+1.)
              ELSE   
                ZALFAW5=FOEALFA(PTEN5(JL,JK))
              ENDIF   
              ZPDR5=ZALFAW5*PDMFDP5(JL,JK)
              ZPDS5=(1.-ZALFAW5)*PDMFDP5(JL,JK)
              PMFLXR5(JL,JK+1)=PMFLXR5(JL,JK)+ZPDR5
     &         +PDPMEL5(JL,JK)+ZDRFL5*PMFLXR5(JL,JK)*ZDENOM5
              PMFLXS5(JL,JK+1)=PMFLXS5(JL,JK)+ZPDS5
     &         -PDPMEL5(JL,JK)+ZDRFL5*PMFLXS5(JL,JK)*ZDENOM5
              PDMFUP5(JL,JK)=PDMFUP5(JL,JK)+ZDRFL5
            ELSE
              PMFLXR5(JL,JK+1)=0.0
              PMFLXS5(JL,JK+1)=0.0 
              PDMFDP5(JL,JK)=0.0
              PDPMEL5(JL,JK)=0.0
            ENDIF   
          ENDIF
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE CUFLXNTL
