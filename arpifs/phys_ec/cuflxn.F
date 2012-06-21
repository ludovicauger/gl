#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE CUFLXN
     &  (  KIDIA,    KFDIA,    KLON,     KTDIA,   KLEV
     &  ,  PTSPHY
     &  ,  PTEN,     PQEN,     PQSEN,    PTENH,    PQENH
     &  ,  PAPH,     PAP,      PGEOH,    LDLAND,   LDCUM
     &  ,  KCBOT,    KCTOP,    KDTOP,    KTOPM2
     &  ,  KTYPE,    LDDRAF
     &  ,  PMFU,     PMFD,     PMFUS,    PMFDS
     &  ,  PMFUQ,    PMFDQ,    PMFUL,    PLUDE
     &  ,  PDMFUP,   PDMFDP,   PDPMEL,   PLGLAC   
     &  ,  PMFLXR,   PMFLXS,   PRAIN )

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!          PURPOSE
!          -------

!          THIS ROUTINE DOES THE FINAL CALCULATION OF CONVECTIVE
!          FLUXES IN THE CLOUD LAYER AND IN THE SUBCLOUD LAYER

!          INTERFACE
!          ---------
!          THIS ROUTINE IS CALLED FROM *CUMASTR*.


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


      REAL     PTEN(KLON,KLEV),        PTENH(KLON,KLEV),
     &         PQEN(KLON,KLEV),        PQSEN(KLON,KLEV),
     &         PQENH(KLON,KLEV),       PAP(KLON,KLEV),
     &         PAPH(KLON,KLEV+1),      PGEOH(KLON,KLEV+1),
     &         PLGLAC(KLON,KLEV)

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
        PRAIN(JL)=0.
        ITOP=MIN(ITOP,KCTOP(JL))
        IF(.NOT.LDCUM(JL).OR.KDTOP(JL).LT.KCTOP(JL)) LDDRAF(JL)=.FALSE.
        IF(.NOT.LDCUM(JL)) KTYPE(JL)=0
      ENDDO
!     KTOPM2=ITOP-2
!     if (ktopm2.lt.2) ktopm2=2 

!GM   fix to get identical results for different nproma (and nproca)
      ktopm2=2

      DO JK=KTOPM2,KLEV
!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDCUM(JL).AND.JK.GE.KCTOP(JL)-1) THEN
            PMFUS(JL,JK)=PMFUS(JL,JK)-PMFU(JL,JK)*
     &       (RCPD*PTENH(JL,JK)+PGEOH(JL,JK))
            PMFUQ(JL,JK)=PMFUQ(JL,JK)-PMFU(JL,JK)*PQENH(JL,JK)
            PLGLAC(JL,JK)=PMFU(JL,JK)*PLGLAC(JL,JK)
            IF(LDDRAF(JL).AND.JK.GE.KDTOP(JL)) THEN
              PMFDS(JL,JK)=PMFDS(JL,JK)-PMFD(JL,JK)*
     &         (RCPD*PTENH(JL,JK)+PGEOH(JL,JK))
              PMFDQ(JL,JK)=PMFDQ(JL,JK)-PMFD(JL,JK)*PQENH(JL,JK)
            ELSE
              PMFD(JL,JK)=0.
              PMFDS(JL,JK)=0.
              PMFDQ(JL,JK)=0.
              PDMFDP(JL,JK-1)=0.
            ENDIF
          ELSE
            PMFU(JL,JK)=0.
            PMFD(JL,JK)=0.
            PMFUS(JL,JK)=0.
            PMFDS(JL,JK)=0.
            PMFUQ(JL,JK)=0.
            PMFDQ(JL,JK)=0.
            PMFUL(JL,JK)=0.
            PLGLAC(JL,JK)=0.
            PDMFUP(JL,JK-1)=0.
            PDMFDP(JL,JK-1)=0.
            PLUDE(JL,JK-1)=0.
          ENDIF
        ENDDO
      ENDDO
!DIR$ IVDEP
!OCL NOVREC
      DO JL=KIDIA,KFDIA
        IF(LDCUM(JL)) THEN
          IKB=KCBOT(JL)
          IK=IKB+1
          ZZP=((PAPH(JL,KLEV+1)-PAPH(JL,IK))/
     &     (PAPH(JL,KLEV+1)-PAPH(JL,IKB)))
          IF(KTYPE(JL).EQ.3) THEN
            ZZP=ZZP**2
          ENDIF
          PMFU(JL,IK)=PMFU(JL,IKB)*ZZP
          IF (LPHYLIN) THEN
            ZTARG=PTENH(JL,IKB)
            ZOEALFA=0.5*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.)
            ZOELHM=ZOEALFA*RLVTT+(1.-ZOEALFA)*RLSTT
            PMFUS(JL,IK)=(PMFUS(JL,IKB)-
     &         ZOELHM               *PMFUL(JL,IKB))*ZZP
          ELSE
            PMFUS(JL,IK)=(PMFUS(JL,IKB)-
     &         FOELHM(PTENH(JL,IKB))*PMFUL(JL,IKB))*ZZP
          ENDIF
          PMFUQ(JL,IK)=(PMFUQ(JL,IKB)+PMFUL(JL,IKB))*ZZP
          PMFUL(JL,IK)=0.
        ENDIF
      ENDDO
      DO JK=KTOPM2,KLEV
!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDCUM(JL).AND.JK.GT.KCBOT(JL)+1) THEN
            IKB=KCBOT(JL)+1
            ZZP=((PAPH(JL,KLEV+1)-PAPH(JL,JK))/
     &       (PAPH(JL,KLEV+1)-PAPH(JL,IKB)))
            IF(KTYPE(JL).EQ.3) THEN
              ZZP=ZZP**2
            ENDIF
            PMFU(JL,JK)=PMFU(JL,IKB)*ZZP
            PMFUS(JL,JK)=PMFUS(JL,IKB)*ZZP
            PMFUQ(JL,JK)=PMFUQ(JL,IKB)*ZZP
            PMFUL(JL,JK)=0.
            IF(LDDRAF(JL).AND.PMFD(JL,IKB+1).EQ.0.) THEN
              PMFD(JL,JK)=PMFD(JL,IKB)*ZZP
              PMFDS(JL,JK)=PMFDS(JL,IKB)*ZZP
              PMFDQ(JL,JK)=PMFDQ(JL,IKB)*ZZP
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
            PRAIN(JL)=PRAIN(JL)+PDMFUP(JL,JK)
            IF(PMFLXS(JL,JK).GT.0..AND.PTEN(JL,JK).GT.RTT) THEN
              ZCONS1=ZCONS1A*(1.+0.5*(PTEN(JL,JK)-RTT))
              ZFAC=ZCONS1*(PAPH(JL,JK+1)-PAPH(JL,JK))
              ZSNMLT=MIN(PMFLXS(JL,JK),ZFAC*(PTEN(JL,JK)-RTT))
              PDPMEL(JL,JK)=ZSNMLT
              IF (LPHYLIN) THEN
                ZTARG=PTEN(JL,JK)-ZSNMLT/ZFAC
                ZOEALFA=0.5*(TANH(RLPAL1*(ZTARG-RLPTRC))+1.)
                ZFOEEWL=R2ES*EXP(R3LES*(ZTARG-RTT)/(ZTARG-R4LES))
                ZFOEEWI=R2ES*EXP(R3IES*(ZTARG-RTT)/(ZTARG-R4IES)) 
                ZOEEWM=ZOEALFA*ZFOEEWL + (1.-ZOEALFA)*ZFOEEWI
                PQSEN(JL,JK)=ZOEEWM                         /PAP(JL,JK)
              ELSE
                PQSEN(JL,JK)=FOEEWM(PTEN(JL,JK)-ZSNMLT/ZFAC)/PAP(JL,JK)
              ENDIF
            ENDIF
            IF (LPHYLIN) THEN
              ZALFAW=0.5*(TANH(RLPAL1*(PTEN(JL,JK)-RLPTRC))+1.)
            ELSE   
              ZALFAW=FOEALFA(PTEN(JL,JK))
            ENDIF   
            PMFLXR(JL,JK+1)=PMFLXR(JL,JK)+ZALFAW*
     &       (PDMFUP(JL,JK)+PDMFDP(JL,JK))+PDPMEL(JL,JK)
            PMFLXS(JL,JK+1)=PMFLXS(JL,JK)+(1.-ZALFAW)*
     &       (PDMFUP(JL,JK)+PDMFDP(JL,JK))-PDPMEL(JL,JK)
            IF(PMFLXR(JL,JK+1)+PMFLXS(JL,JK+1).LT.0.0) THEN
              PDMFDP(JL,JK)=-(PMFLXR(JL,JK)+PMFLXS(JL,JK)+PDMFUP(JL,JK))
              PMFLXR(JL,JK+1)=0.0
              PMFLXS(JL,JK+1)=0.0
              PDPMEL(JL,JK)  =0.0
            ENDIF   
          ENDIF
        ENDDO
      ENDDO
      DO JK=KTOPM2,KLEV
        DO JL=KIDIA,KFDIA
          IF(LDCUM(JL).AND.JK.GE.KCBOT(JL).AND.
     &     PQEN(JL,JK).LT.0.8*PQSEN(JL,JK)) THEN 
            ZRFL=PMFLXR(JL,JK)+PMFLXS(JL,JK)
            IF(ZRFL.GT.1.E-20) THEN
              ZDRFL1=ZCPECONS*MAX(0.,PQSEN(JL,JK)-PQEN(JL,JK))*ZCUCOV*
     &         (SQRT(PAPH(JL,JK)/PAPH(JL,KLEV+1))/5.09E-3*
     &         ZRFL/ZCUCOV)**0.5777*
     &         (PAPH(JL,JK+1)-PAPH(JL,JK))
              ZRNEW=ZRFL-ZDRFL1
              ZRMIN=ZRFL-ZCUCOV*MAX(0.,0.8*PQSEN(JL,JK)-PQEN(JL,JK))
     &         *ZCONS2*(PAPH(JL,JK+1)-PAPH(JL,JK))
              ZRNEW=MAX(ZRNEW,ZRMIN)
              ZRFLN=MAX(ZRNEW,0.)
              ZDRFL=MIN(0.,ZRFLN-ZRFL)
              ZDENOM=1./MAX(1.E-20,PMFLXR(JL,JK)+PMFLXS(JL,JK))
              IF (LPHYLIN) THEN
                ZALFAW=0.5*(TANH(RLPAL1*(PTEN(JL,JK)-RLPTRC))+1.)
              ELSE   
                ZALFAW=FOEALFA(PTEN(JL,JK))
              ENDIF   
              ZPDR=ZALFAW*PDMFDP(JL,JK)
              ZPDS=(1.-ZALFAW)*PDMFDP(JL,JK)
              PMFLXR(JL,JK+1)=PMFLXR(JL,JK)+ZPDR
     &         +PDPMEL(JL,JK)+ZDRFL*PMFLXR(JL,JK)*ZDENOM
              PMFLXS(JL,JK+1)=PMFLXS(JL,JK)+ZPDS
     &         -PDPMEL(JL,JK)+ZDRFL*PMFLXS(JL,JK)*ZDENOM
              PDMFUP(JL,JK)=PDMFUP(JL,JK)+ZDRFL
            ELSE
              PMFLXR(JL,JK+1)=0.0
              PMFLXS(JL,JK+1)=0.0 
              PDMFDP(JL,JK)=0.0
              PDPMEL(JL,JK)=0.0
            ENDIF   
          ENDIF
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE CUFLXN
