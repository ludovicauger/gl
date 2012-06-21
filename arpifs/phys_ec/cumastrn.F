      SUBROUTINE CUMASTRN
     &  (  KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &  ,  KSTEP,    KSTART,   LDLAND,   PTSPHY
     &  ,  PTEN,     PQEN,     PUEN,     PVEN
     &  ,  PVERVEL,  PQSEN,    PQHFL,    PAHFS
     &  ,  PAP,      PAPH,     PGEO,     PGEOH    
     &  ,  PTENT,    PTENQ,    PTENU,    PTENV
     &  ,  LDCUM,    KTYPE,    KCBOT,    KCTOP
     &  ,  KBOTSC,   LDSC
     &  ,  PTU,      PQU,      PLU,      PLUDE
     &  ,  PENTH,    PMFLXR,   PMFLXS,   PRAIN
     &  ,  PMFU,     PMFD )     

!**** *CUMASTR*  MASTER ROUTINE FOR CUMULUS MASSFLUX-SCHEME

!     M.TIEDTKE      E.C.M.W.F.     1986/1987/1989


!     PURPOSE
!     -------

!          THIS ROUTINE COMPUTES THE PHYSICAL TENDENCIES OF THE
!     PROGNOSTIC VARIABLES T,Q,U AND V DUE TO CONVECTIVE PROCESSES.
!     PROCESSES CONSIDERED ARE: CONVECTIVE FLUXES, FORMATION OF
!     PRECIPITATION, EVAPORATION OF FALLING RAIN BELOW CLOUD BASE,
!     SATURATED CUMULUS DOWNDRAFTS.

!**   INTERFACE.
!     ----------

!          *CUMASTR* IS CALLED FROM *CUCALL*
!     THE ROUTINE TAKES ITS INPUT FROM THE LONG-TERM STORAGE
!     T,Q,U,V,PHI AND P AND MOISTURE TENDENCIES.
!     IT RETURNS ITS OUTPUT TO THE SAME SPACE
!      1.MODIFIED TENDENCIES OF MODEL VARIABLES
!      2.RATES OF CONVECTIVE PRECIPITATION
!        (USED IN SUBROUTINE SURF)
!      3.CLOUD BASE, CLOUD TOP AND PRECIP FOR RADIATION
!        (USED IN SUBROUTINE CLOUD)

!     METHOD
!     -------

!     PARAMETERIZATION IS DONE USING A MASSFLUX-SCHEME.
!        (1) DEFINE CONSTANTS AND PARAMETERS
!        (2) SPECIFY VALUES (T,Q,QS...) AT HALF LEVELS AND
!            INITIALIZE UPDRAFT- AND DOWNDRAFT-VALUES IN 'CUINI'
!        (3) CALCULATE CLOUD BASE IN 'CUBASE'
!            AND SPECIFY CLOUD BASE MASSFLUX FROM PBL MOISTURE BUDGET
!        (4) DO CLOUD ASCENT IN 'CUASC' IN ABSENCE OF DOWNDRAFTS
!        (5) DO DOWNDRAFT CALCULATIONS:
!              (A) DETERMINE VALUES AT LFS IN 'CUDLFS'
!              (B) DETERMINE MOIST DESCENT IN 'CUDDRAF'
!              (C) RECALCULATE CLOUD BASE MASSFLUX CONSIDERING THE
!                  EFFECT OF CU-DOWNDRAFTS
!        (6) DO FINAL CLOUD ASCENT IN 'CUASC'
!        (7) DO FINAL ADJUSMENTS TO CONVECTIVE FLUXES IN 'CUFLX',
!            DO EVAPORATION IN SUBCLOUD LAYER
!        (8) CALCULATE INCREMENTS OF T AND Q IN 'CUDTDQ'
!        (9) CALCULATE INCREMENTS OF U AND V IN 'CUDUDV'

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KSTEP*        CURRENT TIME STEP INDEX
!    *KSTART*       FIRST STEP OF MODEL

!     INPUT PARAMETERS (LOGICAL)

!    *LDLAND*       LAND SEA MASK (.TRUE. FOR LAND)

!     INPUT PARAMETERS (REAL)

!    *PTSPHY*       TIME STEP FOR THE PHYSICS                       S
!    *PTEN*         PROVISIONAL ENVIRONMENT TEMPERATURE (T+1)       K
!    *PQEN*         PROVISIONAL ENVIRONMENT SPEC. HUMIDITY (T+1)  KG/KG
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)       M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)       M/S
!    *PVERVEL*      VERTICAL VELOCITY                             PA/S
!    *PQSEN*        ENVIRONMENT SPEC. SATURATION HUMIDITY (T+1)   KG/KG
!    *PQHFL*        MOISTURE FLUX (EXCEPT FROM SNOW EVAP.)        KG/(SM2)
!    *PAHFS*        SENSIBLE HEAT FLUX                            W/M2
!    *PAP*          PROVISIONAL PRESSURE ON FULL LEVELS             PA
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS             PA
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                   M2/S2

!    UPDATED PARAMETERS (REAL):

!    *PTENT*        TEMPERATURE TENDENCY                           K/S
!    *PTENQ*        MOISTURE TENDENCY                             KG/(KG S)
!    *PTENU*        TENDENCY OF U-COMP. OF WIND                    M/S2
!    *PTENV*        TENDENCY OF V-COMP. OF WIND                    M/S2

!    OUTPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 
!    *LDSC*         FLAG: .TRUE. FOR SC-POINTS

!    OUTPUT PARAMETERS (INTEGER):

!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KCBOT*        CLOUD BASE LEVEL
!    *KCTOP*        CLOUD TOP LEVEL
!    *KBOTSC*       CLOUD BASE LEVEL FOR SC-CLOUDS

!    OUTPUT PARAMETERS (REAL):

!    *PTU*          TEMPERATURE IN UPDRAFTS                         K
!    *PQU*          SPEC. HUMIDITY IN UPDRAFTS                    KG/KG
!    *PLU*          LIQUID WATER CONTENT IN UPDRAFTS              KG/KG
!    *PLUDE*        DETRAINED LIQUID WATER                        KG/(M3*S)
!    *PENTH*        INCREMENT OF DRY STATIC ENERGY                 J/(KG*S)
!    *PMFLXR*       CONVECTIVE RAIN FLUX                          KG/(M2*S)
!    *PMFLXS*       CONVECTIVE SNOW FLUX                          KG/(M2*S)
!    *PRAIN*        TOTAL PRECIP. PRODUCED IN CONV. UPDRAFTS      KG/(M2*S)
!                   (NO EVAPORATION IN DOWNDRAFTS)
!    *PMFU*         MASSFLUX UPDRAFTS                             KG/(M2*S)
!    *PMFD*         MASSFLUX DOWNDRAFTS                           KG/(M2*S)

!     EXTERNALS.
!     ----------

!       CUINI:  INITIALIZES VALUES AT VERTICAL GRID USED IN CU-PARAMETR.
!       CUBASE: CLOUD BASE CALCULATION FOR PENETR.AND SHALLOW CONVECTION
!       CUASC:  CLOUD ASCENT FOR ENTRAINING PLUME
!       CUDLFS: DETERMINES VALUES AT LFS FOR DOWNDRAFTS
!       CUDDRAF:DOES MOIST DESCENT FOR CUMULUS DOWNDRAFTS
!       CUFLX:  FINAL ADJUSTMENTS TO CONVECTIVE FLUXES (ALSO IN PBL)
!       CUDQDT: UPDATES TENDENCIES FOR T AND Q
!       CUDUDV: UPDATES TENDENCIES FOR U AND V

!     SWITCHES.
!     --------

!          LMFPEN=.TRUE.   PENETRATIVE CONVECTION IS SWITCHED ON
!          LMFSCV=.TRUE.   SHALLOW CONVECTION IS SWITCHED ON
!          LMFMID=.TRUE.   MIDLEVEL CONVECTION IS SWITCHED ON
!          LMFDD=.TRUE.    CUMULUS DOWNDRAFTS SWITCHED ON
!          LMFDUDV=.TRUE.  CUMULUS FRICTION SWITCHED ON


!     MODEL PARAMETERS (DEFINED IN SUBROUTINE CUPARAM)
!     ------------------------------------------------
!     ENTRPEN    ENTRAINMENT RATE FOR PENETRATIVE CONVECTION
!     ENTRSCV    ENTRAINMENT RATE FOR SHALLOW CONVECTION
!     ENTRMID    ENTRAINMENT RATE FOR MIDLEVEL CONVECTION
!     ENTRDD     ENTRAINMENT RATE FOR CUMULUS DOWNDRAFTS
!     RMFCTOP    RELATIVE CLOUD MASSFLUX AT LEVEL ABOVE NONBUOYANCY LEVE
!     RMFCMAX    MAXIMUM MASSFLUX VALUE ALLOWED FOR
!     RMFCMIN    MINIMUM MASSFLUX VALUE (FOR SAFETY)
!     RMFDEPS    FRACTIONAL MASSFLUX FOR DOWNDRAFTS AT LFS
!     RPRCON     COEFFICIENT FOR CONVERSION FROM CLOUD WATER TO RAIN

!     REFERENCE.
!     ----------

!          PAPER ON MASSFLUX SCHEME (TIEDTKE,1989)

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,RCPD     ,RETV     ,RLVTT    ,
     &            RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE
      USE YOECUMF  , ONLY : ENTRPEN  ,ENTRSCV  ,LMFDD    ,LMFDUDV

      IMPLICIT LOGICAL (L)



      REAL     PTEN(KLON,KLEV),        PQEN(KLON,KLEV),
     &         PUEN(KLON,KLEV),        PVEN(KLON,KLEV),
     &         PTENT(KLON,KLEV),       PTENQ(KLON,KLEV),
     &         PTENU(KLON,KLEV),       PTENV(KLON,KLEV),
     &         PQSEN(KLON,KLEV),       PGEO(KLON,KLEV),
     &         PGEOH(KLON,KLEV+1),
     &         PAP(KLON,KLEV),         PAPH(KLON,KLEV+1),
     &         PVERVEL(KLON,KLEV),     PQHFL(KLON,KLEV+1),
     &         PAHFS(KLON,KLEV+1)
      REAL     PTU(KLON,KLEV),         PQU(KLON,KLEV),
     &         PLU(KLON,KLEV),         PLUDE(KLON,KLEV),
     &         PMFU(KLON,KLEV),        PMFD(KLON,KLEV),
     &         PENTH(KLON,KLEV),       PRAIN(KLON),
     &         PMFLXR(KLON,KLEV+1),    PMFLXS(KLON,KLEV+1)
      INTEGER  KCBOT(KLON),            KCTOP(KLON),
     &         KTYPE(KLON),            KBOTSC(KLON)
      LOGICAL  LDLAND(KLON),           LDCUM(KLON),
     &         LDSC(KLON)

      REAL     ZTENH(KLON,KLEV),       ZQENH(KLON,KLEV),
     &         ZQSENH(KLON,KLEV),
     &         ZTD(KLON,KLEV),         ZQD(KLON,KLEV),
     &         ZMFUS(KLON,KLEV),       ZMFDS(KLON,KLEV),
     &         ZMFUQ(KLON,KLEV),       ZMFDQ(KLON,KLEV),
     &         ZDMFUP(KLON,KLEV),      ZDMFDP(KLON,KLEV),
     &         ZMFUL(KLON,KLEV),       ZRFL(KLON),
     &         ZUU(KLON,KLEV),         ZVU(KLON,KLEV),
     &         ZUD(KLON,KLEV),         ZVD(KLON,KLEV)
      REAL     ZENTR(KLON),            ZHCBASE(KLON),
     &         ZMFUB(KLON),            ZMFUB1(KLON),
     &         ZDQPBL(KLON),           ZDQCV(KLON)
      REAL     ZSFL(KLON),             ZDPMEL(KLON,KLEV),
     &         ZLGLAC(KLON,KLEV)
      REAL     ZDHPBL(KLON)

      REAL     ZDMFEN(KLON,KLEV),      ZDMFDE(KLON,KLEV)  

      INTEGER  ILAB(KLON,KLEV),        IDTOP(KLON),
     &         ICTOP0(KLON),
     &          ILWMIN(KLON)
      LOGICAL  LLDDRAF(KLON)
      LOGICAL  LLO1

#include "fcttre.h"


!---------------------------------------------------------------------

!     1.           SPECIFY CONSTANTS AND PARAMETERS
!                  --------------------------------


      ZCONS2=1./(RG*PTSPHY)

!----------------------------------------------------------------------

!*    2.           INITIALIZE VALUES AT VERTICAL GRID POINTS IN 'CUINI'
!                  ---------------------------------------------------

      CALL CUININ
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , PTEN,     PQEN,     PQSEN,    PUEN,     PVEN
     &   , PVERVEL,  PGEO,     PAPH,     PAP
     &   , ILWMIN,   ILAB
     &   , ZTENH,    ZQENH,    ZQSENH,   PGEOH
     &   , PTU,      PQU,      ZTD,      ZQD
     &   , ZUU,      ZVU,      ZUD,      ZVD
     &   , PLU     )


!---------------------------------------------------------------------

!*    3.0          CLOUD BASE CALCULATIONS
!                  -----------------------


!*             (A) DETERMINE CLOUD BASE VALUES IN 'CUBASE'
!                  ---------------------------------------

      CALL CUBASEN
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , ZTENH,    ZQENH,    PGEOH,    PAPH
     &   , PTEN,     PQEN,     PGEO
     &   , PUEN,     PVEN
     &   , PTU,      PQU,      PLU,      ZUU,      ZVU
     &   , ILAB,     LDCUM,    LDSC,     KCBOT,    KBOTSC  )

!*             (B) DETERMINE TOTAL MOISTURE CONVERGENCE AND
!*                 THEN DECIDE ON TYPE OF CUMULUS CONVECTION
!                  -----------------------------------------

      JK=1
      DO JL=KIDIA,KFDIA
        ZDQCV(JL) =PTENQ(JL,JK)*(PAPH(JL,JK+1)-PAPH(JL,JK))
        ZDQPBL(JL)=0.0
        ZDHPBL(JL)=0.0
        IDTOP(JL)=0
      ENDDO
      DO JK=2,KLEV
        DO JL=KIDIA,KFDIA
          ZDQCV(JL)=ZDQCV(JL)+PTENQ(JL,JK)*(PAPH(JL,JK+1)-PAPH(JL,JK))
          IF(JK.GE.KCBOT(JL)) THEN
            ZDQPBL(JL)=ZDQPBL(JL)+PTENQ(JL,JK)
     &       *(PAPH(JL,JK+1)-PAPH(JL,JK))
            ZDHPBL(JL)=ZDHPBL(JL)+(RLVTT*PTENQ(JL,JK)+RCPD*PTENT(JL,JK))
     &       *(PAPH(JL,JK+1)-PAPH(JL,JK))
          ENDIF
        ENDDO
      ENDDO
      DO JL=KIDIA,KFDIA
        IF(ZDQCV(JL).GT.MAX(0.,-1.1*PQHFL(JL,KLEV+1)*RG)) THEN
          KTYPE(JL)=1
        ELSE
          KTYPE(JL)=2
        ENDIF
      ENDDO

!*             (C) DETERMINE MOISTURE SUPPLY FOR BOUNDARY LAYER
!*                 AND DETERMINE CLOUD BASE MASSFLUX IGNORING
!*                 THE EFFECTS OF DOWNDRAFTS AT THIS STAGE
!                  ------------------------------------------

!DIR$ IVDEP
!OCL NOVREC
      DO JL=KIDIA,KFDIA
        IKB=KCBOT(JL)
        ZQUMQE=PQU(JL,IKB)+PLU(JL,IKB)-ZQENH(JL,IKB)
        ZDQMIN=MAX(0.01*ZQENH(JL,IKB),1.E-10)
        IF(KTYPE(JL).EQ.1) THEN
          IF(ZDQPBL(JL).GT.0..AND.ZQUMQE.GT.ZDQMIN
     &     .AND.LDCUM(JL)) THEN
            ZMFUB(JL)=ZDQPBL(JL)/(RG*MAX(ZQUMQE,ZDQMIN))
          ELSE
            ZMFUB(JL)=0.01
            LDCUM(JL)=.FALSE.
          ENDIF
        ENDIF
        IF(KTYPE(JL).EQ.2) THEN
          ZDH=RCPD*(PTU(JL,IKB)-ZTENH(JL,IKB))+RLVTT*ZQUMQE
          ZDH=RG*MAX(ZDH,1.E5*ZDQMIN)        
          IF(ZDHPBL(JL).GT.0..AND.LDCUM(JL)) THEN
            ZMFUB(JL)=ZDHPBL(JL)/ZDH          
          ELSE
            ZMFUB(JL)=0.01
            LDCUM(JL)=.FALSE.
          ENDIF
        ENDIF
        ZMFMAX=(PAPH(JL,IKB)-PAPH(JL,IKB-1))*ZCONS2
        ZMFUB(JL)=MIN(ZMFUB(JL),ZMFMAX)
        IF(KTYPE(JL).EQ.1) THEN
          ZENTR(JL)=ENTRPEN
        ELSE
          ZENTR(JL)=ENTRSCV
        ENDIF
      ENDDO


!-----------------------------------------------------------------------

!*    4.0          DETERMINE CLOUD ASCENT FOR ENTRAINING PLUME
!                  -------------------------------------------



!*             (A) ESTIMATE CLOUD HEIGHT FOR ENTRAINMENT/DETRAINMENT
!*                 CALCULATIONS IN CUASC (MAX.POSSIBLE CLOUD HEIGHT
!*                 FOR NON-ENTRAINING PLUME, FOLLOWING A.-S.,1974)
!                  -------------------------------------------------

!DIR$ IVDEP
!OCL NOVREC
      DO JL=KIDIA,KFDIA
        IKB=KCBOT(JL)
        ZHCBASE(JL)=RCPD*PTU(JL,IKB)+PGEOH(JL,IKB)+RLVTT*PQU(JL,IKB)
        ICTOP0(JL)=KCBOT(JL)-1
      ENDDO
      DO JK=KLEV-1,3,-1
!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZALFAW=FOEALFA(ZTENH(JL,JK))
          ZALV=FOELHM(ZTENH(JL,JK))
          ZQALV=1./ZALV
          ZC5LDCP=ZALFAW*R5ALVCP+(1.-ZALFAW)*R5ALSCP
          ZC4LES=ZALFAW*R4LES+(1.-ZALFAW)*R4IES
          ZHSAT=RCPD*ZTENH(JL,JK)+PGEOH(JL,JK)+ZALV*ZQSENH(JL,JK)
          ZGAM=ZC5LDCP*ZQSENH(JL,JK)/
     &     ((1.-RETV  *ZQSENH(JL,JK))*(ZTENH(JL,JK)-ZC4LES)**2)
          ZZZ=RCPD*ZTENH(JL,JK)*0.608
          ZHHAT=ZHSAT-(ZZZ+ZGAM*ZZZ)/(1.+ZGAM*ZZZ*ZQALV)*
     &     MAX(ZQSENH(JL,JK)-ZQENH(JL,JK),0.)
          IF(JK.LT.ICTOP0(JL).AND.ZHCBASE(JL).GT.ZHHAT) ICTOP0(JL)=JK
        ENDDO
      ENDDO

!*             (B) DO ASCENT IN 'CUASC'IN ABSENCE OF DOWNDRAFTS
!                  --------------------------------------------

      CALL CUASCN
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , PTSPHY
     &   , ZTENH,    ZQENH,    PUEN,     PVEN
     &   , PTEN,     PQEN,     PQSEN
     &   , PGEO,     PGEOH,    PAP,      PAPH
     &   , PTENQ,    PVERVEL,  ILWMIN
     &   , LDLAND,   LDCUM,    KTYPE,    ILAB
     &   , PTU,      PQU,      PLU,      ZUU,      ZVU
     &   , PMFU,     ZMFUB,    ZENTR,    ZLGLAC
     &   , ZMFUS,    ZMFUQ,    ZMFUL,    PLUDE,    ZDMFUP
     &   , ZDMFEN
     &   , KCBOT,    KCTOP,    ICTOP0 )


!*         (C) CHECK CLOUD DEPTH AND CHANGE ENTRAINMENT RATE ACCORDINGLY
!              CALCULATE PRECIPITATION RATE (FOR DOWNDRAFT CALCULATION)
!              -----------------------------------------------------


!DIR$ IVDEP
!OCL NOVREC
      DO JL=KIDIA,KFDIA
        ZPBMPT=PAPH(JL,KCBOT(JL))-PAPH(JL,KCTOP(JL))
        IF(LDCUM(JL).AND.KTYPE(JL).EQ.1.AND.ZPBMPT.LT.2.E4) KTYPE(JL)=2
        IF(LDCUM(JL)) ICTOP0(JL)=KCTOP(JL)
        IF(KTYPE(JL).EQ.2) ZENTR(JL)=ENTRSCV
        ZRFL(JL)=ZDMFUP(JL,1)
      ENDDO
      DO JK=2,KLEV
        DO JL=KIDIA,KFDIA
          ZRFL(JL)=ZRFL(JL)+ZDMFUP(JL,JK)
        ENDDO
      ENDDO
      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          PMFD(JL,JK)=0.
          ZMFDS(JL,JK)=0.
          ZMFDQ(JL,JK)=0.
          ZDMFDP(JL,JK)=0.
          ZDPMEL(JL,JK)=0.
        ENDDO
      ENDDO


!-----------------------------------------------------------------------

!*    5.0          CUMULUS DOWNDRAFT CALCULATIONS
!                  ------------------------------



      IF(LMFDD) THEN

!*             (A) DETERMINE LFS IN 'CUDLFS'
!                  -------------------------

        CALL CUDLFSN
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , KCBOT,    KCTOP,    LDLAND,   LDCUM 
     &   , ZTENH,    ZQENH,    PUEN,     PVEN
     &   , PTEN,     PQSEN,    PGEO
     &   , PGEOH,    PAPH,     PTU,      PQU,      PLU     
     &   , ZUU,      ZVU,      ZMFUB,    ZRFL
     &   , ZTD,      ZQD,      ZUD,      ZVD
     &   , PMFD,     ZMFDS,    ZMFDQ,    ZDMFDP
     &   , IDTOP,    LLDDRAF )

!*            (B)  DETERMINE DOWNDRAFT T,Q AND FLUXES IN 'CUDDRAF'
!                  -----------------------------------------------

        CALL CUDDRAFN
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , LLDDRAF
     &   , ZTENH,    ZQENH,    PUEN,     PVEN
     &   , PGEO,     PGEOH,    PAPH,     ZRFL
     &   , ZTD,      ZQD,      ZUD,      ZVD,      PMFU
     &   , PMFD,     ZMFDS,    ZMFDQ,    ZDMFDP 
     &   , ZDMFDE    )

!*            (C)  RECALCULATE CONVECTIVE FLUXES DUE TO EFFECT OF
!                  DOWNDRAFTS ON BOUNDARY LAYER MOISTURE BUDGET
!                  --------------------------------------------

!DIR$ IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LLDDRAF(JL)) THEN
            IKB=KCBOT(JL)
            IF(PMFD(JL,IKB).LT.0.) THEN
              ZEPS=-pmfd(jl,ikb)/max(zmfub(jl),1.e-10)
            ELSE
              ZEPS=0.
            ENDIF
            ZQUMQE=PQU(JL,IKB)+PLU(JL,IKB)-
     &      ZEPS*ZQD(JL,IKB)-(1.-ZEPS)*ZQENH(JL,IKB)
            ZDQMIN=MAX(0.01*ZQENH(JL,IKB),1.E-10)
            ZMFMAX=(PAPH(JL,IKB)-PAPH(JL,IKB-1))*ZCONS2
            IF(KTYPE(JL).EQ.1) THEN
              IF(ZDQPBL(JL).GT.0..AND.ZQUMQE.GT.ZDQMIN
     &         .AND.LDCUM(JL).AND.ZMFUB(JL).LT.ZMFMAX) THEN
                ZMFUB1(JL)=ZDQPBL(JL)/(RG*MAX(ZQUMQE,ZDQMIN))
              ELSE
                ZMFUB1(JL)=ZMFUB(JL)
              ENDIF
            ENDIF
            IF(KTYPE(JL).EQ.2) THEN
              ZDH=RCPD*(PTU(JL,IKB)-ZEPS*ZTD(JL,IKB)-
     &         (1.-ZEPS)*ZTENH(JL,IKB))+RLVTT*ZQUMQE
              ZDH=RG*MAX(ZDH,1.E5*ZDQMIN)
              IF(ZDHPBL(JL).GT.0..AND.LDCUM(JL)) THEN
                ZMFUB1(JL)=ZDHPBL(JL)/ZDH
              ELSE
                ZMFUB1(JL)=ZMFUB(JL)
              ENDIF
            ENDIF
            if(ktype(jl).eq.3) then
              zmfub1(jl)=zmfub(jl)
            endif
            IF(.NOT.((KTYPE(JL).EQ.1.OR.KTYPE(JL).EQ.2).AND.
     &          ABS(ZMFUB1(JL)-ZMFUB(JL)).LT.0.2*ZMFUB(JL))) THEN
              ZMFUB1(JL)=ZMFUB(JL)
            ENDIF
          ENDIF
        ENDDO
        DO JK=1,KLEV
          DO JL=KIDIA,KFDIA
            IF(LLDDRAF(JL)) THEN
              ZFAC=ZMFUB1(JL)/MAX(ZMFUB(JL),1.E-10)
              PMFD(JL,JK)=PMFD(JL,JK)*ZFAC
              ZMFDS(JL,JK)=ZMFDS(JL,JK)*ZFAC
              ZMFDQ(JL,JK)=ZMFDQ(JL,JK)*ZFAC
              ZDMFDP(JL,JK)=ZDMFDP(JL,JK)*ZFAC
            ENDIF
          ENDDO
        ENDDO

        DO JK=2,KLEV-1
          DO JL=KIDIA,KFDIA
            ZUU(JL,JK)=PUEN(JL,JK-1)
          ENDDO
        ENDDO

        DO JL=KIDIA,KFDIA
          IF(LLDDRAF(JL)) ZMFUB(JL)=ZMFUB1(JL)
        ENDDO

      ENDIF


!-----------------------------------------------------------------------

!*    6.0          DETERMINE FINAL CLOUD ASCENT FOR ENTRAINING PLUME
!*                 FOR PENETRATIVE CONVECTION (TYPE=1),
!*                 FOR SHALLOW TO MEDIUM CONVECTION (TYPE=2)
!*                 AND FOR MID-LEVEL CONVECTION (TYPE=3).
!                  -------------------------------------------------

      CALL CUASCN
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , PTSPHY
     &   , ZTENH,    ZQENH,    PUEN,     PVEN
     &   , PTEN,     PQEN,     PQSEN
     &   , PGEO,     PGEOH,    PAP,      PAPH
     &   , PTENQ,    PVERVEL,  ILWMIN
     &   , LDLAND,   LDCUM,    KTYPE,    ILAB
     &   , PTU,      PQU,      PLU,      ZUU,      ZVU
     &   , PMFU,     ZMFUB,    ZENTR,    ZLGLAC
     &   , ZMFUS,    ZMFUQ,    ZMFUL,    PLUDE,    ZDMFUP
     &   , ZDMFEN
     &   , KCBOT,    KCTOP,    ICTOP0 )


!-----------------------------------------------------------------------

!*    7.0          DETERMINE FINAL CONVECTIVE FLUXES IN 'CUFLX'
!                  ------------------------------------------

      CALL CUFLXN
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , PTSPHY
     &   , PTEN,     PQEN,     PQSEN,    ZTENH,    ZQENH
     &   , PAPH,     PAP,      PGEOH,    LDLAND,   LDCUM
     &   , KCBOT,    KCTOP,    IDTOP,    ITOPM2
     &   , KTYPE,    LLDDRAF
     &   , PMFU,     PMFD,     ZMFUS,    ZMFDS
     &   , ZMFUQ,    ZMFDQ,    ZMFUL,    PLUDE
     &   , ZDMFUP,   ZDMFDP,   ZDPMEL,   ZLGLAC     
     &   , PMFLXR,   PMFLXS,   PRAIN )


!----------------------------------------------------------------------

!*    8.0          UPDATE TENDENCIES FOR T AND Q IN SUBROUTINE CUDTDQ
!                  --------------------------------------------------

      CALL CUDTDQN
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , ITOPM2,   KTYPE,    LDLAND,   LDCUM,    PTSPHY
     &   , PAPH,     PTEN,     ZLGLAC,   PLUDE
     &   , ZMFUS,    ZMFDS,    ZMFUQ,    ZMFDQ
     &   , ZMFUL,    ZDMFUP,   ZDMFDP,   ZDPMEL
     &   , PTENT,    PTENQ,    PENTH )


!----------------------------------------------------------------------

!*    9.0          UPDATE TENDENCIES FOR U AND V IN SUBROUTINE CUDUDV
!                  --------------------------------------------------

      IF(LMFDUDV) THEN
        CALL CUDUDV
     &   ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV
     &   , ITOPM2,   KTYPE,    KCBOT,    LDCUM,    PAPH
     &   , PUEN,     PVEN,     PMFU,     PMFD 
     &   , ZUU,      ZUD,      ZVU,      ZVD
     &   , PTENU,    PTENV     )
      ENDIF



      RETURN
      END SUBROUTINE CUMASTRN
