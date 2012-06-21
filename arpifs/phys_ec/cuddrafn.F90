SUBROUTINE CUDDRAFN &
   &( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
   &, LDDRAF &
   &, PTENH,    PQENH,    PUEN,     PVEN &
   &, PGEO,     PGEOH,    PAPH,     PRFL &
   &, PTD,      PQD,      PUD,      PVD,      PMFU &
   &, PMFD,     PMFDS,    PMFDQ,    PDMFDP &
   &, PDMFDE,   pmfdde_rate )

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
!    *PGEO*         GEOPOTENTIAL                                  M2/S2
!    *PGEOH*        GEOPOTENTIAL ON HALF LEVELS                  M2/S2
!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS           PA
!    *PMFU*         MASSFLUX UPDRAFTS                           KG/(M2*S)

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


#include "tsmbkind.h"

USE YOMCST   , ONLY : RG       ,RD       ,RCPD     ,RETV
USE YOECUMF  , ONLY : ENTRDD   ,RMFCMIN  ,LMFDUDV


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA




REAL_B ::     PTENH(KLON,KLEV),       PQENH(KLON,KLEV),&
         &PUEN(KLON,KLEV),        PVEN(KLON,KLEV),&
         &PGEOH(KLON,KLEV+1),     PAPH(KLON,KLEV+1),&
         &PGEO(KLON,KLEV),        PMFU(KLON,KLEV)
REAL_B ::     PDMFDE(KLON,KLEV)

REAL_B ::     PTD(KLON,KLEV),         PQD(KLON,KLEV),&
         &PUD(KLON,KLEV),         PVD(KLON,KLEV),&
         &PMFD(KLON,KLEV),        PMFDS(KLON,KLEV),&
         &PMFDQ(KLON,KLEV),       PDMFDP(KLON,KLEV),&
         &PRFL(KLON)
LOGICAL  LDDRAF(KLON)

REAL_B ::     ZDMFEN(KLON),           ZDMFDE(KLON),&
         &ZCOND(KLON),            ZOENTR(KLON),&
         &ZBUOY(KLON)
REAL_B ::     ZPH(KLON)
LOGICAL  LLO2(KLON)
LOGICAL  LLO1

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICALL, IK, IS, ITOPDE, JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZBUO, ZBUOYZ, ZDMFDP, ZDZ, ZENTR, ZMFDQK,&
          &ZMFDSK, ZMFDUK, ZMFDVK, ZQDDE, ZQEEN, ZRAIN, &
          &ZSDDE, ZSEEN, ZZENTR

!     LOCAL 3D DIAGNOSTICS FOR ERA40
REAL_B :: pmfdde_rate(klon,klev)     ! DD detrainmnet rate
REAL_B :: zrho                       ! density
REAL_B :: zdelz                      ! layer thickness


!----------------------------------------------------------------------

!     1.           CALCULATE MOIST DESCENT FOR CUMULUS DOWNDRAFT BY
!                     (A) CALCULATING ENTRAINMENT/DETRAINMENT RATES, 
!                         INCLUDING ORGANIZED ENTRAINMENT DEPENDENT ON
!                         NEGATIVE BUOYANCY AND ASSUMING
!                         LINEAR DECREASE OF MASSFLUX IN PBL
!                     (B) DOING MOIST DESCENT - EVAPORATIVE COOLING
!                         AND MOISTENING IS CALCULATED IN *CUADJTQ*
!                     (C) CHECKING FOR NEGATIVE BUOYANCY AND
!                         SPECIFYING FINAL T,Q,U,V AND DOWNWARD FLUXES
!                    -------------------------------------------------

DO JL=KIDIA,KFDIA
  ZOENTR(JL)=_ZERO_
  ZBUOY(JL)=_ZERO_
  ZDMFEN(JL)=_ZERO_
  ZDMFDE(JL)=_ZERO_
  PDMFDE(JL,:)=_ZERO_
ENDDO

DO JK=3,KLEV
  IS=0
  DO JL=KIDIA,KFDIA
    ZPH(JL)=PAPH(JL,JK)
    LLO2(JL)=LDDRAF(JL).AND.PMFD(JL,JK-1) < _ZERO_
    IF(LLO2(JL)) THEN
      IS=IS+1
    ENDIF
  ENDDO
  IF(IS == 0) CYCLE

  DO JL=KIDIA,KFDIA
    IF(LLO2(JL)) THEN
      ZENTR=ENTRDD*PMFD(JL,JK-1)*RD*PTENH(JL,JK-1)/&
       &(RG*PAPH(JL,JK-1))*(PAPH(JL,JK)-PAPH(JL,JK-1))
      ZDMFEN(JL)=ZENTR
      ZDMFDE(JL)=ZENTR
    ENDIF
  ENDDO

  IF(KLEV == 60.OR.KLEV == 40) THEN
    ITOPDE=KLEV-6
  ELSE
    ITOPDE=KLEV-2
  ENDIF

  IF(JK > ITOPDE) THEN
    DO JL=KIDIA,KFDIA
      IF(LLO2(JL)) THEN
        ZDMFEN(JL)=_ZERO_
        ZDMFDE(JL)=PMFD(JL,ITOPDE)*&
         &(PAPH(JL,JK)-PAPH(JL,JK-1))/&
         &(PAPH(JL,KLEV+1)-PAPH(JL,ITOPDE))
      ENDIF
    ENDDO
  ENDIF

  IF(JK <= ITOPDE) THEN
    DO JL=KIDIA,KFDIA
      IF(LLO2(JL)) THEN
        ZDZ=-(PGEOH(JL,JK-1)-PGEOH(JL,JK))/RG
        ZZENTR=ZOENTR(JL)*ZDZ*PMFD(JL,JK-1)
        ZDMFEN(JL)=ZDMFEN(JL)+ZZENTR
        ZDMFEN(JL)=MAX(ZDMFEN(JL),0.3_JPRB*PMFD(JL,JK-1))
        ZDMFEN(JL)=MAX(ZDMFEN(JL),-0.75_JPRB*PMFU(JL,JK)-&
         &(PMFD(JL,JK-1)-ZDMFDE(JL)))
        ZDMFEN(JL)=MIN(ZDMFEN(JL),_ZERO_)
      ENDIF

      PDMFDE(JL,JK)=ZDMFEN(JL)-ZDMFDE(JL)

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
      PQD(JL,JK)=ZMFDQK*(_ONE_/MIN(-RMFCMIN,PMFD(JL,JK)))
      PTD(JL,JK)=(ZMFDSK*(_ONE_/MIN(-RMFCMIN,PMFD(JL,JK)))-PGEOH(JL,JK))/RCPD
      PTD(JL,JK)=MIN(400._JPRB,PTD(JL,JK))
      PTD(JL,JK)=MAX(100._JPRB,PTD(JL,JK))
      ZCOND(JL)=PQD(JL,JK)
    ENDIF
  ENDDO

  IK=JK
  ICALL=2
  CALL CUADJTQ &
   &( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV &
   &, IK &
   &, ZPH,      PTD,      PQD,      LLO2,     ICALL )

  DO JL=KIDIA,KFDIA
    IF(LLO2(JL)) THEN
      ZCOND(JL)=ZCOND(JL)-PQD(JL,JK)
      ZBUO=PTD(JL,JK)*(_ONE_+RETV  *PQD(JL,JK))-&
       &PTENH(JL,JK)*(_ONE_+RETV  *PQENH(JL,JK))
      IF(PRFL(JL) > _ZERO_.AND.PMFU(JL,JK) > _ZERO_) THEN
        ZRAIN=PRFL(JL)/PMFU(JL,JK)
        ZBUO=ZBUO-PTD(JL,JK)*ZRAIN
      ENDIF
      IF(ZBUO >= _ZERO_.OR.PRFL(JL) <= (PMFD(JL,JK)*ZCOND(JL))) THEN
        PMFD(JL,JK)=_ZERO_
        ZBUO=_ZERO_
      ENDIF
      PMFDS(JL,JK)=(RCPD*PTD(JL,JK)+PGEOH(JL,JK))*PMFD(JL,JK)
      PMFDQ(JL,JK)=PQD(JL,JK)*PMFD(JL,JK)
      ZDMFDP=-PMFD(JL,JK)*ZCOND(JL)
      PDMFDP(JL,JK-1)=ZDMFDP
      PRFL(JL)=PRFL(JL)+ZDMFDP

! COMPUTE ORGANIZED ENTRAINMENT FOR USE AT NEXT LEVEL

      ZBUOYZ=ZBUO/PTENH(JL,JK)
      ZBUOYZ=MIN(ZBUOYZ,_ZERO_)
      ZDZ=-(PGEO(JL,JK-1)-PGEO(JL,JK))
      ZBUOY(JL)=ZBUOY(JL)+ZBUOYZ*ZDZ
      ZOENTR(JL)=RG*ZBUOYZ*_HALF_/(_ONE_+ZBUOY(JL))
    ENDIF
  
! calculate downdraught detrainment rates

  if (jk < klev ) then
  
! calculate downdraught detrainment rate for level jk-1

   if ( abs(pmfd(jl,jk-1)) > _ZERO_ )then
    zrho=paph(jl,jk-1)/(rd*PTENH(JL,JK-1))
    zdelz=(PAPH(JL,JK)-PAPH(JL,JK-1))/(rg*zrho)
    pmfdde_rate(jl,jk-1)=ZDMFDE(JL)/(pmfd(jl,jk-1)*zdelz)
   end if
   
  else

! calculate downdraught detrainmnet rate for level jk-1
! and level jk (assuming zero mass lfux at surface)

   if ( abs(pmfd(jl,jk-1)) > _ZERO_ )then
    zrho=paph(jl,jk-1)/(rd*PTENH(JL,JK-1))
    zdelz=(PAPH(JL,JK)-PAPH(JL,JK-1))/(rg*zrho)
    pmfdde_rate(jl,jk-1)=ZDMFDE(JL)/(pmfd(jl,jk-1)*zdelz)
   end if
   
   if ( abs(pmfd(jl,jk)) > _ZERO_ )then
    zrho=paph(jl,jk)/(rd*PTENH(JL,JK))
    zdelz=(PAPH(JL,JK+1)-PAPH(JL,JK))/(rg*zrho)
    pmfdde_rate(jl,jk)=_ONE_ / zdelz
   end if
   
  end if
  
  ENDDO
  
  
  IF(LMFDUDV) THEN
    DO JL=KIDIA,KFDIA
      IF(LLO2(JL).AND.PMFD(JL,JK) < _ZERO_) THEN
        ZMFDUK=PMFD(JL,JK-1)*PUD(JL,JK-1)+&
         &ZDMFEN(JL)*PUEN(JL,JK-1)-ZDMFDE(JL)*PUD(JL,JK-1)
        ZMFDVK=PMFD(JL,JK-1)*PVD(JL,JK-1)+&
         &ZDMFEN(JL)*PVEN(JL,JK-1)-ZDMFDE(JL)*PVD(JL,JK-1)
        PUD(JL,JK)=ZMFDUK*(_ONE_/MIN(-RMFCMIN,PMFD(JL,JK)))
        PVD(JL,JK)=ZMFDVK*(_ONE_/MIN(-RMFCMIN,PMFD(JL,JK)))
      ENDIF
    ENDDO
  ENDIF

ENDDO

RETURN
END SUBROUTINE CUDDRAFN
