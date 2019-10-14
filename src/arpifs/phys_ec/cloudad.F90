SUBROUTINE CLOUDAD ( YDEPHLI,YDECLD,KIDIA    , KFDIA , KLON   , KLEV,&
 & KBASECM  , KTOPCM,&
 & PQM15    , PQS5  , PTM15  , PARPRCM5,&
 & PCLC5    , PCT5  , PQIWP5 , PQLWP5,&
 & PQM1     , PQS   , PTM1   , PARPRCM,&
 & PCLC     , PCT   , PQIWP  , PQLWP )  
!C
!**** *CLOUDAD*  -  COMPUTES CLOUD COVER AND LIQUID WATER PATH
!                   (Adjoint)

!     PURPOSE.
!     --------

!             THIS ROUTINE COMPUTES CLOUD AMOUNTS REQUIRED BY THE
!     RADIATION SCHEME FOR COMPUTATION OF THE FLUXES. 

!     CLOUDS ARE ESTIMATED FROM RELATIVE HUMIDITY AND  
!     CONVECTIVE RAINFALL

!**   INTERFACE.
!     ----------
!              *CLOUDAD* IS CALLED FROM *CALLPARAD*

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KLEV*         NUMBER OF LEVELS
!    *KBASECM*      CONVECTIVE CLOUD BASE
!    *KTOPCM*       CONVECTIVE CLOUD TOP

!    INPUT PARAMETERS (REAL):

!    *PQM15*        SPECIFIC HUMIDITY AT T-1                  (Trajectory)
!    *PQS5*         SATURATION SPECIFIC HUMIDITY              (Trajectory)
!    *PTM15*        TEMPERATURE AT T-1                        (Trajectory)
!    *PARPRCM5*     CONVECTIVE PRECIPITATION                  (Trajectory)
!    *PQM1*         SPECIFIC HUMIDITY AT T-1                     KG/KG
!    *PQS*          SATURATION SPECIFIC HUMIDITY                 KG/KG
!    *PTM1*         TEMPERATURE AT T-1                             K
!    *PARPRCM*      CONVECTIVE PRECIPITATION                      MM

!    OUTPUT PARAMETERS (REAL):

!    *PCLC5*        CLOUD COVER OF INDIVIDUAL LAYER           (Trajectory)
!    *PCT5*         TOTAL CLOUD COVER                         (Trajectory)
!    *PQIWP5*       ICE WATER CONTENT                         (Trajectory)   
!    *PQLWP5*       LIQUID WATER CONTENT                      (Trajectory)   
!    *PCLC*         CLOUD COVER OF INDIVIDUAL LAYER
!    *PCT*          TOTAL CLOUD COVER
!    *PQIWP*        ICE WATER CONTENT                             KG/KG
!    *PQLWP*        LIQUID WATER CONTENT                          KG/KG

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S"

!     AUTHOR.
!     -------
!     J.F. MAHFOUF                E.C.M.W.F.    96/05/17

!     MODIFICATIONS.
!     --------------
!     M. Janiskova - 2002/05/10 - different computation of RHcrit
!                               - modified ZOEALFA for linearized model
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : R        ,RLVTT    ,RLSTT    ,RTT
USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,&
 & R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,&
 & RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE    ,RTICECU  ,&
 & RTWAT_RTICE_R      ,RTWAT_RTICECU_R  
USE YOECLD   , ONLY : TECLD
USE YOEPHLI  , ONLY : TEPHLI

IMPLICIT NONE

TYPE(TECLD)       ,INTENT(INOUT) :: YDECLD
TYPE(TEPHLI)      ,INTENT(INOUT) :: YDEPHLI
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KBASECM(KLON) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTOPCM(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQM15(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQS5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTM15(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PARPRCM5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCLC5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCT5(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQIWP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQLWP5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQS(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTM1(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PARPRCM(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCLC(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PCT(KLON) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQIWP(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PQLWP(KLON,KLEV) 
!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

!     -----------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

REAL(KIND=JPRB) :: ZFICE5(KLON) ,  ZRH5(KLON,KLEV) , ZCC5(KLON)
REAL(KIND=JPRB) :: ZFICE(KLON)  ,  ZRH(KLON,KLEV)  , ZCC (KLON)
REAL(KIND=JPRB) :: ZWCRIT(KLEV)

!*             EXTRA LOCAL ARRAYS FOR TRAJECTORY.
!              ----------------------------------

REAL(KIND=JPRB) :: ZQLAY55(KLON,KLEV)    ,  ZCLOUD55(KLON,KLEV)
REAL(KIND=JPRB) :: ZCLOUD55A(KLON,KLEV)
REAL(KIND=JPRB) :: Z1ST55 (KLON,KLEV)    ,  Z2ST55  (KLON,KLEV)
REAL(KIND=JPRB) :: ZCT55  (KLON,KLEV)    ,  ZFICE55 (KLON,KLEV)
REAL(KIND=JPRB) :: ZQLWP55(KLON,KLEV)    ,  Z1S55   (KLON,KLEV)
REAL(KIND=JPRB) :: Z2S55  (KLON)
REAL(KIND=JPRB) :: ZCLC55 (KLON)         ,  ZCANV55 (KLON)
LOGICAL :: LLTEST1(KLON,KLEV) , LLTEST2(KLON,KLEV)
LOGICAL :: LLTEST3(KLON,KLEV) , LLTEST4(KLON,KLEV)
LOGICAL :: LLTEST5(KLON,KLEV) , LLTEST6(KLON)
LOGICAL :: LLTEST7(KLON)      , LLTEST8(KLON,KLEV)
LOGICAL :: LLTEST9(KLON,KLEV)

INTEGER(KIND=JPIM) :: IANV, JK, JL
INTEGER(KIND=JPIM) :: IPCLO1,IPCLO2

LOGICAL :: LLM

REAL(KIND=JPRB) :: Z1S, Z1S5, Z1ST, Z1ST5, Z2S, Z2S5,&
 & Z2ST, Z2ST5, ZCANV, ZCANV5, ZCLOUD, ZCLOUD5, &
 & ZCRH, ZFACTW, ZOEALFA, ZOEALFA5, ZQLAY, ZQLAY5, &
 & ZZEPSEC, ZZRH, ZZRH5  
REAL(KIND=JPRB) :: ZEPS1,ZHUCOE,ZHUTIL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttre.func.h"

!     ------------------------------------------------------------------
!     ------------------------------------------------------------------

!*         1.0    SET-UP CONSTANTS
!                 ----------------

IF (LHOOK) CALL DR_HOOK('CLOUDAD',0,ZHOOK_HANDLE)
ASSOCIATE(CETA=>YDECLD%CETA, LOMEGA=>YDECLD%LOMEGA, RANVA=>YDECLD%RANVA, &
 & RANVB=>YDECLD%RANVB, RANVH=>YDECLD%RANVH, RCCA=>YDECLD%RCCA, &
 & RCCB=>YDECLD%RCCB, RCCC=>YDECLD%RCCC, RCFCT=>YDECLD%RCFCT, &
 & RCLWMR=>YDECLD%RCLWMR, RCSCAL=>YDECLD%RCSCAL, REPSCR=>YDECLD%REPSCR, &
 & REPSEC=>YDECLD%REPSEC, RETAHB=>YDECLD%RETAHB, RETAMB=>YDECLD%RETAMB, &
 & RGAMMAS=>YDECLD%RGAMMAS, RLONIA=>YDECLD%RLONIA, &
 & RLPTRC=>YDEPHLI%RLPTRC)
ZEPS1=1.E-12_JPRB
ZHUCOE=1.8_JPRB
ZHUTIL=0.9_JPRB
IPCLO1=1
IPCLO2=1

!*
!-----------------------------------------------------------------------

!               ------  TRAJECTORY COMPUTATIONS  ------

!-----------------------------------------------------------------------

!*         1.1    COMPUTE RELATIVE HUMIDITY 
!                 -------------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZRH5(JL,JK)=PQM15(JL,JK)/PQS5(JL,JK)
    LLTEST1(JL,JK) = ZRH5(JL,JK) < 0.0_JPRB
    LLTEST2(JL,JK) = ZRH5(JL,JK) > 1.0_JPRB
    IF (ZRH5(JL,JK) < 0.0_JPRB) THEN
      ZRH5(JL,JK)=0.0_JPRB
    ELSEIF (ZRH5(JL,JK) > 1.0_JPRB) THEN
      ZRH5(JL,JK)=1.0_JPRB
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*         1.2    COMPUTE ETA AT FULL LEVELS
!                 --------------------------

DO JK=1,KLEV
  LLM     =CETA(JK) > RETAHB.AND.CETA(JK) <= RETAMB
  ZFACTW = MAX( 0.0_JPRB , MIN (1.0_JPRB, (CETA(JK)-RETAHB)/(RETAMB-RETAHB)  )  )
  IF (LLM     .AND..NOT.LOMEGA) ZFACTW=0.0_JPRB
  ZWCRIT(JK)=ZFACTW*RLONIA
ENDDO

!     ------------------------------------------------------------------
!C
!*         1.3    CLEAR CLOUD ARRAYS
!                 ------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PCLC5 (JL,JK)=0.0_JPRB
    PQIWP5(JL,JK)=0.0_JPRB
    PQLWP5(JL,JK)=0.0_JPRB
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  ZCC5   (JL)=0.0_JPRB
  PCT5   (JL)=0.0_JPRB
ENDDO

!    ------------------------------------------------------------------

!*        2. COMPUTE CONVECTIVE CLOUD COVER FOR EACH LEVEL
!            ---------------------------------------------

DO JL=KIDIA,KFDIA
  IF(PARPRCM5(JL) > 0.0_JPRB) THEN
    IF (PARPRCM5(JL)*RCSCAL > REPSCR) THEN
      Z2S5 = PARPRCM5(JL)*RCSCAL
    ELSE
      Z2S5 = REPSCR
    ENDIF
    Z2S55(JL) =  Z2S5
    ZCC5(JL)= RCCA * LOG(Z2S5)-RCCB
    LLTEST6(JL) = ZCC5(JL) > RCCC
    LLTEST7(JL) = ZCC5(JL) < 0.0_JPRB
    IF (ZCC5(JL) > RCCC) THEN
      ZCC5 (JL) = RCCC
    ELSEIF (ZCC5(JL) < 0.0_JPRB) THEN
      ZCC5 (JL) = 0.0_JPRB
    ENDIF
  ENDIF
  ZCANV5=RANVA*(ZCC5(JL)-RANVB)
  ZCANV55(JL) = ZCANV5
  IANV=KTOPCM(JL)
  IF(ZCC5(JL) >= RANVH.AND.CETA(KTOPCM(JL)) <= RETAHB) THEN
    IF (ZCC5(JL)*RCFCT > ZCANV5) THEN
      PCLC5(JL,IANV) = ZCC5(JL)*RCFCT
    ELSE
      PCLC5(JL,IANV) = ZCANV5
    ENDIF
  ELSE
    PCLC5(JL,IANV) = ZCC5(JL)*RCFCT
  ENDIF
  ZCLC55(JL) = PCLC5(JL,IANV)
  PQLWP5(JL,IANV)=RGAMMAS*PQS5(JL,IANV)*PCLC5(JL,IANV)
  ZRH5(JL,IANV)=ZRH5(JL,IANV)-PCLC5(JL,IANV)
ENDDO

!*         2.1    ADJUST RELATIVE HUMIDITY FOR PRESENCE OF CONVECTION
!                 ---------------------------------------------------

DO JK=1,KLEV
!DEC$ IVDEP
  DO JL=KIDIA,KFDIA
    ZZRH5=ZRH5(JL,JK)-ZCC5(JL)*RCFCT
    ZQLAY5=RCLWMR       *ZCC5(JL)*RCFCT
    IF(JK > KTOPCM(JL).AND.JK <= KBASECM(JL)) THEN
      ZRH5  (JL,JK)=ZZRH5
      PCLC5 (JL,JK)=ZCC5(JL)*RCFCT
      PQLWP5(JL,JK)=ZQLAY5
    ENDIF
    LLTEST8(JL,JK)=ZRH5(JL,JK) < 0.0_JPRB
    LLTEST9(JL,JK)=ZRH5(JL,JK) > 1.0_JPRB
    IF (ZRH5(JL,JK) < 0.0_JPRB) THEN
      ZRH5(JL,JK)=0.0_JPRB
    ELSEIF (ZRH5(JL,JK) > 1.0_JPRB) THEN
      ZRH5(JL,JK)=1.0_JPRB
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*        3. COMPUTE LAYER CLOUD AMOUNTS
!            ---------------------------

DO JK=2,KLEV-1

! original version
!  ZCRH = MIN(MAX(RRHL,RRHL+(RRHH-RRHL)*&
!   &(RETAMB-CETA(JK))/(RETAMB-RETAHB)),RRHH)

! new version
  ZCRH = 1.0_JPRB-MAX( ZHUCOE*CETA(JK)**IPCLO1*&
   & (1.0_JPRB-CETA(JK))**IPCLO2*&
   & (1.0_JPRB+SQRT(ZHUTIL)*(CETA(JK)-0.5_JPRB)),ZEPS1)  

  DO JL=KIDIA,KFDIA
    ZQLAY5=RGAMMAS*PQS5(JL,JK)
    ZQLAY55(JL,JK) = ZQLAY5
    Z1S5 = (ZRH5(JL,JK)-ZCRH)/(1.0_JPRB-ZCRH)
    LLTEST3(JL,JK) = Z1S5 < 0.0_JPRB
    IF (Z1S5 < 0.0_JPRB) THEN
      Z1S5 = 0.0_JPRB
    ENDIF
    Z1S55(JL,JK) = Z1S5
    ZCLOUD5=Z1S5*Z1S5
    ZCLOUD55A(JL,JK) = ZCLOUD5

!*    MEDIUM AND LOW (NO INVERSION) CLOUD - NONE IF SUBSIDENCE

! original version
!    IF(CETA(JK) > RETAHB)THEN
!      IF(PVERVEL5(JL,JK) >= _ZERO_)THEN
!        ZCLOUD5=_ZERO_
!      ELSEIF(PVERVEL5(JL,JK) >= ZWCRIT(JK))THEN
!        ZCLOUD5=ZCLOUD5*PVERVEL5(JL,JK)* RLONIB
!      ENDIF
!    ENDIF

    ZCLOUD55(JL,JK) = ZCLOUD5

    PCLC5(JL,JK) = PCLC5(JL,JK) + ZCLOUD5
    PQLWP5(JL,JK) = PQLWP5(JL,JK) + ZCLOUD5*ZQLAY5
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*        4. COMPUTE CLOUD LIQUID PATH AND TOTAL CLOUDINESS
!            ----------------------------------------------

!DEC$ IVDEP
DO JL=KIDIA,KFDIA
  LLTEST4(JL,1) = PCLC5(JL,1) < 0.0_JPRB
  LLTEST5(JL,1) = PCLC5(JL,1) > 1.0_JPRB
  IF (PCLC5(JL,1) < 0.0_JPRB) THEN
    PCLC5(JL,1)=0.0_JPRB
  ELSEIF (PCLC5(JL,1) > 1.0_JPRB) THEN
    PCLC5(JL,1)=1.0_JPRB
  ENDIF
  PCT5(JL)=1.0_JPRB-PCLC5(JL,1)
! original version
!  ZOEALFA5 = _HALF_*(TANH(RLPAL1*(PTM15(JL,1)-RLPTRC))+_ONE_)
!  ZFICE5(JL)=_ONE_-ZOEALFA5

! new version
  ZOEALFA5 = 0.545_JPRB*(TANH(0.17_JPRB*(PTM15(JL,1)-RLPTRC))+1.0_JPRB)
  IF (PTM15(JL,1) < RTT) THEN
    ZFICE5(JL)=1.0_JPRB-ZOEALFA5
  ELSE
    ZFICE5(JL)=0.0_JPRB
  ENDIF

  ZFICE55(JL,1) = ZFICE5(JL)
  PQIWP5(JL, 1) = PQLWP5(JL, 1)*ZFICE5(JL)
  ZQLWP55(JL, 1) = PQLWP5(JL, 1)
  PQLWP5(JL, 1) = PQLWP5(JL, 1)*(1.0_JPRB-ZFICE5(JL))
ENDDO

DO JK=2,KLEV
!DEC$ IVDEP
  DO JL=KIDIA,KFDIA
    LLTEST4(JL,JK) = PCLC5(JL,JK) < 0.0_JPRB
    LLTEST5(JL,JK) = PCLC5(JL,JK) > 1.0_JPRB
    IF (PCLC5(JL,JK) < 0.0_JPRB) THEN
      PCLC5(JL,JK)=0.0_JPRB
    ELSEIF (PCLC5(JL,JK) > 1.0_JPRB) THEN
      PCLC5(JL,JK)=1.0_JPRB
    ENDIF
    ZZEPSEC=1.0_JPRB-REPSEC

    IF (PCLC5(JL,JK) > PCLC5(JL,JK-1)) THEN
      Z1ST5 = PCLC5(JL,JK)
    ELSE
      Z1ST5 = PCLC5(JL,JK-1)
    ENDIF
    Z1ST55(JL,JK) = Z1ST5
    IF (PCLC5(JL,JK-1) > ZZEPSEC) THEN
      Z2ST5 = ZZEPSEC
    ELSE
      Z2ST5 = PCLC5(JL,JK-1)
    ENDIF
    Z2ST55(JL,JK) = Z2ST5
    ZCT55(JL,JK) = PCT5(JL)
    PCT5(JL) = PCT5(JL)*(1.0_JPRB-Z1ST5)/(1.0_JPRB-Z2ST5)
! original version
!    ZOEALFA5 = _HALF_*(TANH(RLPAL1*(PTM15(JL,JK)-RLPTRC))+_ONE_)
!    ZFICE5(JL) = _ONE_-ZOEALFA5

! new version
    ZOEALFA5 = 0.545_JPRB*(TANH(0.17_JPRB*(PTM15(JL,JK)-RLPTRC))+1.0_JPRB)
    IF (PTM15(JL,JK) < RTT) THEN
      ZFICE5(JL)=1.0_JPRB-ZOEALFA5
    ELSE
      ZFICE5(JL)=0.0_JPRB
    ENDIF

    ZFICE55(JL,JK) = ZFICE5(JL)
    PQIWP5(JL,JK) = PQLWP5(JL,JK)*ZFICE5(JL)
    ZQLWP55(JL,JK) = PQLWP5(JL,JK)
    PQLWP5(JL,JK) = PQLWP5(JL,JK)*(1.0_JPRB-ZFICE5(JL))
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  PCT5(JL) = 1.0_JPRB-PCT5(JL)
ENDDO

!----------------------------------------------------------------------

!*                 ------ ADJOINT COMPUTATIONS ------

!----------------------------------------------------------------------

!*                          INITIALIZATIONS
!                          -----------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZRH(JL,JK) = 0.0_JPRB
  ENDDO
ENDDO
DO JL = KIDIA,KFDIA
  ZFICE (JL) = 0.0_JPRB
  ZCC   (JL) = 0.0_JPRB
ENDDO

!     ------------------------------------------------------------------

!*        4. COMPUTE CLOUD LIQUID PATH AND TOTAL CLOUDINESS
!            ----------------------------------------------

DO JL=KIDIA,KFDIA
  PCT(JL)=   -PCT (JL)
ENDDO

DO JK=KLEV,2,-1
!DEC$ IVDEP
  DO JL=KIDIA,KFDIA

    ZOEALFA = 0.0_JPRB
    Z2ST    = 0.0_JPRB
    Z1ST    = 0.0_JPRB

    ZFICE (JL) = ZFICE (JL) - PQLWP (JL,JK)*ZQLWP55(JL,JK)
    PQLWP (JL,JK) = PQLWP (JL,JK)*(1.0_JPRB-ZFICE55(JL,JK))
    ZFICE (JL) = ZFICE (JL) + PQIWP (JL,JK)*ZQLWP55(JL,JK)
    PQLWP (JL,JK) = PQLWP (JL,JK) + PQIWP (JL,JK)*ZFICE55(JL,JK)
    PQIWP (JL,JK) = 0.0_JPRB
! original version
!    ZOEALFA = ZOEALFA - ZFICE (JL)
!    ZFICE (JL) = _ZERO_
!    PTM1(JL,JK) = PTM1(JL,JK) + _HALF_*RLPAL1*ZOEALFA/&
!     &COSH(RLPAL1*(PTM15(JL,JK)-RLPTRC))**2

! new version
    IF (PTM15(JL,JK) < RTT) THEN
      ZOEALFA = ZOEALFA - ZFICE (JL)
    ENDIF
    ZFICE (JL) = 0.0_JPRB
    PTM1(JL,JK) = PTM1(JL,JK) + 0.545_JPRB*0.17_JPRB*ZOEALFA/&
     & COSH(0.17_JPRB*(PTM15(JL,JK)-RLPTRC))**2  

    Z2ST = Z2ST + PCT(JL)*ZCT55(JL,JK)*&
     & (1.0_JPRB-Z1ST55(JL,JK))/(1.0_JPRB-Z2ST55(JL,JK))**2  
    Z1ST = Z1ST - PCT(JL)*ZCT55(JL,JK)/(1.0_JPRB-Z2ST55(JL,JK))
    PCT(JL)=PCT (JL)*(1.0_JPRB-Z1ST55(JL,JK))/(1.0_JPRB-Z2ST55(JL,JK))
    IF (PCLC5(JL,JK-1) <= ZZEPSEC) THEN
      PCLC (JL,JK-1) = PCLC (JL,JK-1) + Z2ST
    ENDIF
    IF (PCLC5(JL,JK) > PCLC5(JL,JK-1)) THEN
      PCLC (JL,JK) = PCLC (JL,JK) + Z1ST
    ELSE
      PCLC (JL,JK-1) = PCLC (JL,JK-1) + Z1ST
    ENDIF
    IF (LLTEST4(JL,JK)) THEN
      PCLC (JL,JK)=0.0_JPRB
    ELSEIF (LLTEST5(JL,JK)) THEN
      PCLC (JL,JK)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

!DEC$ IVDEP
DO JL=KIDIA,KFDIA

  ZOEALFA = 0.0_JPRB

  ZFICE (JL) = ZFICE (JL) - PQLWP (JL,1)*ZQLWP55(JL,1)
  PQLWP (JL,1) = PQLWP (JL,1)*(1.0_JPRB-ZFICE55(JL,1))
  ZFICE (JL) = ZFICE (JL) + PQIWP (JL,1)*ZQLWP55(JL,1)
  PQLWP (JL,1) = PQLWP (JL,1) + PQIWP (JL,1)*ZFICE55(JL,1)
  PQIWP (JL,1) = 0.0_JPRB
! original version
!  ZOEALFA = ZOEALFA - ZFICE (JL)
!  ZFICE (JL) = _ZERO_
!  PTM1(JL,1) = PTM1(JL,1) + _HALF_*RLPAL1*ZOEALFA/&
!   &COSH(RLPAL1*(PTM15(JL,1)-RLPTRC))**2

! new version
  IF (PTM15(JL,1) < RTT) THEN
    ZOEALFA = ZOEALFA - ZFICE (JL)
  ENDIF
  ZFICE (JL) = 0.0_JPRB
  PTM1(JL,1) = PTM1(JL,1) + 0.545_JPRB*0.17_JPRB*ZOEALFA/&
   & COSH(0.17_JPRB*(PTM15(JL,1)-RLPTRC))**2  

  PCLC(JL,1) = PCLC(JL,1) - PCT(JL)
  PCT(JL) = 0.0_JPRB
  IF (LLTEST4(JL,1)) THEN
    PCLC(JL,1)=0.0_JPRB
  ELSEIF (LLTEST5(JL,1)) THEN
    PCLC(JL,1)=0.0_JPRB
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*        3. COMPUTE LAYER CLOUD AMOUNTS
!            ---------------------------

DO JK=KLEV-1,2,-1

! original version
!  ZCRH = MIN(MAX(RRHL,RRHL+(RRHH-RRHL)*&
!   &(RETAMB-CETA(JK))/(RETAMB-RETAHB)),RRHH)

! new version
  ZCRH = 1.0_JPRB-MAX( ZHUCOE*CETA(JK)**IPCLO1*&
   & (1.0_JPRB-CETA(JK))**IPCLO2*&
   & (1.0_JPRB+SQRT(ZHUTIL)*(CETA(JK)-0.5_JPRB)),ZEPS1)  

  DO JL=KIDIA,KFDIA

    ZQLAY   = 0.0_JPRB
    ZCLOUD  = 0.0_JPRB
    Z1S     = 0.0_JPRB

    ZQLAY = ZQLAY + PQLWP (JL,JK)*ZCLOUD55(JL,JK)
    ZCLOUD = ZCLOUD + PQLWP (JL,JK)*ZQLAY55(JL,JK)
    ZCLOUD = ZCLOUD + PCLC (JL,JK)

!*    MEDIUM AND LOW (NO INVERSION) CLOUD - NONE IF SUBSIDENCE

! original version
!    IF(CETA(JK) > RETAHB)THEN
!      IF(PVERVEL5(JL,JK) >= _ZERO_)THEN
!        ZCLOUD = _ZERO_
!      ELSEIF(PVERVEL5(JL,JK) >= ZWCRIT(JK))THEN
!        PVERVEL (JL,JK) = PVERVEL (JL,JK) +ZCLOUD55A(JL,JK)*ZCLOUD*RLONIB
!        ZCLOUD = ZCLOUD*PVERVEL5(JL,JK)*RLONIB
!      ENDIF
!    ENDIF

    Z1S = Z1S + ZCLOUD*2.0_JPRB*Z1S55(JL,JK)
    IF (LLTEST3(JL,JK)) THEN
      Z1S  = 0.0_JPRB
    ENDIF
! for removing noise
    Z1S  = 0.0_JPRB

    ZRH (JL,JK) = ZRH (JL,JK) + Z1S/(1.0_JPRB-ZCRH)
    PQS (JL,JK) = PQS (JL,JK) + ZQLAY*RGAMMAS
  ENDDO
ENDDO

!    ------------------------------------------------------------------

!*         2.1    ADJUST RELATIVE HUMIDITY FOR PRESENCE OF CONVECTION
!                 ---------------------------------------------------

DO JK=KLEV,1,-1
!DEC$ IVDEP
  DO JL=KIDIA,KFDIA

    ZQLAY   = 0.0_JPRB
    ZZRH    = 0.0_JPRB

    IF (LLTEST8(JL,JK)) THEN
      ZRH (JL,JK)=0.0_JPRB
    ELSEIF (LLTEST9(JL,JK)) THEN
      ZRH (JL,JK)=0.0_JPRB
    ENDIF
    IF(JK > KTOPCM(JL).AND.JK <= KBASECM(JL)) THEN
      ZQLAY = ZQLAY +  PQLWP (JL,JK)
      PQLWP (JL,JK) = 0.0_JPRB
      ZCC (JL) = ZCC (JL) + PCLC  (JL,JK)*RCFCT
      PCLC  (JL,JK)=0.0_JPRB
      ZZRH = ZZRH + ZRH   (JL,JK)
      ZRH   (JL,JK)=0.0_JPRB
    ENDIF
    ZCC (JL) = ZCC (JL) + RCLWMR*ZQLAY*RCFCT
    ZCC (JL) = ZCC (JL) - ZZRH*RCFCT
    ZRH (JL,JK) = ZRH (JL,JK) + ZZRH
  ENDDO
ENDDO

!*        2. COMPUTE CONVECTIVE CLOUD COVER FOR EACH LEVEL
!            ---------------------------------------------

DO JL=KIDIA,KFDIA

  ZCANV   = 0.0_JPRB
  Z2S     = 0.0_JPRB

  IANV=KTOPCM(JL)
  PCLC (JL,IANV) = PCLC (JL,IANV) - ZRH (JL,IANV)
  PQS (JL,IANV) = PQS (JL,IANV) + RGAMMAS*PQLWP (JL,IANV)*ZCLC55(JL)
  PCLC (JL,IANV) = PCLC (JL,IANV) + RGAMMAS*PQLWP (JL,IANV)*PQS5(JL,IANV)
  PQLWP (JL,IANV) = 0.0_JPRB
  IF(ZCC5(JL) >= RANVH.AND.CETA(KTOPCM(JL)) <= RETAHB) THEN
    IF (ZCC5(JL)*RCFCT > ZCANV55(JL)) THEN
      ZCC (JL) = ZCC (JL) + PCLC (JL,IANV)*RCFCT
      PCLC(JL,IANV) = 0.0_JPRB
    ELSE
      ZCANV = ZCANV + PCLC (JL,IANV)
      PCLC(JL,IANV) = 0.0_JPRB
    ENDIF
  ELSE
    ZCC (JL) = ZCC (JL) + PCLC (JL,IANV)*RCFCT
    PCLC(JL,IANV) = 0.0_JPRB
  ENDIF
  ZCC (JL) = ZCC (JL) + RANVA*ZCANV
  IF(PARPRCM5(JL) > 0.0_JPRB) THEN
    IF (LLTEST6(JL)) THEN
      ZCC  (JL) = 0.0_JPRB
    ELSEIF (LLTEST7(JL)) THEN
      ZCC  (JL) = 0.0_JPRB
    ENDIF
    Z2S = Z2S + RCCA *ZCC (JL)/Z2S55(JL)
    ZCC (JL) = 0.0_JPRB
    IF (PARPRCM5(JL)*RCSCAL > REPSCR) THEN
      PARPRCM (JL) = PARPRCM (JL) + Z2S*RCSCAL
    ENDIF
  ENDIF
ENDDO

!     ------------------------------------------------------------------

!*         1.3    CLEAR CLOUD ARRAYS
!                 ------------------

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    PCLC  (JL,JK)=0.0_JPRB
    PQIWP (JL,JK)=0.0_JPRB
    PQLWP (JL,JK)=0.0_JPRB
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  ZCC    (JL)=0.0_JPRB
  PCT    (JL)=0.0_JPRB
ENDDO

!     ------------------------------------------------------------------

!*         1.2    COMPUTE RELATIVE HUMIDITY 
!                 -------------------------

DO JK=KLEV,1,-1
  DO JL=KIDIA,KFDIA
    IF (LLTEST1(JL,JK)) THEN
      ZRH (JL,JK)=0.0_JPRB
    ELSEIF (LLTEST2(JL,JK)) THEN
      ZRH (JL,JK)=0.0_JPRB
    ENDIF
    PQM1(JL,JK) = PQM1(JL,JK) + ZRH(JL,JK)/PQS5(JL,JK)
    PQS(JL,JK) = PQS(JL,JK) - ZRH(JL,JK)*PQM15(JL,JK)/PQS5(JL,JK)**2
    ZRH(JL,JK) = 0.0_JPRB
  ENDDO
ENDDO
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CLOUDAD',1,ZHOOK_HANDLE)
END SUBROUTINE CLOUDAD
