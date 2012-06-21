!OPTIONS XOPT(HSFUN)
SUBROUTINE GWPROFILAD &
         &( KIDIA  , KFDIA , KLON   , KTDIA , KLEV &
         &, LDGWD &
         &, KKCRITH, KCRIT , KKENVH , KKNU  , KKNU2 &
         &, PAPHM15, PRHO5 , PSTAB5 , PVPH5 , PRI5 , PTAU5 &
         &, PDMOD5 , PSIG  , PHSTD     &
         &, PAPHM1 , PRHO  , PSTAB  , PVPH  , PRI  , PTAU &
         &, PDMOD   )

!**** *GWPROFILAD*  Stress profile  
!                   (Adjoint)


!     J.-F. MAHFOUF           E.C.M.W.F.               07/05/96


!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!          FROM *GWDRAGAD*

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===

!        *KIDIA*       START POINT
!        *KFDIA*       END POINT
!        *KLON*        NUMBER OF GRID POINTS PER PACKET
!        *KTDIA*       START OF VERTICAL LOOP
!        *KLEV*        NUMBER OF VERTICAL LEVELS
!        *LDGWD*       TRUE IF SSO ACTIVE
!        *KKCRITH*     MAXIMUM HALF-LEVEL FOR WAVE BREAKING
!        *KCRIT*       CRITICAL LEVEL
!        *KKENVH*      HALF-LEVEL FOR BLOCKING (TOP OF ENVELOPE LAYER)
!        *KKNU*        MODEL LEVEL AT 4*PHSTD HEIGHT 
!        *KKNU2*       MODEL LEVEL AT 3*PHSTD HEIGHT
!        *PAPHM15*     PRESSURE AT HALF LEVELS AT T-1        (Trajectory)
!        *PRHO5*       AIR DENSITY                           (Trajectory)
!        *PSTAB5*      SQUARE OF THE BRUNT-VAISALA FREQUENCY (Trajectory)
!        *PVPH5*       WIND PROJECTION ALONG SURFACE STRESS 
!                      AT HALF LEVELS                        (Trajectory)
!        *PRI5*        MEAN FLOW RICHARDSON NUMBER           (Trajectory)
!        *PTAU5*       STRESS PRODUCED BY GRAVITY WAVES      (Trajectory)
!        *PDMOD5*      MODULUS OF THE SURFACE STRESS (PART)  (Trajectory)
!        *PAPHM1*      PRESSURE AT HALF LEVELS AT T-1
!        *PRHO*        AIR DENSITY
!        *PSTAB*       SQUARE OF THE BRUNT-VAISALA FREQUENCY
!        *PVPH*        WIND PROJECTION ALONG SURFACE STRESS 
!                      AT HALF LEVELS
!        *PRI*         MEAN FLOW RICHARDSON NUMBER           
!        *PTAU*        STRESS PRODUCED BY GRAVITY WAVES
!        *PDMOD*       MODULUS OF THE SURFACE STRESS (PART)
!        *PSIG*        MEAN SLOPE OF THE SUBGRID SCALE OROGRAPHY
!        *PHSTD*       STANDARD DEVIATION OF THE SUBGRID SCALE OROGRAPHY

!     ==== OUTPUTS ===

!        *PTAU5*       STRESS PRODUCED BY GRAVITY WAVES      (Trajectory)
!        *PTAU*        STRESS PRODUCED BY GRAVITY WAVES

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD:
!     -------
!     THE STRESS PROFILE FOR GRAVITY WAVES IS COMPUTED AS FOLLOWS:
!     IT IS CONSTANT (NO GWD) AT THE LEVELS BETWEEN THE GROUND
!     AND THE TOP OF THE BLOCKED LAYER (KKENVH).
!     IT DECREASES LINEARLY WITH HEIGHTS FROM THE TOP OF THE 
!     BLOCKED LAYER TO 3*VAROR (KKNU), TO SIMULATES LEE WAVES OR 
!     NONLINEAR GRAVITY WAVE BREAKING.
!     ABOVE IT IS CONSTANT, EXCEPT WHEN THE WAVE ENCOUNTERS A CRITICAL
!     LEVEL (KCRIT) OR WHEN IT BREAKS.



!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------

!        SEE ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S."

!     AUTHOR.
!     -------

!     MODIFICATIONS.
!     --------------
!     MIGRATION OF THE NEW GWDRAG TO I.F.S. (F. LOTT, 22/11/93)
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOEGWD   , ONLY : GRCRIT   ,GKDRAG   ,GSSEC    ,GTSEC
USE YOEPHLI  , ONLY : LPHYLIN  ,RLPDRAG


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFDIA
INTEGER_M :: KIDIA
INTEGER_M :: KLEV
INTEGER_M :: KLON
INTEGER_M :: KTDIA



!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

INTEGER_M :: KKCRITH(KLON),KCRIT(KLON),KKENVH(KLON),KKNU(KLON),KKNU2(KLON)
LOGICAL LDGWD(KLON)

REAL_B :: PAPHM15(KLON,KLEV+1), PSTAB5(KLON,KLEV+1),&
     &PRHO5  (KLON,KLEV+1), PVPH5 (KLON,KLEV+1),&
     &PRI5   (KLON,KLEV+1), PTAU5 (KLON,KLEV+1)

REAL_B :: PAPHM1(KLON,KLEV+1), PSTAB(KLON,KLEV+1),&
     &PRHO  (KLON,KLEV+1), PVPH (KLON,KLEV+1),&
     &PRI   (KLON,KLEV+1), PTAU (KLON,KLEV+1)

REAL_B :: PDMOD5 (KLON), PDMOD (KLON), PSIG(KLON),PHSTD(KLON)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

REAL_B :: ZDZ25 (KLON,KLEV) , ZNORM5(KLON) , ZORO5(KLON)
REAL_B :: ZTAU5 (KLON,KLEV+1)
REAL_B :: ZDZ2  (KLON,KLEV) , ZNORM (KLON) , ZORO (KLON)
REAL_B :: ZTAU  (KLON,KLEV+1)

!        0.3   EXTRA STORAGE FOR TRAJECTORY
!              ----------------------------

REAL_B :: ZNORM55  (KLON,KLEV), ZS255    (KLON,KLEV), ZSQR55(KLON,KLEV)
REAL_B :: ZALPHA55 (KLON,KLEV), ZDZ2N55  (KLON,KLEV), ZDEL55(KLON,KLEV)
REAL_B :: ZDELP55  (KLON,KLEV), ZDELPT55 (KLON,KLEV), ZRIW55(KLON,KLEV)
REAL_B :: ZTAU55   (KLON,KLEV+1)
LOGICAL LLTEST1 (KLON,KLEV), LLTEST2(KLON,KLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JK, JL

!     LOCAL REAL SCALARS
REAL_B :: ZALFA5, ZALPHA, ZALPHA5, ZB, ZB5, ZDEL, ZDEL5,&
          &ZDELP, ZDELP5, ZDELPT, ZDELPT5, ZDZ2N, ZDZ2N5, &
          &ZKDRAG, ZRIW5, ZS15, ZS2, ZS25, ZS35, ZSQR, &
          &ZSQR5


!-----------------------------------------------------------------------

!               ------  TRAJECTORY COMPUTATIONS  ------

!-----------------------------------------------------------------------


!*         1.    INITIALIZATION
!                --------------



!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

!     Constant for surface stress

IF (LPHYLIN) THEN
  ZKDRAG=RLPDRAG
ELSE
  ZKDRAG=GKDRAG
ENDIF


DO JL=KIDIA,KFDIA
  IF(LDGWD(JL)) THEN
    IF (PHSTD(JL) < _ONE_) THEN
      ZS15=_ONE_
    ELSE
      ZS15=PHSTD(JL)
    ENDIF
    ZORO5(JL)=0.25_JPRB*PSIG(JL)*PDMOD5(JL)/ZS15
    ZTAU5(JL,KKNU(JL)+1)=PTAU5(JL,KKNU(JL)+1)
    ZTAU5(JL,KLEV+1)    =PTAU5(JL,KLEV+1)
  ENDIF
ENDDO


DO JK=KLEV,2,-1


!*         1.1    CONSTANT WAVE STRESS UNTIL TOP OF THE
!                 BLOCKING LAYER.

  DO JL=KIDIA,KFDIA
    IF(LDGWD(JL)) THEN
      IF(JK >= KKNU2(JL)) THEN
        PTAU5(JL,JK)=ZTAU5(JL,KLEV+1)
      ENDIF
    ENDIF
  ENDDO


!*         1.2    WAVE DISPLACEMENT AT NEXT LEVEL.


!OCL  VCT(CEX)
  DO JL=KIDIA,KFDIA
    IF(LDGWD(JL)) THEN
      IF(JK < KKNU2(JL)) THEN
        ZNORM5(JL)=ZKDRAG*PRHO5(JL,JK)*SQRT(PSTAB5(JL,JK))&
         &*PVPH5(JL,JK)*ZORO5(JL)
        ZNORM55(JL,JK)=ZNORM5(JL)
        IF (ZNORM5(JL) < GSSEC) THEN
          ZS25=GSSEC
        ELSE
          ZS25=ZNORM5(JL)
        ENDIF
        ZS255(JL,JK)= ZS25
        ZTAU55(JL,JK+1)=PTAU5(JL,JK+1)
        ZDZ25(JL,JK)= PTAU5(JL,JK+1)/ZS25
      ENDIF
    ENDIF
  ENDDO

!*         1.3    WAVE RICHARDSON NUMBER, NEW WAVE DISPLACEMENT
!*                AND STRESS:  BREAKING EVALUATION AND CRITICAL 
!                 LEVEL

  DO JL=KIDIA,KFDIA
    IF(LDGWD(JL)) THEN
      IF(JK < KKNU2(JL)) THEN
        LLTEST1(JL,JK)=(PTAU5(JL,JK+1) < GTSEC).OR.(JK <= KCRIT(JL))
        IF((PTAU5(JL,JK+1) < GTSEC).OR.(JK <= KCRIT(JL))) THEN
          PTAU5(JL,JK)=_ZERO_
        ELSE
          ZSQR5=SQRT(PRI5(JL,JK))
          ZSQR55(JL,JK)=ZSQR5
          ZALFA5=SQRT(PSTAB5(JL,JK)*ZDZ25(JL,JK))/PVPH5(JL,JK)
          ZS35=(1+ZALFA5*ZSQR5)**2
          ZRIW5=PRI5(JL,JK)*(_ONE_-ZALFA5)/ZS35
          ZRIW55(JL,JK)=ZRIW5
          IF(ZRIW5 < GRCRIT) THEN
            ZDEL5= 4._JPRB/ZSQR5/GRCRIT+_ONE_/GRCRIT**2+4._JPRB/GRCRIT
            ZDEL55(JL,JK)=ZDEL5
            ZB5=_ONE_/GRCRIT+_TWO_/ZSQR5
            ZALPHA5=_HALF_*(-ZB5+SQRT(ZDEL5))
            ZALPHA55(JL,JK)=ZALPHA5
            ZDZ2N5=(PVPH5(JL,JK)*ZALPHA5)**2/PSTAB5(JL,JK)
            ZDZ2N55(JL,JK)=ZDZ2N5
            PTAU5(JL,JK)=ZNORM5(JL)*ZDZ2N5
          ELSE
            PTAU5(JL,JK)=ZNORM5(JL)*ZDZ25(JL,JK)
          ENDIF
          LLTEST2(JL,JK)=PTAU5(JL,JK) > PTAU5(JL,JK+1)
          IF (PTAU5(JL,JK) > PTAU5(JL,JK+1)) THEN
            PTAU5(JL,JK)=PTAU5(JL,JK+1)
          ENDIF
        ENDIF
      ENDIF
    ENDIF
  ENDDO

ENDDO

!  REORGANISATION OF THE STRESS PROFILE
!  IF BREAKING OCCURS AT LOW LEVEL:
DO JL=KIDIA,KFDIA
  IF(LDGWD(JL)) THEN
    ZTAU5(JL,KKENVH(JL)) =PTAU5(JL,KKENVH(JL))
    ZTAU5(JL,KKCRITH(JL))=PTAU5(JL,KKCRITH(JL))
  ENDIF
ENDDO

DO JK=1,KLEV

  DO JL=KIDIA,KFDIA
    IF(LDGWD(JL)) THEN
      IF(JK > KKCRITH(JL).AND.JK < KKENVH(JL))THEN
        ZDELP5=PAPHM15(JL,JK)-PAPHM15(JL,KKENVH(JL))
        ZDELP55(JL,JK)=ZDELP5
        ZDELPT5=PAPHM15(JL,KKCRITH(JL))-PAPHM15(JL,KKENVH(JL))
        ZDELPT55(JL,JK)=ZDELPT5
        PTAU5(JL,JK)=ZTAU5(JL,KKENVH(JL)) +&
         &(ZTAU5(JL,KKCRITH(JL))-ZTAU5(JL,KKENVH(JL)) )*&
         &ZDELP5/ZDELPT5
      ENDIF
    ENDIF
  ENDDO
ENDDO

!----------------------------------------------------------------------

!*                 ------ ADJOINT COMPUTATIONS ------

!----------------------------------------------------------------------

!*                          INITIALIZATIONS
!                          -----------------                       


DO JK=1,KLEV+1
  DO JL=KIDIA,KFDIA
    ZTAU  (JL,JK)=_ZERO_
  ENDDO
ENDDO

DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZDZ2 (JL,JK)=_ZERO_
  ENDDO
ENDDO

DO JL=KIDIA,KFDIA
  ZNORM (JL)=_ZERO_
  ZORO  (JL)=_ZERO_
ENDDO

!* -------------------------------------------------------------------

DO JK=KLEV,1,-1

  DO JL=KIDIA,KFDIA
    IF(LDGWD(JL)) THEN

      ZDELP  = _ZERO_
      ZDELPT = _ZERO_

      IF(JK > KKCRITH(JL).AND.JK < KKENVH(JL))THEN
        ZTAU(JL,KKENVH(JL))=ZTAU(JL,KKENVH(JL))+ PTAU(JL,JK)*&
         &(_ONE_-ZDELP55(JL,JK)/ZDELPT55(JL,JK))
        ZTAU(JL,KKCRITH(JL))=ZTAU(JL,KKCRITH(JL))+PTAU(JL,JK)*&
         &ZDELP55(JL,JK)/ZDELPT55(JL,JK)
        ZDELP = ZDELP + PTAU(JL,JK)*&
         &(ZTAU5(JL,KKCRITH(JL))-ZTAU5(JL,KKENVH(JL)) )/&
         &ZDELPT55(JL,JK)
        ZDELPT=ZDELPT - PTAU(JL,JK)*&
         &(ZTAU5(JL,KKCRITH(JL))-ZTAU5(JL,KKENVH(JL)) )*&
         &ZDELP55(JL,JK)/ZDELPT55(JL,JK)**2      
        PTAU(JL,JK)=_ZERO_
        PAPHM1 (JL,KKCRITH(JL))= PAPHM1 (JL,KKCRITH(JL))+ ZDELPT
        PAPHM1 (JL,KKENVH(JL)) = PAPHM1 (JL,KKENVH(JL)) - ZDELPT
        PAPHM1 (JL,JK) = PAPHM1 (JL,JK) + ZDELP
        PAPHM1 (JL,KKENVH(JL)) = PAPHM1 (JL,KKENVH(JL)) - ZDELP
      ENDIF
    ENDIF
  ENDDO
ENDDO
!  REORGANISATION OF THE STRESS PROFILE
!  IF BREAKING OCCURS AT LOW LEVEL:
DO JL=KIDIA,KFDIA
  IF(LDGWD(JL)) THEN
    PTAU (JL,KKCRITH(JL))=PTAU (JL,KKCRITH(JL))+ZTAU (JL,KKCRITH(JL))
    ZTAU (JL,KKCRITH(JL))=_ZERO_
    PTAU (JL,KKENVH(JL)) =PTAU (JL,KKENVH(JL))+ZTAU (JL,KKENVH(JL))
    ZTAU (JL,KKENVH(JL))=_ZERO_
  ENDIF
ENDDO

DO JK=2,KLEV

!*         1.3    WAVE RICHARDSON NUMBER, NEW WAVE DISPLACEMENT
!*                AND STRESS:  BREAKING EVALUATION AND CRITICAL 
!                 LEVEL

  DO JL=KIDIA,KFDIA
    IF(LDGWD(JL)) THEN

      ZDZ2N  = _ZERO_
      ZALPHA = _ZERO_
      ZSQR   = _ZERO_
      ZB     = _ZERO_
      ZDEL   = _ZERO_

      IF(JK < KKNU2(JL)) THEN
        IF(LLTEST1(JL,JK)) THEN
          PTAU (JL,JK)=_ZERO_
        ELSE
          IF (LLTEST2(JL,JK)) THEN
            PTAU (JL,JK+1)=PTAU (JL,JK+1)+PTAU (JL,JK)
            PTAU (JL,JK)=_ZERO_
          ENDIF
          IF(ZRIW55(JL,JK) < GRCRIT) THEN
            ZNORM(JL)=ZNORM(JL)+ZDZ2N55(JL,JK)*PTAU(JL,JK)
            ZDZ2N=ZDZ2N+ZNORM55(JL,JK)*PTAU(JL,JK)
            PTAU(JL,JK)=_ZERO_
            PVPH (JL,JK)=PVPH (JL,JK)+_TWO_*ZDZ2N*PVPH5(JL,JK)*&
             &ZALPHA55(JL,JK)**2/PSTAB5(JL,JK)
            ZALPHA = ZALPHA +_TWO_*ZDZ2N*ZALPHA55(JL,JK)*&
             &PVPH5(JL,JK)**2/PSTAB5(JL,JK)  
            PSTAB (JL,JK)=PSTAB (JL,JK) -&
             &ZDZ2N*                                &
             &(PVPH5(JL,JK)*ZALPHA55(JL,JK))**2/&
             &PSTAB5(JL,JK)**2
            ZB = ZB - _HALF_*ZALPHA
            ZDEL = ZDEL + _HALF_*ZALPHA/(_TWO_*SQRT(ZDEL55(JL,JK)))
            ZSQR = ZSQR - _TWO_*ZB/ZSQR55(JL,JK)**2
            ZSQR = ZSQR - 4._JPRB*ZDEL/ZSQR55(JL,JK)**2/GRCRIT
          ELSE
            ZDZ2 (JL,JK)=ZDZ2 (JL,JK)+ZNORM55(JL,JK)*PTAU(JL,JK)
            ZNORM (JL)=ZNORM (JL)+ZDZ25(JL,JK)*PTAU(JL,JK)
            PTAU (JL,JK)=_ZERO_
          ENDIF
          PRI(JL,JK)=PRI(JL,JK)+ZSQR/(_TWO_*ZSQR55(JL,JK))
        ENDIF
      ENDIF
    ENDIF
  ENDDO

!*         1.2    WAVE DISPLACEMENT AT NEXT LEVEL.


!OCL  VCT(CEX)
  DO JL=KIDIA,KFDIA
    IF(LDGWD(JL)) THEN

      ZS2 = _ZERO_

      IF(JK < KKNU2(JL)) THEN
        PTAU(JL,JK+1)=PTAU(JL,JK+1)+ ZDZ2 (JL,JK)/ZS255(JL,JK)
        ZS2 = ZS2 - ZDZ2 (JL,JK)*ZTAU55(JL,JK+1)/ZS255(JL,JK)**2
        ZDZ2(JL,JK)=_ZERO_
        IF (ZNORM55(JL,JK) >= GSSEC) THEN
          ZNORM (JL) = ZNORM (JL) + ZS2
        ENDIF
        PSTAB(JL,JK) = PSTAB(JL,JK) + ZKDRAG*ZNORM (JL)*&
         &PRHO5(JL,JK)*PVPH5(JL,JK)*ZORO5(JL)/&
         &(_TWO_*SQRT(PSTAB5(JL,JK)))
        ZORO (JL) = ZORO (JL) + ZKDRAG*ZNORM (JL)*&
         &PRHO5(JL,JK)*PVPH5(JL,JK)*SQRT(PSTAB5(JL,JK))
        PVPH (JL,JK) = PVPH (JL,JK) + ZKDRAG*ZNORM (JL)*&
         &PRHO5(JL,JK)*ZORO5(JL)*SQRT(PSTAB5(JL,JK))
        PRHO (JL,JK) = PRHO (JL,JK) + ZKDRAG*ZNORM (JL)*&
         &PVPH5(JL,JK)*ZORO5(JL)*SQRT(PSTAB5(JL,JK))     
        ZNORM (JL)=_ZERO_
      ENDIF
    ENDIF
  ENDDO


!*         1.1    CONSTANT WAVE STRESS UNTIL TOP OF THE
!                 BLOCKING LAYER.

  DO JL=KIDIA,KFDIA
    IF(LDGWD(JL)) THEN
      IF(JK >= KKNU2(JL)) THEN
        ZTAU (JL,KLEV+1) = ZTAU (JL,KLEV+1) + PTAU (JL,JK)
        PTAU (JL,JK) = _ZERO_
      ENDIF
    ENDIF
  ENDDO

ENDDO


!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

DO JL=KIDIA,KFDIA
  IF(LDGWD(JL)) THEN
    IF (PHSTD(JL) < _ONE_) THEN
      ZS15=_ONE_
    ELSE
      ZS15=PHSTD(JL)
    ENDIF
    PTAU (JL,KLEV+1) = PTAU (JL,KLEV+1) + ZTAU (JL,KLEV+1)
    ZTAU (JL,KLEV+1) = _ZERO_
    PTAU (JL,KKNU(JL)+1) = PTAU (JL,KKNU(JL)+1) +ZTAU (JL,KKNU(JL)+1)
    ZTAU (JL,KKNU(JL)+1) = _ZERO_
    PDMOD (JL) = PDMOD (JL) + 0.25_JPRB*PSIG(JL)*ZORO(JL)/ZS15
    ZORO (JL) = _ZERO_
  ENDIF
ENDDO

RETURN
END SUBROUTINE GWPROFILAD
