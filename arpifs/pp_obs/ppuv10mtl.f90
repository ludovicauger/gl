      SUBROUTINE PPUV10MTL(
     &                  KPROMA,KIDIA,KFDIA,KFLEV,
     &                  PUB5,PVB5,PAPHI5,
     &                  PUB,PVB,PAPHI,
     &                  PRI5,PBN5,PBM5,
     &                  PBN,PBM,
     &                  PU10M,PV10M)

!**** *PPUV10MTL* - TANGENT LINEAR OF POST-PROCESSED 10 METRES WIND

!     PURPOSE
!     -------
!          COMPUTE THE TANGENT LINEAR OF THE WIND
!          AT 10 METRES

!**   INTERFACE
!     ---------
!       *CALL* *PPUV10MTL(
!     C                 KPROMA,KIDIA,KFDIA,NFLEVG,
!     R                 PUF5(1,NFLEVG),PVF5(1,NFLEVG),PAPHI5(1,NFLEVG),
!     I                 PUF(1,NFLEVG),PVF(1,NFLEVG),PAPHI(1,NFLEVG),
!     R                 PRI5,PBN5,ZBM5,
!     I                 PBN,PBM,
!     O                 PU10M,PV10M)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA                    - HORIZONTAL DIMENSION.           (INPUT-C)
!        KIDIA                     - INDEX OF START POINT            (INPUT-C)
!        KFDIA                     - INDEX OF END   POINT            (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS (INPUT-C)
!        PAPHI(KPROMA)             - GEOPOTENTIAL LOWER MODEL
!                                    LEVEL                           (INPUT)
!        PUB(KPROMA)               - MODEL VALUE OF THE U-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                           (INPUT)
!        PVB(KPROMA)               - MODEL VALUE OF THE V-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                           (INPUT)
!        PRI(KPROMA)               - RICHARSON NUMBER                (OUTPUT)
!        PBN(KPROMA)               - NEUTRAL COEFFICIENT             (OUTPUT)
!        PBM(KPROMA)               - MOMENTUM COEFFICIENT            (OUTPUT)
!        PU10M(KPROMA)             - POST-PROCESSED U-COMPONENT      (OUTPUT)
!        PV10M(KPROMA)             - POST-PROCESSED V-COMPONENT      (OUTPUT)

!        IMPLICIT ARGUMENTS :  NONE.
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        NONE

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        CARLA CARDINALI *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL   : 92-05-22
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RG       ,R


      REAL PUB5(KPROMA)
      REAL PUB(KPROMA)
      REAL PVB5(KPROMA)
      REAL PVB(KPROMA)
      REAL PAPHI5(KPROMA)
      REAL PAPHI(KPROMA)
      REAL PRI5(KPROMA)
      REAL PBN5(KPROMA)
      REAL PBN(KPROMA)
      REAL PBM5(KPROMA)
      REAL PBM(KPROMA)
      REAL PU10M(KPROMA)
      REAL PV10M(KPROMA)


!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------


      ZHUV=10.*RG

!*         2.      WIND INTERPOLATION.
!                  -------------------
      DO JL=KIDIA,KFDIA
        IF (ZHUV.LT.PAPHI5(JL)) THEN
          ZRAT5=ZHUV/PAPHI5(JL)
          ZCBN5=LOG(1.+(EXP(PBN5(JL))-1.)*ZRAT5)
          ZCBS5=-(PBN5(JL)-PBM5(JL))*ZRAT5
          ZCBU5=-LOG(1.+(EXP(PBN5(JL)-PBM5(JL))-1.)*ZRAT5)
          IF(PRI5(JL).GE.0.) THEN
            ZRED5=(ZCBN5+ZCBS5)/PBM5(JL)
          ELSE
            ZRED5=(ZCBN5+ZCBU5)/PBM5(JL)
          ENDIF

          ZRAT=-ZHUV/PAPHI5(JL)**2*PAPHI(JL)
          ZCBN=1./(1.+(EXP(PBN5(JL))-1.)*ZRAT5)*
     &     ( EXP(PBN5(JL))*ZRAT5*PBN(JL)
     &   +(EXP(PBN5(JL))-1.)*ZRAT )
          ZCBS=-(PBN(JL)-PBM(JL))*ZRAT5
     &     -(PBN5(JL)-PBM5(JL))*ZRAT
          ZCBU=-1./(1.+(EXP(PBN5(JL)-PBM5(JL))-1.)*ZRAT5)*
     &     (  EXP(PBN5(JL)-PBM5(JL))*ZRAT5*(PBN(JL)-PBM(JL))
     &     +(EXP(PBN5(JL)-PBM5(JL))-1.)*ZRAT )
          IF(PRI5(JL).GE.0.) THEN
            ZRED=(ZCBN+ZCBS)/PBM5(JL)
     &       -(ZCBN5+ZCBS5)/PBM5(JL)**2*PBM(JL)
          ELSE
            ZRED=(ZCBN+ZCBU)/PBM5(JL)
     &           -(ZCBN5+ZCBU5)/PBM5(JL)**2*PBM(JL)
          ENDIF
          PU10M(JL)=ZRED5*PUB(JL)
     &     +PUB5(JL)*ZRED
          PV10M(JL)=ZRED5*PVB(JL)
     &     +PVB5(JL)*ZRED
        ELSE
          PU10M(JL)=PUB(JL)
          PV10M(JL)=PVB(JL)
        ENDIF
      ENDDO

!     -----------------------------------------------------------

      RETURN
      END SUBROUTINE PPUV10MTL
