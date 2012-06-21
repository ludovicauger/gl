      SUBROUTINE PPUV10MAD(
     &                  KPROMA,KIDIA,KFDIA,KFLEV,
     &                  PUB5,PVB5,PAPHI5,
     &                  PUB,PVB,PAPHI,
     &                  PRI5,PBN5,PBM5,
     &                  PBN,PBM,
     &                  PU10M,PV10M)

!**** *PPUV10MAD* - ADJOINT OF TANGENT LINEAR OF POST-PROCESSED
!                   10 METRES WIND

!     PURPOSE
!     -------
!          COMPUTE THE ADJOINT OF TANGENT LINEAR OF THE WIND
!          AT 10 METRES

!**   INTERFACE
!     ---------
!       *CALL* *PPUV10MAD(
!     C                 KPROMA,KIDIA,KFDIA,NFLEVG,
!     I                 PUF5(1,NFLEVG),PVF5(1,NFLEVG),PAPHI5(1,NFLEVG),
!     O                 PUF(1,NFLEVG),PVF(1,NFLEVG),PAPHI(1,NFLEVG),
!     I                 PRI5,PBN5,ZBM5,
!     O                 PBN,ZBM,
!     I                 PU10M,PV10M)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KIDIA                     - INDEX OF START POINT              (INPUT-C)
!        KFDIA                     - INDEX OF END   POINT              (INPUT-C)
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        PAPHI(KPROMA)             - GEOPOTENTIAL LOWER MODEL
!                                    LEVEL                             (INPUT)
!        PUB(KPROMA)               - MODEL VALUE OF THE U-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                             (INPUT)
!        PVB(KPROMA)               - MODEL VALUE OF THE V-WIND
!                                    COMPONENT AT THE OBSERVATION
!                                    POINT                             (INPUT)
!        PRI(KPROMA)               - RICHARSON NUMBER                  (OUTPUT)
!        PBN(KPROMA)               - NEUTRAL COEFFICIENT               (OUTPUT)
!        PBM(KPROMA)               - MOMENTUM COEFFICIENT              (OUTPUT)
!        PU10M(KPROMA)             - POST-PROCESSED U-COMPONENT      (OUTPUT)   T)
!        PV10M(KPROMA)             - POST-PROCESSED V-COMPONENT      (OUTPUT)   T)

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
!        M.Hamrud   : 95-09-25 Some cleaning, vectorization problems
!        L. Isaksen : 96-02-20  NFLEV --> NFLEVG
!     ------------------------------------------------------------------



      USE YOMCST   , ONLY : RG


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


!*         2.      ADJOINT COMPUTATION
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

          ZRED=0.
          ZCBN=0.
          ZCBS=0.
          ZCBU=0.
          ZRAT=0.
          PVB(JL)=PVB(JL)+ZRED5*PV10M(JL)
          ZRED=ZRED+PVB5(JL)*PV10M(JL)
          PUB(JL)=PUB(JL)+ZRED5*PU10M(JL)
          ZRED=ZRED+PUB5(JL)*PU10M(JL)
          IF(PRI5(JL).GE.0.) THEN
            ZCBN=ZCBN+1./PBM5(JL)*ZRED
            ZCBS=ZCBS+1./PBM5(JL)*ZRED
            PBM(JL)=PBM(JL)-(ZCBN5+ZCBS5)/PBM5(JL)**2*ZRED
          ELSE
            ZCBN=ZCBN+1./PBM5(JL)*ZRED
            ZCBU=ZCBU+1./PBM5(JL)*ZRED
            PBM(JL)=PBM(JL)-(ZCBN5+ZCBU5)/PBM5(JL)**2*ZRED
          ENDIF
          PBN(JL)=PBN(JL)-1./(1.+(EXP(PBN5(JL)-PBM5(JL))-1.)*ZRAT5)*
     &     EXP(PBN5(JL)-PBM5(JL))*ZRAT5*ZCBU
          PBM(JL)=PBM(JL)+1./(1.+(EXP(PBN5(JL)-PBM5(JL))-1.)*ZRAT5)*
     &     EXP(PBN5(JL)-PBM5(JL))*ZRAT5*ZCBU
          ZRAT=ZRAT-1./(1.+(EXP(PBN5(JL)-PBM5(JL))-1.)*ZRAT5)*
     &     (EXP(PBN5(JL)-PBM5(JL))-1.)*ZCBU
          PBN(JL)=PBN(JL)-ZRAT5*ZCBS
          PBM(JL)=PBM(JL)+ZRAT5*ZCBS
          ZRAT=ZRAT-(PBN5(JL)-PBM5(JL))*ZCBS
          PBN(JL)=PBN(JL)+1./(1.+(EXP(PBN5(JL))-1.)*ZRAT5)*
     &     EXP(PBN5(JL))*ZRAT5*ZCBN
          ZRAT=ZRAT+1./(1.+(EXP(PBN5(JL))-1.)*ZRAT5)*
     &     (EXP(PBN5(JL))-1.)*ZCBN
          PAPHI(JL)=PAPHI(JL)-ZHUV/PAPHI5(JL)**2*ZRAT
        ELSE
          PUB(JL)=PUB(JL)+PU10M(JL)
          PVB(JL)=PVB(JL)+PV10M(JL)
        ENDIF
        PU10M(JL)=0.
        PV10M(JL)=0.
      ENDDO

!     -----------------------------------------------------------

      RETURN
      END SUBROUTINE PPUV10MAD



