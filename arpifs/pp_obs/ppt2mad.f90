      SUBROUTINE PPT2MAD(
     &                 KPROMA,KIDIA,KFDIA,KFLEV,
     &                 PQ5,PAPHI5,
     &                 PQ,PAPHI,
     &                 PCPTGZ5,PCPTS5,
     &                 PCPTGZ,PCPTS,
     &                 PRI5,PBN5,PBH5,
     &                 PBN,PBH,
     &                 PT2M)

!**** *PPT2MAD* - AJOINT OF TANGENT LINEAR OF 2 METRES TEMPERATURE

!     PURPOSE
!     -------
!          COMPUTE THE ADJOINT OF TANGENT LINEAR OF THE INTERPOLATED
!          TEMPERATURE AT 2 METRES

!**   INTERFACE
!     ---------
!       *CALL* *PPT2MAD(
!     C               KPROMA,KIDIA,KFDIA,NFLEVG,
!     I               PQF5(1,NFLEVG),PAPHI5(1,NFLEVG),
!     I               PQF(1,NFLEVG),PAPHI(1,NFLEVG),
!     I               PCPTGZ5,PCPTS5,
!     I               PCPTGZ,PCPTS,
!     I               PRI5,PBN5,PBH5,
!     I               PBN,PBH,
!     O               PT2M)

!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA            - HORIZONTAL DIMENSION.                   (INPUT-C)
!        KIDIA             - INDEX OF START POINT                    (INPUT-C)
!        KFDIA             - INDEX OF END   POINT                    (INPUT-C)
!        KFLEV             - NUMBER OF INPUT PRESSURE LEVELS         (INPUT-C)
!        PQ(KPROMA)        - SPECIFIC HUMIDITY               Kg/Kg   (INPUT)
!        PAPHI(KPROMA)     - GEOPOTENTIAL MODEL LEVELS     M**2/S**2 (INPUT)
!        PCPTGZ(KPROMA)    - STATIC ENERGY LOWER LEVEL     M**2/S**2 (INPUT)
!        PCPTS(KPROMA)     - STATIC ENERGY AT THE SURFACE  M**2/S**2 (INPUT)
!        PRI(KPROMA)       - RICHARSON NUMBER                        (OUTPUT)
!        PBN(KPROMA)       - NEUTRAL COEFFICIENT                     (OUTPUT)
!        PBH(KPROMA)       - HEAT COEFFICIENT                        (OUTPUT)
!        PT2M(KPROMA)      - POST-PROCESSED TEMPERATUE               (OUTPUT)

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
!        E. Andersson 97-04-10  Change back from 15m to 2m.
!     ------------------------------------------------------------------



      USE YOMCST   , ONLY : RG       ,RCPD
      USE YOETHF   , ONLY : RVTMP2


      REAL PQ5(KPROMA)
      REAL PQ(KPROMA)
      REAL PAPHI5(KPROMA)
      REAL PAPHI(KPROMA)
      REAL PCPTGZ5(KPROMA)
      REAL PCPTGZ(KPROMA)
      REAL PCPTS5(KPROMA)
      REAL PCPTS(KPROMA)
      REAL PRI5(KPROMA)
      REAL PBN5(KPROMA)
      REAL PBN(KPROMA)
      REAL PBH5(KPROMA)
      REAL PBH(KPROMA)
      REAL PT2M(KPROMA)

!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------
      ZHTQ=2.*RG


!     2.    ADJOINT COMPUTATION

      DO JL=KIDIA,KFDIA
        ZRAT5=ZHTQ/PAPHI5(JL)
        ZCBN5=LOG(1.+(EXP(PBN5(JL))-1.)*ZRAT5)
        ZCBS5=-(PBN5(JL)-PBH5(JL))*ZRAT5
        ZCBU5=-LOG(1.+(EXP(PBN5(JL)-PBH5(JL))-1.)*ZRAT5)
        IF(PRI5(JL).GE.0.) THEN
          ZRED5=(ZCBN5+ZCBS5)/PBH5(JL)
        ELSE
          ZRED5=(ZCBN5+ZCBU5)/PBH5(JL)
        ENDIF
        ZH2M5=PCPTS5(JL)+ZRED5*(PCPTGZ5(JL)-PCPTS5(JL))

        ZH2M=0.
        ZRED=0.
        ZCBN=0.
        ZCBS=0.
        ZCBU=0.
        ZRAT=0.
        ZH2M=ZH2M+1./(RCPD*(1.+RVTMP2*PQ5(JL)))*PT2M(JL)
        PQ(JL)=PQ(JL)-(ZH2M5-ZHTQ)/(RCPD*(1.+RVTMP2*PQ5(JL))**2)
     &          *RVTMP2*PT2M(JL)
        PCPTS(JL)=PCPTS(JL)+(1.-ZRED5)*ZH2M
        PCPTGZ(JL)=PCPTGZ(JL)+ZRED5*ZH2M
        ZRED=ZRED+(PCPTGZ5(JL)-PCPTS5(JL))*ZH2M
        IF(PRI5(JL).GE.0.) THEN
          ZCBN=ZCBN+1./PBH5(JL)*ZRED
          ZCBS=ZCBS+1./PBH5(JL)*ZRED
          PBH(JL)=PBH(JL)-(ZCBN5+ZCBS5)/PBH5(JL)**2*ZRED
        ELSE
          ZCBN=ZCBN+1./PBH5(JL)*ZRED
          ZCBU=ZCBU+1./PBH5(JL)*ZRED
          PBH(JL)=PBH(JL)-(ZCBN5+ZCBU5)/PBH5(JL)**2*ZRED
        ENDIF
        PBN(JL)=PBN(JL)-1./(1.+(EXP(PBN5(JL)-PBH5(JL))-1.)*ZRAT5)*
     &        EXP(PBN5(JL)-PBH5(JL))*ZRAT5*ZCBU
        PBH(JL)=PBH(JL)+1./(1.+(EXP(PBN5(JL)-PBH5(JL))-1.)*ZRAT5)*
     &        EXP(PBN5(JL)-PBH5(JL))*ZRAT5*ZCBU
        ZRAT=ZRAT-1./(1.+(EXP(PBN5(JL)-PBH5(JL))-1.)*ZRAT5)
     &       *(EXP(PBN5(JL)-PBH5(JL))-1.)*ZCBU
        PBN(JL)=PBN(JL)-ZRAT5*ZCBS
        PBH(JL)=PBH(JL)+ZRAT5*ZCBS
        ZRAT=ZRAT-(PBN5(JL)-PBH5(JL))*ZCBS
        PBN(JL)=PBN(JL)+1./(1.+(EXP(PBN5(JL))-1.)*ZRAT5)*
     &        EXP(PBN5(JL))*ZRAT5*ZCBN
        ZRAT=ZRAT+1./(1.+(EXP(PBN5(JL))-1.)*ZRAT5)*
     &        (EXP(PBN5(JL))-1.)*ZCBN
        PAPHI(JL)=PAPHI(JL)-ZHTQ/PAPHI5(JL)**2*ZRAT
      ENDDO

!     ----------------------------------------------------------

      RETURN
      END SUBROUTINE PPT2MAD
