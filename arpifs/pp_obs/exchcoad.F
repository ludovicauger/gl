      SUBROUTINE EXCHCOAD(
     &                    KPROMA,KIDIA,KFDIA,KFLEV,
     &                    PQ5,PT5,PAPHI5,PAPHIH5,PR5,PTS5,
     &                    PQ,PT,PAPHI,PAPHIH,PR,PTS,
     &                    PUB5,PVB5,PAZO5,
     &                    PUB,PVB,PAZO,
     &                    PWET5,PQS5,
     &                    PWET,PQS,
     &                    PRI5,
     &                    PBN,PBM,PBH)

!**** *EXCHCOAD* - ADJOINT OF TANGENT LINEAR OF
!                  THE EXCHANGE COEFFICIENTS

!     PURPOSE
!     -------
!          COMPUTE THE ADJOINT OF THE TANGENT LINEAR
!          OF DRAG COEFFICIENT FOR MOMENTUM AND HEAT
!          AND OF THE RICHARDSON NUMBER


!**   INTERFACE
!     ---------
!        EXPLICIT ARGUMENTS
!        ------------------

!        KPROMA                    - HORIZONTAL DIMENSION.             (INPUT-C)
!        KIDIA                     - INITIAL POINT
!        KFDIA                     - FINAL POINT
!        KFLEV                     - NUMBER OF INPUT PRESSURE LEVELS   (INPUT-C)
!        PQ(KPROMA)                - SPECIFIC HUMIDITY ON THE LOWER
!                                    LEVEL.                            (INPUT)
!        PT(KPROMA)                - TEMPERATURE ON THE LOWER LEVEL    (INPUT)
!        PAPHI(KPROMA)             - GEOPOTENTIAL LOWER MODEL LEVEL    (INPUT)
!        PTS(KPROMA)               - SURFACE TEMPERATURE               (INPUT)
!        PUB(KPROMA)               - U-WIND COMPONENT                  (INPUT)
!        PVB(KPROMA)               - V-WIND COMPONENT                  (INPUT)
!        PAZO(KPROMA)              - ROUGHNESS DISTRIBUTION            (INPUT)
!        PWET(KPROMA)              - SOIL HUMIDITY                     (INPUT)
!        PQS(KPROMA)               - SURFACE SATURATION HUMIDITY       (INPUT)
!        PRI(KPROMA)               - RICHARSON NUMBER                  (INPUT)
!        PBN(KPROMA)               - NEUTRAL COEFFICIENT               (OUTPUT)
!        PBM(KPROMA)               - MOMENTUM COEFFICIENT              (OUTPUT)
!        PBH(KPROMA)               - HEAT COEFFICIENT                  (OUTPUT)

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
!        ORIGINAL : 92-05-22
!        M.Hamrud : 95-09-25 Some cleaning, vectorization problems
!        MODIFICATION : P. MOLL   18 juillet  1996 ACHMT transplantation
!        MODIFICATION : F. VEERSE 11 novembre 1997 Bug correction
!     ------------------------------------------------------------------



      USE YOMCST   , ONLY : RG       ,RD       ,RV       ,RCPD     ,
     &            RKAPPA   ,RETV
      USE YOETHF   , ONLY : RVTMP2
      USE YOEVDF   , ONLY : RKAP     ,REPDU2
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMPHY0  , ONLY : USURIC
      USE YOECLD   , ONLY : REPSEC

      IMPLICIT LOGICAL(L)

      REAL PQ5(KPROMA)
      REAL PQ(KPROMA)
      REAL PT5(KPROMA)
      REAL PT(KPROMA)
      REAL PAPHI5(KPROMA)
      REAL PAPHI(KPROMA)
      REAL PTS5(KPROMA)
      REAL PTS(KPROMA)
      REAL PUB5(KPROMA)
      REAL PUB(KPROMA)
      REAL PVB5(KPROMA)
      REAL PVB(KPROMA)
      REAL PAZO5(KPROMA)
      REAL PAZO(KPROMA)
      REAL PWET5(KPROMA)
      REAL PWET(KPROMA)
      REAL PQS5(KPROMA)
      REAL PQS(KPROMA)
      REAL PRI5(KPROMA)
      REAL PBN(KPROMA)
      REAL PBM(KPROMA)
      REAL PBH(KPROMA)
      REAL ZRTI(KPROMA),PAPHIH(KPROMA),PR(KPROMA),ZRS(KPROMA)
      REAL ZRTI5(KPROMA),PAPHIH5(KPROMA),PR5(KPROMA),ZRS5(KPROMA)
      REAL ZDFI(KPROMA),ZDFI5(KPROMA)


!     1.     DEFINITION OF THE CONSTANTS
!            ---------------------------


!*    1.1    PHYSICAL CONSTANTS

      ZRVMD=RV-RD

!     TAKEN FROM COMMON DECKS

!*    1.2  *RKAP* IS THE VON KARMAN CONSTANT, *ZB,* *ZC* AND *ZD* ARE
!          CONSTANTS FOR FORMULAE FOR STABILITY DEPENDENCY
!          RESPECTIVELY   NEAR THE NEUTRAL, IN THE UNSTABLE AND IN THE
!          STABLE CASE.

      ZB=5.
      ZC=5.
      ZD=5.

!*    1.3    SECURITY PARAMETER.
!            *REPDU2* IS A MINIMUM SQUARED WIND INCREMENT
!            TO AVOID DIVIDING BY ZERO IN THE *RICHARDSON NUMBER'S  A
!            CALCULATION.
!            *REPSEC* IS A MINIMUM VALUE FOR DRAG COEFFICIENTS.
      REPSEC=1.E-02

!*    1.4     COMPUTATIONAL CONSTANTS.

      ZCONS1=3.*ZB*ZC
      ZCONS2=2.*ZB
      ZCONS3=3.*ZB
      ZCONS4=1./RKAP**2


!*      2.1      ADJOINT COMPUTATION

      DO JL=KIDIA,KFDIA
        ZDU25=PUB5(JL)**2+PVB5(JL)**2
        IF(ZDU25.GT.REPDU2) THEN
          ZDU25=ZDU25
        ELSE
          ZDU25=REPDU2
        ENDIF
        ZDPHI5=PAPHI5(JL)/RCPD
        ZTVD5=(PT5(JL)+ZDPHI5/(1.+RVTMP2*PQ5(JL)))*(1.+RETV*PQ5(JL))
        ZTVS5=PTS5(JL)*(1.+RETV*PWET5(JL)*PQS5(JL))

        IF(.NOT.LECMWF)THEN
! achmt Ri number
          ZRS5(JL)=RD+ZRVMD*PQS5(JL)
          ZDFI5(JL)=PAPHI5(JL)-PAPHIH5(JL)
          ZRTI5(JL)=2./(PR5(JL)*PT5(JL)+RKAPPA*ZDFI5(JL)
     &     +ZRS5(JL)*PTS5(JL))
          ZRIV5=ZDFI5(JL)*(PR5(JL)*PT5(JL)+RKAPPA
     &     *ZDFI5(JL)-ZRS5(JL)*PTS5(JL))*ZRTI5(JL)
          ZRI5=ZRIV5/ZDU25
          ZRI5=ZRI5/(1.+MAX(0.,ZRI5)*USURIC)

        ENDIF

        ZCDN15=LOG(1.+PAPHI5(JL)/(RG*PAZO5(JL)))
        ZCDN5=(RKAP/ZCDN15)**2
        IF(PRI5(JL).GE.0.) THEN
          ZSCF5=SQRT(1.+ZD*PRI5(JL))
          ZCFM5=ZCDN5*(1./(1.+ZCONS2*PRI5(JL)/ZSCF5))
          ZCFH5=ZCDN5*(1./(1.+ZCONS3*PRI5(JL)*ZSCF5))
        ELSE
          ZUCF15=SQRT(-PRI5(JL)*(1.+PAPHI5(JL)/(RG*PAZO5(JL))))
          ZUCF5=1./(1.+ZCONS1*ZCDN5*ZUCF15)
          ZCFM5=ZCDN5*(1.-ZCONS2*PRI5(JL)*ZUCF5)
          ZCFH5=ZCDN5*(1.-ZCONS3*PRI5(JL)*ZUCF5)
        ENDIF
        ZCFM15=SQRT(ZCFM5*ZCONS4)
        IF(ZCFM15.GT.REPSEC) THEN
          ZCFM15=ZCFM15
        ELSE
          ZCFM15=REPSEC
        ENDIF
        ZCFH15=ZCFH5*ZCONS4/ZCFM15
        IF(ZCFH15.GT.REPSEC) THEN
          ZCFH15=ZCFH15
        ELSE
          ZCFH15=REPSEC
        ENDIF

        ZCFH1=0.
        ZCFM1=0.
        ZCDN= 0.
        ZCFH= 0.
        ZCFM= 0.
        ZSCF= 0.
        ZUCF= 0.
        ZUCF1=0.
        ZCDN1=0.
        ZDPHI=0.
        ZRI= 0.
        ZRIV= 0.
        ZTVS= 0.
        ZTVD= 0.
        ZDU2= 0.
        ZCFH1=ZCFH1-1./ZCFH15**2*PBH(JL)
        ZCFM1=ZCFM1-1./ZCFM15**2*PBM(JL)
        ZCDN=ZCDN-RKAP/(2.*SQRT(ZCDN5)*ZCDN5)*PBN(JL)
        IF(ZCFH15.GT.REPSEC)THEN
          ZCFH=ZCFH+ZCONS4/ZCFM15*ZCFH1
          ZCFM1=ZCFM1-ZCFH5*ZCONS4/ZCFM15**2*ZCFH1
        ENDIF
        IF(ZCFM15.GT.REPSEC)THEN
          ZCFM=ZCFM+ZCONS4/(2.*ZCFM15)*ZCFM1
        ENDIF
        IF(PRI5(JL).GE.0.) THEN
          ZCDN=ZCDN+(1./(1.+ZCONS3*PRI5(JL)*ZSCF5))*ZCFH
          ZRI=ZRI-ZCDN5/(1.+ZCONS3*PRI5(JL)*ZSCF5)**2
     &     *ZCONS3*ZSCF5*ZCFH
          ZSCF=ZSCF-ZCDN5/(1.+ZCONS3*PRI5(JL)*ZSCF5)**2
     &     *ZCONS3*PRI5(JL)*ZCFH
          ZCDN=ZCDN+(1./(1.+ZCONS2*PRI5(JL)/ZSCF5))*ZCFM
          ZRI=ZRI-ZCDN5/(1.+ZCONS2*PRI5(JL)/ZSCF5)**2
     &     *ZCONS2/ZSCF5*ZCFM
          ZSCF=ZSCF+ZCDN5/(1.+ZCONS2*PRI5(JL)/ZSCF5)**2
     &     *ZCONS2*PRI5(JL)/ZSCF5**2*ZCFM
          ZRI=ZRI+ZD/(2.*ZSCF5)*ZSCF
        ELSE
          ZCDN=ZCDN+(1.-ZCONS3*PRI5(JL)*ZUCF5)*ZCFH
          ZRI=ZRI-ZCDN5*ZCONS3*ZUCF5*ZCFH
          ZUCF=ZUCF-ZCDN5*ZCONS3*PRI5(JL)*ZCFH
          ZCDN=ZCDN+(1.-ZCONS2*PRI5(JL)*ZUCF5)*ZCFM
          ZRI=ZRI-ZCDN5*ZCONS2*ZUCF5*ZCFM
          ZUCF=ZUCF-ZCDN5*ZCONS2*PRI5(JL)*ZCFM
          ZCDN=ZCDN-ZUCF5**2*ZCONS1*ZUCF15*ZUCF
          ZUCF1=ZUCF1-ZUCF5**2*ZCONS1*ZCDN5*ZUCF
          ZRI=ZRI-1./(2.*ZUCF15)*(1.+PAPHI5(JL)
     &     /(RG*PAZO5(JL)))*ZUCF1
          PAPHI(JL)=PAPHI(JL)-1./(2.*ZUCF15)*
     &     PRI5(JL)/(RG*PAZO5(JL))*ZUCF1
          PAZO(JL)=PAZO(JL)+1./(2.*ZUCF15)*
     &     PRI5(JL)*PAPHI5(JL)/(RG*PAZO5(JL)**2)*ZUCF1
        ENDIF
        ZCDN1=ZCDN1-2.*(RKAP/ZCDN15)*RKAP/ZCDN15**2*ZCDN
        PAPHI(JL)=PAPHI(JL)+1./(RG*PAZO5(JL))
     &   /(1.+PAPHI5(JL)/(RG*PAZO5(JL)))*ZCDN1
        PAZO(JL)=PAZO(JL)-PAPHI5(JL)/(RG*PAZO5(JL)**2)
     &   /(1.+PAPHI5(JL)/(RG*PAZO5(JL)))*ZCDN1

        IF(.NOT.LECMWF)THEN
! achmt Ri number
          ZRTI(JL)=0.
          ZDFI(JL)=0.
          ZRS(JL)=0.
          IF(ZRI5.GT.0.)THEN
            ZRI=ZRI/(1.+ZRI5*USURIC)**2
          ENDIF
          ZDU2=ZDU2-ZRIV5*ZRI/ZDU25**2
          ZRIV=ZRIV+ZDU25*ZRI/ZDU25**2
          ZRI=0.
          PT(JL)=PT(JL)+ZDFI5(JL)*PR5(JL)*ZRTI5(JL)*ZRIV
          PR(JL)=PR(JL)+ZDFI5(JL)*PT5(JL)*ZRTI5(JL)*ZRIV
          ZDFI(JL)=ZDFI(JL)+ZDFI5(JL)*RKAPPA*ZRTI5(JL)*ZRIV
          ZRS(JL)=ZRS(JL)+ZDFI5(JL)*PTS5(JL)*ZRTI5(JL)*ZRIV
          PTS(JL)=PTS(JL)+ZDFI5(JL)*ZRS5(JL)*ZRTI5(JL)*ZRIV
          ZRTI(JL)=ZRTI(JL)+
     &     ZDFI5(JL)*(PR5(JL)*PT5(JL)+RKAPPA
     &     *ZDFI5(JL)-ZRS5(JL)*PTS5(JL))*ZRIV
          ZDFI(JL)=ZDFI(JL)+(PR5(JL)*PT5(JL)+RKAPPA
     &     *ZDFI5(JL)-ZRS5(JL)*PTS5(JL))*ZRTI5(JL)*ZRIV
          ZRIV=0.
          PR(JL)=PR(JL)-2.*PT5(JL)*ZRTI(JL)
     &     /(PR5(JL)*PT5(JL)+RKAPPA*ZDFI5(JL)
     &     +ZRS5(JL)*PTS5(JL))**2.
          PT(JL)=PT(JL)-2.*PR5(JL)*ZRTI(JL)
     &     /(PR5(JL)*PT5(JL)+RKAPPA*ZDFI5(JL)
     &     +ZRS5(JL)*PTS5(JL))**2.
          ZDFI(JL)=ZDFI(JL)-2.*RKAPPA*ZRTI(JL)
     &     /(PR5(JL)*PT5(JL)+RKAPPA*ZDFI5(JL)
     &     +ZRS5(JL)*PTS5(JL))**2.
          ZRS(JL)=ZRS(JL)-2.*PTS5(JL)*ZRTI(JL)
     &     /(PR5(JL)*PT5(JL)+RKAPPA*ZDFI5(JL)
     &     +ZRS5(JL)*PTS5(JL))**2.
          PTS(JL)=PTS(JL)-2.*ZRS5(JL)*ZRTI(JL)
     &     /(PR5(JL)*PT5(JL)+RKAPPA*ZDFI5(JL)
     &     +ZRS5(JL)*PTS5(JL))**2.
          ZRTI(JL)=0.
          PAPHI(JL)=PAPHI(JL)+ZDFI(JL)
          PAPHIH(JL)=PAPHIH(JL)-ZDFI(JL)
          ZDFI(JL)=0.
          PQS(JL)=PQS(JL)+ZRVMD*ZRS(JL)
          ZRS(JL)=0.

        ENDIF

        PAPHI(JL)=PAPHI(JL)+(1.-ZTVS5/ZTVD5)/ZDU25*ZRI
        ZTVS=ZTVS-PAPHI5(JL)/ZTVD5/ZDU25*ZRI
        ZTVD=ZTVD+PAPHI5(JL)*ZTVS5/ZTVD5**2/ZDU25*ZRI
        ZDU2=ZDU2-PAPHI5(JL)*(1.-ZTVS5/ZTVD5)/ZDU25**2*ZRI
        PTS(JL)=PTS(JL)+(1.+RETV*PWET5(JL)*PQS5(JL))*ZTVS
        PWET(JL)=PWET(JL)+PTS5(JL)*RETV*PQS5(JL)*ZTVS
        PQS(JL)=PQS(JL)+PTS5(JL)*RETV*PWET5(JL)*ZTVS
        PT(JL)=PT(JL)+(1.+RETV*PQ5(JL))*ZTVD
        ZDPHI=ZDPHI+1./(1.+RVTMP2*PQ5(JL))*(1.+RETV*PQ5(JL))*ZTVD
        PQ(JL)=PQ(JL)+( PT5(JL)*RETV-ZDPHI5*RVTMP2
     &   *(1.+RETV*PQ5(JL))/(1.+RVTMP2*PQ5(JL))**2
     &   +ZDPHI5/(1.+RVTMP2*PQ5(JL))*RETV )*ZTVD
        PAPHI(JL)=PAPHI(JL)+ZDPHI/RCPD
        IF(ZDU25.GT.REPDU2)THEN
          PUB(JL)=PUB(JL)+2.*PUB5(JL)*ZDU2
          PVB(JL)=PVB(JL)+2.*PVB5(JL)*ZDU2
        ENDIF
        PBN(JL)=0.
        PBH(JL)=0.
        PBM(JL)=0.
      ENDDO

      RETURN
      END SUBROUTINE EXCHCOAD

