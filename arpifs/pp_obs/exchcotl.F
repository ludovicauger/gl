      SUBROUTINE EXCHCOTL(
     &                    KPROMA,KIDIA,KFDIA,KFLEV,
     &                    PQ5,PT5,PAPHI5,PAPHIH5,PR5,PTS5,
     &                    PQ,PT,PAPHI,PAPHIH,PR,PTS,
     &                    PUB5,PVB5,PAZO5,
     &                    PUB,PVB,PAZO,
     &                    PWET5,PQS5,
     &                    PWET,PQS,
     &                    PRI5,
     &                    PBN,PBM,PBH)

!**** *EXCHCOTL* - TANGENT LINEAR OF THE EXCHANGE COEFFICIENTS

!     PURPOSE
!     -------
!          COMPUTE THE TANGENT LINEAR OF DRAG FOR MOMENTUM AND HEAT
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
!        PRI(KPROMA)               - RICHARSON NUMBER FUNCTION         (INPUT)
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
!        MODIFICATION : P. MOLL   18 juillet  1996 ACHMT transplantation
!        MODIFICATION : F. VEERSE 11 novembre 1997 Bug correction
!     ------------------------------------------------------------------



      USE YOMCST   , ONLY : RG       ,R        ,RD       ,RV       ,
     &            RCPD     ,RKAPPA   ,RETV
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

!*      2.  TANGENT LINEAR COMPUTATION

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

        IF(ZDU25.GT.REPDU2)THEN
          ZDU2=2.*PUB5(JL)*PUB(JL)+2.*PVB5(JL)*PVB(JL)
        ELSE
          ZDU2=0.
        ENDIF
        ZDPHI=PAPHI(JL)/RCPD
        ZTVD=(1.+RETV*PQ5(JL))*PT(JL)
     &   +1./(1.+RVTMP2*PQ5(JL))*(1.+RETV*PQ5(JL))*ZDPHI
     &   +( PT5(JL)*RETV-ZDPHI5*RVTMP2
     &   *(1.+RETV*PQ5(JL))/(1.+RVTMP2*PQ5(JL))**2
     &   +ZDPHI5/(1.+RVTMP2*PQ5(JL))*RETV )*PQ(JL)
        ZTVS=(1.+RETV*PWET5(JL)*PQS5(JL))*PTS(JL)
     &   +PTS5(JL)*RETV*PQS5(JL)*PWET(JL)
     &   +PTS5(JL)*RETV*PWET5(JL)*PQS(JL)
        ZRI=(1.-ZTVS5/ZTVD5)/ZDU25*PAPHI(JL)
     &   -PAPHI5(JL)/ZTVD5/ZDU25*ZTVS
     &   +PAPHI5(JL)*ZTVS5/ZTVD5**2/ZDU25*ZTVD
     &   -PAPHI5(JL)*(1.-ZTVS5/ZTVD5)/ZDU25**2*ZDU2
        IF(.NOT.LECMWF)THEN
! achmt Ri number
          ZRS(JL)=ZRVMD*PQS(JL)
          ZDFI(JL)=PAPHI(JL)-PAPHIH(JL)
          ZRTI(JL)=-2.*(PR(JL)*PT5(JL)+PR5(JL)*PT(JL)
     &     +RKAPPA*ZDFI(JL)
     &     +ZRS(JL)*PTS5(JL)+ZRS5(JL)*PTS(JL))/
     &     (PR5(JL)*PT5(JL)+RKAPPA*ZDFI5(JL)
     &     +ZRS5(JL)*PTS5(JL))**2.
          ZRIV=ZDFI(JL)*(PR5(JL)*PT5(JL)+RKAPPA
     &     *ZDFI5(JL)-ZRS5(JL)*PTS5(JL))*ZRTI5(JL) +
     &     ZDFI5(JL)*(PR5(JL)*PT5(JL)+RKAPPA
     &     *ZDFI5(JL)-ZRS5(JL)*PTS5(JL))*ZRTI(JL) +
     &     ZDFI5(JL)*(PR5(JL)*PT(JL)+PR(JL)*PT5(JL)+
     &     RKAPPA*ZDFI(JL)-
     &     ZRS(JL)*PTS5(JL)-ZRS5(JL)*PTS(JL))*ZRTI5(JL)
          ZRI=(ZDU25*ZRIV-ZRIV5*ZDU2)/ZDU25**2
          IF(ZRI5.GT.0.)THEN
            ZRI=ZRI/(1.+ZRI5*USURIC)**2
          ENDIF
        ENDIF

        ZCDN1=1./(RG*PAZO5(JL))/(1.+PAPHI5(JL)/(RG*PAZO5(JL)))*PAPHI(JL)
     &   -PAPHI5(JL)/(RG*PAZO5(JL)**2)
     &   /(1.+PAPHI5(JL)/(RG*PAZO5(JL)))*PAZO(JL)
        ZCDN=-2.*(RKAP/ZCDN15)*RKAP/ZCDN15**2*ZCDN1
        IF(PRI5(JL).GE.0.) THEN
          ZSCF=ZD/(2.*ZSCF5)*ZRI
          ZCFM=(1./(1.+ZCONS2*PRI5(JL)/ZSCF5))*ZCDN
     &     +ZCDN5/(1.+ZCONS2*PRI5(JL)/ZSCF5)**2
     &     *( -ZCONS2*( ZRI/ZSCF5 - PRI5(JL)*ZSCF/ZSCF5**2 ) )
          ZCFH=(1./(1.+ZCONS3*PRI5(JL)*ZSCF5))*ZCDN
     &     +ZCDN5/(1.+ZCONS3*PRI5(JL)*ZSCF5)**2
     &     *( -ZCONS3*( ZRI*ZSCF5 + PRI5(JL)*ZSCF ) )
        ELSE
          ZUCF1=1./(2.*ZUCF15)*( -(1.+PAPHI5(JL)/(RG*PAZO5(JL)))*ZRI
     &     -PRI5(JL)/(RG*PAZO5(JL))*PAPHI(JL)
     &     +PRI5(JL)*PAPHI5(JL)/(RG*PAZO5(JL)**2)*PAZO(JL) )
          ZUCF=-ZUCF5**2*( ZCONS1*ZUCF15*ZCDN
     &     +ZCONS1*ZCDN5*ZUCF1 )
          ZCFM=(1.-ZCONS2*PRI5(JL)*ZUCF5)*ZCDN
     &     +ZCDN5*( -ZCONS2*( ZRI*ZUCF5 + PRI5(JL)*ZUCF ) )
          ZCFH=(1.-ZCONS3*PRI5(JL)*ZUCF5)*ZCDN
     &     +ZCDN5*( -ZCONS3*( ZRI*ZUCF5 + PRI5(JL)*ZUCF ) )
        ENDIF
        IF(ZCFM15.GT.REPSEC)THEN
          ZCFM1=ZCONS4/(2.*ZCFM15)*ZCFM
        ELSE
          ZCFM1=0.
        ENDIF
        IF(ZCFH15.GT.REPSEC)THEN
          ZCFH1=ZCONS4/ZCFM15*ZCFH-ZCFH5*ZCONS4/ZCFM15**2*ZCFM1
        ELSE
          ZCFH1=0.
        ENDIF
        PBN(JL)=-RKAP/(2.*SQRT(ZCDN5)*ZCDN5)*ZCDN
        PBM(JL)=-1./ZCFM15**2*ZCFM1
        PBH(JL)=-1./ZCFH15**2*ZCFH1
      ENDDO
      RETURN
      END SUBROUTINE EXCHCOTL

