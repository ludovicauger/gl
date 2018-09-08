SUBROUTINE MSGINIT(KST,KEND,NPROMA,NFLEVG,PHIS,PRESSM,TM,QM,SM,PQI, &
     &             PR,PS,PG,HEIGHT,CCOVER, CTTEMP,CBASE)

      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMCST, ONLY : RG,RPI,RMV,RMD,RTT
      
     
      IMPLICIT NONE
 
      INTEGER(KIND=JPIM) :: JK,JX,KST,KEND,NPROMA,NFLEVG,J,JSTEP
      REAL(KIND=JPRB) :: PHIS(NPROMA),PRESSM(NPROMA,NFLEVG),TM(NPROMA,NFLEVG)
      REAL(KIND=JPRB) :: QM(NPROMA,NFLEVG),SM(NPROMA,NFLEVG),PQI(NPROMA,NFLEVG),&
                       & HEIGHT(NPROMA,NFLEVG), &
                       & CCOVER(NPROMA),CTTEMP(NPROMA),CBASE(NPROMA)
      REAL(KIND=JPRB) :: PR(NPROMA,NFLEVG),PS(NPROMA,NFLEVG),&
                       & PG(NPROMA,NFLEVG)
      REAL(KIND=JPRB) :: EPS,QS,RHMIN,TVIRT,RVS,T0,CCC,RHMAX,QM0,G
      REAL(KIND=JPRB) :: CCOVER04, CCOVER001, A, CLIMIT
      LOGICAL LL

!     PHIS : orography
!     PRESSM : pressure
!     TM : temperature
!     QM : water vapour
!     SM : cloud water
!     PQI : cloud ice
!     PR : rain
!     PS : snow
!     PG : graupel

      EPS=RMV/RMD          ! ratio molecular masses water and air

      CLIMIT=0.2_JPRB      ! impose limit on maximum of qm change
      CCOVER04=-0.4_JPRB   ! cloud cover should be larger than this value
      CCOVER001=0.001_JPRB ! cloud cover value > 0
      RHMIN=0.78_JPRB      ! relative humidity above which clouds are assumed to be
                           ! formed (mid-troposphere)
      RHMAX=0.85_JPRB      ! relative humidity above which clouds are assumed to be
                           ! formed (near earth surface and near tropopause)
      JSTEP=10             ! number of iterations
      

!write(6,*) 'lindskog innan 1',KST,KEND,NFLEVG
!write(6,*) 'lindskog innan 2',HEIGHT(10,30),CBASE(10),PHIS(10),RG, CTTEMP(10)

write(6,*) 'magnus andringen tog'
      
      DO JX=KST,KEND
        DO JK=1,NFLEVG
          IF (CCOVER(JX) > CCOVER04 ) THEN
          IF (JK > 3 ) THEN  ! no changes at highest levels
             DO J=1,JSTEP
             LL=.TRUE.
              QM0 = QM(JX,JK)
             TVIRT=TM(JX,JK)*(1.+0.608*QM(JX,JK)-SM(JX,JK)-PQI(JX,JK)-&
    &              PS(JX,JK)-PG(JX,JK)-PR(JX,JK) )
              T0=TM(JX,JK)-RTT
              CALL ESSS(T0,RVS)
              QS=EPS*RVS/PRESSM(JX,JK)
              CCC=RHMAX-(RHMAX-RHMIN)*&
               &SIN(RPI*PRESSM(JX,JK)/PRESSM(JX,NFLEVG))

               IF (HEIGHT(JX,JK) < (RG*CBASE(JX)+PHIS(JX))) LL=.FALSE.
!ML2               IF (HEIGHT(JX,JK) < (RG*CBASE(JX)))   LL=.FALSE.

!ML2               IF (TM(JX,JK) < CTTEMP(JX))    LL=.FALSE.
               IF (HEIGHT(JX,JK) > RG*CTTEMP(JX)+PHIS(JX))   LL=.FALSE.

               IF ( CCOVER(JX) < CCOVER001)  LL=.FALSE.
           IF (LL ) QM(JX,JK)=QS*((1.-CCC)*SQRT(CCOVER(JX))+CCC)
           IF (.NOT. LL)   THEN
              IF (QM(JX,JK) > (CCC*QS)) QM(JX,JK)=CCC*QS
          ENDIF

!     LIMIT CHANGE IN SPECIFIC HUMIDITY:
              IF ( QM(JX,JK) > (1.+CLIMIT)*QM0) QM(JX,JK)=(1.+CLIMIT)*QM0
              IF ( QM(JX,JK) < (1.-CLIMIT)*QM0) QM(JX,JK)=(1.-CLIMIT)*QM0

             TM(JX,JK)=TVIRT/(1.+0.608*QM(JX,JK)-SM(JX,JK) -PQI(JX,JK)-&
    &                  PS(JX,JK)-PG(JX,JK)-PR(JX,JK) )
            ENDDO
          ENDIF
          ENDIF
        ENDDO
      ENDDO
!
      RETURN
      END SUBROUTINE
      
      SUBROUTINE ESSS(X,RVS)

      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMCST, ONLY : RTT

      IMPLICIT NONE

      REAL(KIND=JPRB) :: AV0,AV1,AV2,AV3,AV4,AV5,AV6,X
      REAL(KIND=JPRB) :: A, B, RVS, X40
!     This routine computes saturation vapour pressure given temperature X
!     in Celcius
      A=3.83534E11
      B= 5534.474
      X40=-40.
!
      AV0=6.107799961
      AV1=4.436518521E-1
      AV2=1.428945805E-2
      AV3=2.650648471E-4
      AV4=3.031240396E-6
      AV5=2.034080948E-8
      AV6=6.136820929E-11
      IF (X > X40) THEN
        RVS=100.*(AV0+X*(AV1+X*(AV2+X*(AV3+X*(AV4+X*(AV5+AV6*X))))))
      ELSE
        RVS=A*EXP(-B/( X+RTT  ) )
      ENDIF
      RETURN
      END SUBROUTINE
