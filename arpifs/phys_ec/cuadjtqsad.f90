      SUBROUTINE CUADJTQSAD
     &    (KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,
     &     KK,
     &     PSP5,     PT5,      PQ5,
     &     PSP,      PT,       PQ,       LDFLAG,   KCALL)

!**   *CUADJTQSAD* - SIMPLIFIED VERSION OF MOIST ADJUSTMENT
!                    (Adjoint)

!     J.F. MAHFOUF      ECMWF         

!     PURPOSE.
!     --------
!     TO PRODUCE T,Q AND L VALUES FOR CLOUD ASCENT

!     INTERFACE
!     ---------
!     THIS ROUTINE IS CALLED FROM SUBROUTINES:

!       *CONDAD*     
!       *CUBMADJAD*  
!       *CUBMDAD*    

!     INPUT ARE UNADJUSTED T AND Q VALUES,
!     IT RETURNS ADJUSTED VALUES OF T AND Q

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KK*           LEVEL
!    *KCALL*        DEFINES CALCULATION AS
!                      KCALL=0  ENV. T AND QS IN*CUINI*
!                      KCALL=1  CONDENSATION IN UPDRAFTS  (E.G. CUBASE, CUASC)
!                      KCALL=2  EVAPORATION IN DOWNDRAFTS (E.G. CUDLFS,CUDDRAF)

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*       LAND-SEA MASK (.TRUE. FOR LAND POINTS)

!     INPUT PARAMETERS (REAL):

!    *PSP5*         PRESSURE                                    (Trajectory)
!    *PSP*          PRESSURE                                        PA

!     UPDATED PARAMETERS (REAL):

!    *PT5*          TEMPERATURE                                (Trajectory) 
!    *PQ5*          SPECIFIC HUMIDITY                          (Trajectory) 
!    *PT*           TEMPERATURE                                     K
!    *PQ*           SPECIFIC HUMIDITY                             KG/KG

!----------------------------------------------------------------------


      USE YOMCST   , ONLY : RETV     ,RLVTT    ,RLSTT    ,RTT
      USE YOETHF   , ONLY : R2ES     ,R3LES    ,R3IES    ,R4LES    ,
     &            R4IES    ,R5LES    ,R5IES    ,R5ALVCP  ,R5ALSCP  ,
     &            RALVDCP  ,RALSDCP  ,RTWAT    ,RTICE

      IMPLICIT LOGICAL (L)


      REAL     PT5(KLON,KLEV),         PQ5(KLON,KLEV),
     &         PSP5(KLON)

      REAL     PT(KLON,KLEV),          PQ(KLON,KLEV),
     &         PSP(KLON)
      LOGICAL  LDFLAG(KLON)

      REAL     ZCOND5(KLON),           ZQP5(KLON)

      REAL     ZCOND(KLON),            ZQP(KLON)

      REAL     Z3ES(KLON),             Z4ES(KLON),
     &         Z5ALCP(KLON),           ZALDCP(KLON)

      REAL     ZTARG5(KLON),           ZFOEEW5(KLON),
     &         ZQSAT5(KLON),           ZCOR5(KLON),
     &         Z2S5(KLON),             ZCOND15(KLON)

      REAL     ZTARG(KLON),            ZFOEEW(KLON),
     &         ZQSAT(KLON),            ZCOR(KLON),
     &         Z2S(KLON),              ZCOND1(KLON)

!*        EXTRA LOCAL STORAGE FOR TRAJECTORY ARRAYS

      REAL     zqsat55c(klon),         zcor55a(klon),
     &         z2s55a(klon),           ztarg55a(klon),
     &         zqsat55a(klon),         zfoeew55a(klon),
     &         zqsat55d(klon),         zcor55b(klon),
     &         z2s55b(klon),           ztarg55b(klon),
     &         zqsat55b(klon),         zfoeew55b(klon),
     &         zq55a(klon),            zq55b(klon)

      LOGICAL  lltest1(klon),          lltest2(klon),
     &         lltest3(klon),          lltest4(klon),
     &         lltest5      ,          lltest6 
 

!DIR$ VFUNCTION EXPHF
#include "fcttre.h"
!----------------------------------------------------------------------

!     1.           DEFINE CONSTANTS
!                  ----------------


      ZQMAX=0.5

!----------------------------------------------------------------------

!*              ------  TRAJECTORY COMPUTATIONS  ------

!----------------------------------------------------------------------


!     2.           CALCULATE CONDENSATION AND ADJUST T AND Q ACCORDINGLY
!                  -----------------------------------------------------


!*    ICE-WATER THERMODYNAMICAL FUNCTIONS

      DO JL=KIDIA,KFDIA
        IF (PT5(JL,KK).GT.RTT) THEN
          Z3ES(JL)=R3LES
          Z4ES(JL)=R4LES
          Z5ALCP(JL)=R5ALVCP
          ZALDCP(JL)=RALVDCP
        ELSE
          Z3ES(JL)=R3IES
          Z4ES(JL)=R4IES
          Z5ALCP(JL)=R5ALSCP
          ZALDCP(JL)=RALSDCP
        ENDIF      
      ENDDO   

      IF (KCALL.EQ.1 ) THEN

        ISUM=0
!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDFLAG(JL)) THEN
            ZQP5(JL)=1./PSP5(JL)
            ZTARG5(JL)=PT5(JL,KK)
            ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &                 (ZTARG5(JL)-Z4ES(JL)))
            zfoeew55b(jl)=zfoeew5(jl)
            ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
            lltest2(jl)=ZQSAT5(JL).GT.ZQMAX
            IF (ZQSAT5(JL).GT.ZQMAX) THEN
              ZQSAT5(JL)=ZQMAX
            ENDIF    
            ZCOR5(JL)=1./(1.-RETV*ZQSAT5(JL))
            zqsat55d(jl)=zqsat5(jl)
            ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
            ztarg55b(jl)=ztarg5(jl)
            Z2S5(JL)=    Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
            zqsat55b(jl)=zqsat5(jl)
            zcor55b(jl)=zcor5(jl)
            z2s55b(jl)=z2s5(jl)
            zq55b(jl)=pq5(jl,kk)
            ZCOND5(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &                 (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            lltest4(jl)=ZCOND5(JL).LT.0.
            IF (ZCOND5(JL).LT.0.) THEN
              ZCOND5(JL)=0.
            ENDIF
            PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND5(JL)
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND5(JL)
            IF(ZCOND5(JL).NE.0.0) ISUM=ISUM+1
          ELSE
            ZCOND5(JL)=0.0
          ENDIF
        ENDDO

        lltest6=ISUM.EQ.0
        IF(ISUM.EQ.0) GO TO 2315

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          lltest3(jl)=LDFLAG(JL).AND.ZCOND5(JL).NE.0.
          IF(LDFLAG(JL).AND.ZCOND5(JL).NE.0.) THEN
            ZTARG5(JL)=PT5(JL,KK)
            ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &                 (ZTARG5(JL)-Z4ES(JL)))
            zfoeew55a(jl)=zfoeew5(jl)
            ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
            lltest1(jl)=ZQSAT5(JL).GT.ZQMAX
            IF (ZQSAT5(JL).GT.ZQMAX) THEN
              ZQSAT5(JL)=ZQMAX
            ENDIF    
            ZCOR5(JL)=1./(1.-RETV*ZQSAT5(JL))
            zqsat55c(jl)=zqsat5(jl)
            ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
            ztarg55a(jl)=ztarg5(jl)
            Z2S5(JL)=Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
            zqsat55a(jl)=zqsat5(jl)
            zcor55a(jl)=zcor5(jl)
            z2s55a(jl)=z2s5(jl)
            zq55a(jl)=pq5(jl,kk)
            ZCOND15(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND15(JL)
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15(JL)
          ENDIF
        ENDDO

 2315   CONTINUE

      ENDIF

      IF(KCALL.EQ.2) THEN

        ISUM=0
!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDFLAG(JL)) THEN
            ZQP5(JL)=1./PSP5(JL)
            ZTARG5(JL)=PT5(JL,KK)
            ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &                 (ZTARG5(JL)-Z4ES(JL)))
            zfoeew55b(jl)=zfoeew5(jl)
            ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
            lltest2(jl)=ZQSAT5(JL).GT.ZQMAX
            IF (ZQSAT5(JL).GT.ZQMAX) THEN
              ZQSAT5(JL)=ZQMAX
            ENDIF 
            ZCOR5(JL)=1./(1.-RETV  *ZQSAT5(JL))
            zqsat55d(jl)=zqsat5(jl)
            ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
            ztarg55b(jl)=ztarg5(jl)
            Z2S5(JL)=Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
            zqsat55b(jl)=zqsat5(jl)
            zcor55b(jl)=zcor5(jl)
            z2s55b(jl)=z2s5(jl)
            zq55b(jl)=pq5(jl,kk)
            ZCOND5(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &                 (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            lltest4(jl)=ZCOND5(JL).GT.0.
            IF (ZCOND5(JL).GT.0.) THEN
              ZCOND5(JL)=0.
            ENDIF
            PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND5(JL)
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND5(JL)
            IF(ZCOND5(JL).NE.0.0) ISUM=ISUM+1
          ELSE
            ZCOND5(JL)=0.0
          ENDIF
        ENDDO

        lltest5=ISUM.EQ.0
        IF(ISUM.EQ.0) GO TO 3315

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          lltest3(jl)=LDFLAG(JL).AND.ZCOND5(JL).NE.0.
          IF(LDFLAG(JL).AND.ZCOND5(JL).NE.0.) THEN
            ZTARG5(JL)=PT5(JL,KK)
            ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &                 (ZTARG5(JL)-Z4ES(JL)))
            zfoeew55a(jl)=zfoeew5(jl)
            ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
            lltest1(jl)=ZQSAT5(JL).GT.ZQMAX
            IF (ZQSAT5(JL).GT.ZQMAX) THEN
              ZQSAT5(JL)=ZQMAX
            ENDIF 
            ZCOR5(JL)=1./(1.-RETV  *ZQSAT5(JL))
            zqsat55c(jl)=zqsat5(jl)
            ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
            ztarg55a(jl)=ztarg5(jl)
            Z2S5(JL)=    Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
            zqsat55a(jl)=zqsat5(jl)
            zcor55a(jl)=zcor5(jl)
            z2s55a(jl)=z2s5(jl)
            zq55a(jl)=pq5(jl,kk)
            ZCOND15(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND15(JL)
            PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15(JL)
          ENDIF
        ENDDO

 3315   CONTINUE

      ENDIF

      IF(KCALL.EQ.0) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZQP5(JL)=1./PSP5(JL)
          ZTARG5(JL)=PT5(JL,KK)
          ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &     (ZTARG5(JL)-Z4ES(JL)))
          zfoeew55b(jl)=zfoeew5(jl)
          ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
          lltest2(jl)=ZQSAT5(JL).GT.ZQMAX
          IF (ZQSAT5(JL).GT.ZQMAX) THEN
            ZQSAT5(JL)=ZQMAX
          ENDIF 
          ZCOR5(JL)=1./(1.-RETV  *ZQSAT5(JL))
          zqsat55d(jl)=zqsat5(jl)
          ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
          ztarg55b(jl)=ztarg5(jl)
          Z2S5(JL)=    Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
          zqsat55b(jl)=zqsat5(jl)
          zcor55b(jl)=zcor5(jl)
          z2s55b(jl)=z2s5(jl)
          zq55b(jl)=pq5(jl,kk)
          ZCOND15(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND15(JL)
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15(JL)
        ENDDO

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZTARG5(JL)=PT5(JL,KK)
          ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &     (ZTARG5(JL)-Z4ES(JL)))
          zfoeew55a(jl)=zfoeew5(jl)
          ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
          lltest1(jl)=ZQSAT5(JL).GT.ZQMAX
          IF (ZQSAT5(JL).GT.ZQMAX) THEN
            ZQSAT5(JL)=ZQMAX
          ENDIF 
          ZCOR5(JL)=1./(1.-RETV  *ZQSAT5(JL))
          zqsat55c(jl)=zqsat5(jl)
          ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
          ztarg55a(jl)=ztarg5(jl)
          Z2S5(JL)=    Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
          zqsat55a(jl)=zqsat5(jl)
          zcor55a(jl)=zcor5(jl)
          z2s55a(jl)=z2s5(jl)
          zq55a(jl)=pq5(jl,kk)
          ZCOND15(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND15(JL)
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15(JL)
        ENDDO


      ENDIF

      IF(KCALL.EQ.4) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZQP5(JL)=1./PSP5(JL)
          ZTARG5(JL)=PT5(JL,KK)
          ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &     (ZTARG5(JL)-Z4ES(JL)))
          zfoeew55b(jl)=zfoeew5(jl)
          ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
          lltest2(jl)=ZQSAT5(JL).GT.ZQMAX
          IF (ZQSAT5(JL).GT.ZQMAX) THEN
            ZQSAT5(JL)=ZQMAX
          ENDIF 
          ZCOR5(JL)=1./(1.-RETV  *ZQSAT5(JL))
          zqsat55d(jl)=zqsat5(jl)
          ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
          ztarg55b(jl)=ztarg5(jl)
          Z2S5(JL)=    Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
          zqsat55b(jl)=zqsat5(jl)
          zcor55b(jl)=zcor5(jl)
          z2s55b(jl)=z2s5(jl)
          zq55b(jl)=pq5(jl,kk)
          ZCOND5(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND5(JL)
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND5(JL)
        ENDDO

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZTARG5(JL)=PT5(JL,KK)
          ZFOEEW5(JL)=R2ES*EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &     (ZTARG5(JL)-Z4ES(JL)))
          zfoeew55a(jl)=zfoeew5(jl)
          ZQSAT5(JL)=ZQP5(JL)*ZFOEEW5(JL)
          lltest1(jl)=ZQSAT5(JL).GT.ZQMAX
          IF (ZQSAT5(JL).GT.ZQMAX) THEN
            ZQSAT5(JL)=ZQMAX
          ENDIF 
          ZCOR5(JL)=1./(1.-RETV  *ZQSAT5(JL))
          zqsat55c(jl)=zqsat5(jl)
          ZQSAT5(JL)=ZQSAT5(JL)*ZCOR5(JL)
          ztarg55a(jl)=ztarg5(jl)
          Z2S5(JL)=    Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**2
          zqsat55a(jl)=zqsat5(jl)
          zcor55a(jl)=zcor5(jl)
          z2s55a(jl)=z2s5(jl)
          zq55a(jl)=pq5(jl,kk)
          ZCOND15(JL)=(PQ5(JL,KK)-ZQSAT5(JL))/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          PT5(JL,KK)=PT5(JL,KK)+ZALDCP(JL)*ZCOND15(JL)
          PQ5(JL,KK)=PQ5(JL,KK)-ZCOND15(JL)
        ENDDO

      ENDIF

!----------------------------------------------------------------------

!*                 ------ ADJOINT COMPUTATIONS ------

!----------------------------------------------------------------------

!*                 INITIALISATION OF LOCAL ARRAYS

      ZTARG(:) =0.
      ZFOEEW(:)=0.
      ZQSAT(:) =0.
      ZCOR(:)  =0.
      Z2S(:)   =0.
      ZCOND1(:)=0.
      ZCOND(:) =0.
      ZQP(:)   =0.

      IF(KCALL.EQ.4) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZCOND1 (JL) = ZCOND1 (JL) - PQ (JL,KK)
          ZCOND1 (JL) = ZCOND1 (JL) + ZALDCP(JL)*PT (JL,KK)
          zqsat5(jl)=zqsat55a(jl)
          zcor5(jl)=zcor55a(jl)
          z2s5(jl)=z2s55a(jl)
          PQ (JL,KK) = PQ (JL,KK) + ZCOND1 (JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          ZQSAT (JL) = ZQSAT (JL) - ZCOND1 (JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          ZQSAT (JL) = ZQSAT (JL) - ZCOND1 (JL)*
     &     (zq55a(jl)-ZQSAT5(JL))*ZCOR5(JL)*Z2S5(JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          ZCOR (JL) = ZCOR (JL) - ZCOND1 (JL)*
     &     (zq55a(jl)-ZQSAT5(JL))*ZQSAT5(JL)*Z2S5(JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          Z2S (JL) = Z2S (JL) - ZCOND1 (JL)*
     &     (zq55a(jl)-ZQSAT5(JL))*ZQSAT5(JL)*ZCOR5(JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          ZCOND1 (JL) = 0.
          ztarg5(jl)=ztarg55a(jl)
          ZTARG(JL) = ZTARG(JL) - 2.*Z2S (JL)*
     &     Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
          Z2S (JL) = 0.
          zqsat5(jl)=zqsat55c(jl)
          ZCOR (JL) = ZCOR (JL) + ZQSAT (JL)*ZQSAT5(JL)
          ZQSAT (JL) = ZQSAT (JL)*ZCOR5(JL)
          ZQSAT(JL) = ZQSAT(JL) + ZCOR(JL)*RETV/
     &     (1.-RETV*ZQSAT5(JL))**2
          ZCOR(JL) = 0.
          IF (lltest1(jl)) THEN
            ZQSAT (JL)=0.
          ENDIF
          ZFOEEW (JL) = ZFOEEW (JL) + ZQSAT (JL)*ZQP5(JL)
          zfoeew5(jl)=zfoeew55a(jl)
          ZQP (JL) = ZQP (JL) + ZQSAT (JL)*ZFOEEW5(JL)
          ZQSAT (JL) = 0.
          ZTARG(JL) = ZTARG(JL) + ZFOEEW (JL)*R2ES*
     &     Z3ES(JL)*(RTT-Z4ES(JL))*
     &     EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &     (ZTARG5(JL)-Z4ES(JL)))/          
     &     (ZTARG5(JL)-Z4ES(JL))**2
          ZFOEEW (JL) = 0.
          PT (JL,KK) = PT (JL,KK) + ZTARG (JL)
          ZTARG (JL) = 0.
        ENDDO

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZCOND (JL) = ZCOND (JL) - PQ (JL,KK)
          ZCOND (JL) = ZCOND (JL) + ZALDCP(JL)*PT (JL,KK)
          zqsat5(jl)=zqsat55b(jl)
          zcor5(jl)=zcor55b(jl)
          z2s5(jl)=z2s55b(jl)
          PQ (JL,KK) = PQ (JL,KK) + ZCOND (JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          ZQSAT (JL) = ZQSAT (JL) - ZCOND (JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          ZQSAT (JL) = ZQSAT (JL) - ZCOND (JL)*
     &     (zq55b(jl)-ZQSAT5(JL))*ZCOR5(JL)*Z2S5(JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          ZCOR (JL) = ZCOR (JL) - ZCOND (JL)*
     &     (zq55b(jl)-ZQSAT5(JL))*ZQSAT5(JL)*Z2S5(JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          Z2S (JL) = Z2S (JL) - ZCOND (JL)*
     &     (zq55b(jl)-ZQSAT5(JL))*ZQSAT5(JL)*ZCOR5(JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          ZCOND (JL) = 0.
          ztarg5(jl)=ztarg55b(jl)
          ZTARG(JL) = ZTARG(JL) - 2.*Z2S (JL)*
     &     Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
          Z2S (JL) = 0.
          zqsat5(jl)=zqsat55d(jl)
          ZCOR (JL) = ZCOR (JL) + ZQSAT (JL)*ZQSAT5(JL)
          ZQSAT (JL) = ZQSAT (JL)*ZCOR5(JL)
          ZQSAT(JL) = ZQSAT(JL) + ZCOR(JL)*RETV/
     &     (1.-RETV*ZQSAT5(JL))**2
          ZCOR(JL) = 0.
          IF (lltest2(jl)) THEN
            ZQSAT (JL)=0.
          ENDIF
          ZFOEEW (JL) = ZFOEEW (JL) + ZQSAT (JL)*ZQP5(JL)
          zfoeew5(jl)=zfoeew55b(jl)
          ZQP (JL) = ZQP (JL) + ZQSAT (JL)*ZFOEEW5(JL)
          ZQSAT (JL) = 0.
          ZTARG(JL) = ZTARG(JL) + ZFOEEW (JL)*R2ES*
     &     Z3ES(JL)*(RTT-Z4ES(JL))*
     &     EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &     (ZTARG5(JL)-Z4ES(JL)))/          
     &     (ZTARG5(JL)-Z4ES(JL))**2
          ZFOEEW (JL) = 0.
          PT (JL,KK) = PT (JL,KK) + ZTARG (JL)
          ZTARG (JL) = 0.
          PSP(JL) = PSP(JL) - ZQP(JL)/PSP5(JL)**2
          ZQP(JL) = 0.
        ENDDO
      ENDIF

      IF(KCALL.EQ.0) THEN

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZCOND1 (JL) = ZCOND1 (JL) - PQ (JL,KK)
          ZCOND1 (JL) = ZCOND1 (JL) + ZALDCP(JL)*PT (JL,KK)
          zqsat5(jl)=zqsat55a(jl)
          zcor5(jl)=zcor55a(jl)
          z2s5(jl)=z2s55a(jl)
          PQ (JL,KK) = PQ (JL,KK) + ZCOND1 (JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          ZQSAT (JL) = ZQSAT (JL) - ZCOND1 (JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          ZQSAT (JL) = ZQSAT (JL) - ZCOND1 (JL)*
     &     (zq55a(jl)-ZQSAT5(JL))*ZCOR5(JL)*Z2S5(JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          ZCOR (JL) = ZCOR (JL) - ZCOND1 (JL)*
     &     (zq55a(jl)-ZQSAT5(JL))*ZQSAT5(JL)*Z2S5(JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          Z2S (JL) = Z2S (JL) - ZCOND1 (JL)*
     &     (zq55a(jl)-ZQSAT5(JL))*ZQSAT5(JL)*ZCOR5(JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          ZCOND1 (JL) = 0.
          ztarg5(jl)=ztarg55a(jl)
          ZTARG(JL) = ZTARG(JL) - 2.*Z2S (JL)*
     &     Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
          Z2S (JL) = 0.
          zqsat5(jl)=zqsat55c(jl)
          ZCOR (JL) = ZCOR (JL) + ZQSAT (JL)*ZQSAT5(JL)
          ZQSAT (JL) = ZQSAT (JL)*ZCOR5(JL)
          ZQSAT(JL) = ZQSAT(JL) + ZCOR(JL)*RETV/
     &     (1.-RETV*ZQSAT5(JL))**2
          ZCOR(JL) = 0.
          IF (lltest1(jl)) THEN
            ZQSAT (JL)=0.
          ENDIF
          ZFOEEW (JL) = ZFOEEW (JL) + ZQSAT (JL)*ZQP5(JL)
          zfoeew5(jl)=zfoeew55a(jl)
          ZQP (JL) = ZQP (JL) + ZQSAT (JL)*ZFOEEW5(JL)
          ZQSAT (JL) = 0.
          ZTARG(JL) = ZTARG(JL) + ZFOEEW (JL)*R2ES*
     &     Z3ES(JL)*(RTT-Z4ES(JL))*
     &     EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &     (ZTARG5(JL)-Z4ES(JL)))/          
     &     (ZTARG5(JL)-Z4ES(JL))**2
          ZFOEEW (JL) = 0.
          PT (JL,KK) = PT (JL,KK) + ZTARG (JL)
          ZTARG (JL) = 0.
        ENDDO

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          ZCOND1 (JL) = ZCOND1 (JL) - PQ (JL,KK)
          ZCOND1 (JL) = ZCOND1 (JL) + ZALDCP(JL)*PT (JL,KK)
          zqsat5(jl)=zqsat55b(jl)
          zcor5(jl)=zcor55b(jl)
          z2s5(jl)=z2s55b(jl)
          PQ (JL,KK) = PQ (JL,KK) + ZCOND1 (JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          ZQSAT (JL) = ZQSAT (JL) - ZCOND1 (JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
          ZQSAT (JL) = ZQSAT (JL) - ZCOND1 (JL)*
     &     (zq55b(jl)-ZQSAT5(JL))*ZCOR5(JL)*Z2S5(JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          ZCOR (JL) = ZCOR (JL) - ZCOND1 (JL)*
     &     (zq55b(jl)-ZQSAT5(JL))*ZQSAT5(JL)*Z2S5(JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          Z2S (JL) = Z2S (JL) - ZCOND1 (JL)*
     &     (zq55b(jl)-ZQSAT5(JL))*ZQSAT5(JL)*ZCOR5(JL)/
     &     (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
          ZCOND1 (JL) = 0.
          ztarg5(jl)=ztarg55b(jl)
          ZTARG(JL) = ZTARG(JL) - 2.*Z2S (JL)*
     &     Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
          Z2S (JL) = 0.
          zqsat5(jl)=zqsat55d(jl)
          ZCOR (JL) = ZCOR (JL) + ZQSAT (JL)*ZQSAT5(JL)
          ZQSAT (JL) = ZQSAT (JL)*ZCOR5(JL)
          ZQSAT(JL) = ZQSAT(JL) + ZCOR(JL)*RETV/
     &     (1.-RETV*ZQSAT5(JL))**2
          ZCOR(JL) = 0.
          IF (lltest2(jl)) THEN
            ZQSAT (JL)=0.
          ENDIF
          ZFOEEW (JL) = ZFOEEW (JL) + ZQSAT (JL)*ZQP5(JL)
          zfoeew5(jl)=zfoeew55b(jl)
          ZQP (JL) = ZQP (JL) + ZQSAT (JL)*ZFOEEW5(JL)
          ZQSAT (JL) = 0.
          ZTARG(JL) = ZTARG(JL) + ZFOEEW (JL)*R2ES*
     &     Z3ES(JL)*(RTT-Z4ES(JL))*
     &     EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &     (ZTARG5(JL)-Z4ES(JL)))/          
     &     (ZTARG5(JL)-Z4ES(JL))**2
          ZFOEEW (JL) = 0.
          PT (JL,KK) = PT (JL,KK) + ZTARG (JL)
          ZTARG (JL) = 0.
          PSP(JL) = PSP(JL) - ZQP(JL)/PSP5(JL)**2
          ZQP(JL) = 0.
        ENDDO
      ENDIF

      IF(KCALL.EQ.2) THEN

        IF(lltest5) GO TO 331

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(lltest3(jl)) THEN
            ZCOND1 (JL) = ZCOND1 (JL) - PQ (JL,KK)
            ZCOND1 (JL) = ZCOND1 (JL) + ZALDCP(JL)*PT (JL,KK)
            zqsat5(jl)=zqsat55a(jl)
            zcor5(jl)=zcor55a(jl)
            z2s5(jl)=z2s55a(jl)
            PQ (JL,KK) = PQ (JL,KK) + ZCOND1 (JL)/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            ZQSAT (JL) = ZQSAT (JL) - ZCOND1 (JL)/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            ZQSAT (JL) = ZQSAT (JL) - ZCOND1 (JL)*
     &                  (zq55a(jl)-ZQSAT5(JL))*ZCOR5(JL)*Z2S5(JL)/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            ZCOR (JL) = ZCOR (JL) - ZCOND1 (JL)*
     &                 (zq55a(jl)-ZQSAT5(JL))*ZQSAT5(JL)*Z2S5(JL)/
     &                 (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            Z2S (JL) = Z2S (JL) - ZCOND1 (JL)*
     &                (zq55a(jl)-ZQSAT5(JL))*ZQSAT5(JL)*ZCOR5(JL)/
     &                (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            ZCOND1 (JL) = 0.
            ztarg5(jl)=ztarg55a(jl)
            ZTARG(JL) = ZTARG(JL) - 2.*Z2S (JL)*
     &                  Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
            Z2S (JL) = 0.
            zqsat5(jl)=zqsat55c(jl)
            ZCOR (JL) = ZCOR (JL) + ZQSAT (JL)*ZQSAT5(JL)
            ZQSAT (JL) = ZQSAT (JL)*ZCOR5(JL)
            ZQSAT(JL) = ZQSAT(JL) + ZCOR(JL)*RETV/
     &                  (1.-RETV*ZQSAT5(JL))**2
            ZCOR(JL) = 0.
            IF (lltest1(jl)) THEN
              ZQSAT (JL)=0.
            ENDIF
            ZFOEEW (JL) = ZFOEEW (JL) + ZQSAT (JL)*ZQP5(JL)
            zfoeew5(jl)=zfoeew55a(jl)
            ZQP (JL) = ZQP (JL) + ZQSAT (JL)*ZFOEEW5(JL)
            ZQSAT (JL) = 0.
            ZTARG(JL) = ZTARG(JL) + ZFOEEW (JL)*R2ES*
     &                  Z3ES(JL)*(RTT-Z4ES(JL))*
     &                  EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &                 (ZTARG5(JL)-Z4ES(JL)))/          
     &                 (ZTARG5(JL)-Z4ES(JL))**2
            ZFOEEW (JL) = 0.
            PT (JL,KK) = PT (JL,KK) + ZTARG (JL)
            ZTARG (JL) = 0.
          ENDIF
        ENDDO
!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDFLAG(JL)) THEN
            ZCOND (JL) = ZCOND (JL) - PQ (JL,KK)
            ZCOND (JL) = ZCOND (JL) + ZALDCP(JL)*PT (JL,KK)
            zqsat5(jl)=zqsat55b(jl)
            zcor5(jl)=zcor55b(jl)
            z2s5(jl)=z2s55b(jl)
            IF (lltest4(jl)) THEN
              ZCOND (JL)=0.
            ENDIF
            PQ (JL,KK) = PQ (JL,KK) + ZCOND (JL)/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            ZQSAT (JL) = ZQSAT (JL) - ZCOND (JL)/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            ZQSAT (JL) = ZQSAT (JL) - ZCOND (JL)*
     &                  (zq55b(jl)-ZQSAT5(JL))*ZCOR5(JL)*Z2S5(JL)/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            ZCOR (JL) = ZCOR (JL) - ZCOND (JL)*
     &                 (zq55b(jl)-ZQSAT5(JL))*ZQSAT5(JL)*Z2S5(JL)/
     &                 (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            Z2S (JL) = Z2S (JL) - ZCOND (JL)*
     &                (zq55b(jl)-ZQSAT5(JL))*ZQSAT5(JL)*ZCOR5(JL)/
     &                (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            ZCOND (JL) = 0.
            ztarg5(jl)=ztarg55b(jl)
            ZTARG(JL) = ZTARG(JL) - 2.*Z2S (JL)*
     &                  Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
            Z2S (JL) = 0.
            zqsat5(jl)=zqsat55d(jl)
            ZCOR (JL) = ZCOR (JL) + ZQSAT (JL)*ZQSAT5(JL)
            ZQSAT (JL) = ZQSAT (JL)*ZCOR5(JL)
            ZQSAT(JL) = ZQSAT(JL) + ZCOR(JL)*RETV/
     &                  (1.-RETV*ZQSAT5(JL))**2
            ZCOR(JL) = 0.
            IF (lltest2(jl)) THEN
              ZQSAT (JL)=0.
            ENDIF
            ZFOEEW (JL) = ZFOEEW (JL) + ZQSAT (JL)*ZQP5(JL)
            zfoeew5(jl)=zfoeew55b(jl)
            ZQP (JL) = ZQP (JL) + ZQSAT (JL)*ZFOEEW5(JL)
            ZQSAT (JL) = 0.
            ZTARG(JL) = ZTARG(JL) + ZFOEEW (JL)*R2ES*
     &                  Z3ES(JL)*(RTT-Z4ES(JL))*
     &                  EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &                 (ZTARG5(JL)-Z4ES(JL)))/          
     &                 (ZTARG5(JL)-Z4ES(JL))**2
            ZFOEEW (JL) = 0.
            PT (JL,KK) = PT (JL,KK) + ZTARG (JL)
            ZTARG (JL) = 0.
            PSP(JL) = PSP(JL) - ZQP(JL)/PSP5(JL)**2
            ZQP(JL) = 0.
          ELSE
            ZCOND (JL)=0.0
          ENDIF
        ENDDO
  331   CONTINUE

      ENDIF
      IF (KCALL.EQ.1 ) THEN

        IF(lltest6) GO TO 231

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(lltest3(jl)) THEN
            ZCOND1 (JL) = ZCOND1 (JL) - PQ (JL,KK)
            ZCOND1 (JL) = ZCOND1 (JL) + ZALDCP(JL)*PT (JL,KK)
            zqsat5(jl)=zqsat55a(jl)
            zcor5(jl)=zcor55a(jl)
            z2s5(jl)=z2s55a(jl)
            PQ (JL,KK) = PQ (JL,KK) + ZCOND1 (JL)/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            ZQSAT (JL) = ZQSAT (JL) - ZCOND1 (JL)/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            ZQSAT (JL) = ZQSAT (JL) - ZCOND1 (JL)*
     &                  (zq55a(jl)-ZQSAT5(JL))*ZCOR5(JL)*Z2S5(JL)/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            ZCOR (JL) = ZCOR (JL) - ZCOND1 (JL)*
     &                 (zq55a(jl)-ZQSAT5(JL))*ZQSAT5(JL)*Z2S5(JL)/
     &                 (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            Z2S (JL) = Z2S (JL) - ZCOND1 (JL)*
     &                (zq55a(jl)-ZQSAT5(JL))*ZQSAT5(JL)*ZCOR5(JL)/
     &                (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            ZCOND1 (JL) = 0.
            ztarg5(jl)=ztarg55a(jl)
            ZTARG(JL) = ZTARG(JL) - 2.*Z2S (JL)*
     &                  Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
            Z2S (JL) = 0.
            zqsat5(jl)=zqsat55c(jl)
            ZCOR (JL) = ZCOR (JL) + ZQSAT (JL)*ZQSAT5(JL)
            ZQSAT (JL) = ZQSAT (JL)*ZCOR5(JL)
            ZQSAT(JL) = ZQSAT(JL) + ZCOR(JL)*RETV/
     &                  (1.-RETV*ZQSAT5(JL))**2
            ZCOR(JL) = 0.
            IF (lltest1(jl)) THEN
              ZQSAT (JL)=0.
            ENDIF
            ZFOEEW (JL) = ZFOEEW (JL) + ZQSAT (JL)*ZQP5(JL)
            zfoeew5(jl)=zfoeew55a(jl)
            ZQP (JL) = ZQP (JL) + ZQSAT (JL)*ZFOEEW5(JL)
            ZQSAT (JL) = 0.
            ZTARG(JL) = ZTARG(JL) + ZFOEEW (JL)*R2ES*
     &                  Z3ES(JL)*(RTT-Z4ES(JL))*
     &                  EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &                 (ZTARG5(JL)-Z4ES(JL)))/          
     &                 (ZTARG5(JL)-Z4ES(JL))**2
            ZFOEEW (JL) = 0.
            PT (JL,KK) = PT (JL,KK) + ZTARG (JL)
            ZTARG (JL) = 0.
          ENDIF   
        ENDDO

  231   CONTINUE

!DIR$    IVDEP
!OCL NOVREC
        DO JL=KIDIA,KFDIA
          IF(LDFLAG(JL)) THEN
            ZCOND (JL) = ZCOND (JL) - PQ (JL,KK)
            ZCOND (JL) = ZCOND (JL) + ZALDCP(JL)*PT (JL,KK)
            zqsat5(jl)=zqsat55b(jl)
            zcor5(jl)=zcor55b(jl)
            z2s5(jl)=z2s55b(jl)
            IF (lltest4(jl)) THEN
              ZCOND (JL)=0.
            ENDIF
            PQ (JL,KK) = PQ (JL,KK) + ZCOND (JL)/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            ZQSAT (JL) = ZQSAT (JL) - ZCOND (JL)/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))
            ZQSAT (JL) = ZQSAT (JL) - ZCOND (JL)*
     &                  (zq55b(jl)-ZQSAT5(JL))*ZCOR5(JL)*Z2S5(JL)/
     &                  (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            ZCOR (JL) = ZCOR (JL) - ZCOND (JL)*
     &                 (zq55b(jl)-ZQSAT5(JL))*ZQSAT5(JL)*Z2S5(JL)/
     &                 (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            Z2S (JL) = Z2S (JL) - ZCOND (JL)*
     &                (zq55b(jl)-ZQSAT5(JL))*ZQSAT5(JL)*ZCOR5(JL)/
     &                (1.+ZQSAT5(JL)*ZCOR5(JL)*Z2S5(JL))**2
            ZCOND (JL) = 0.
            ztarg5(jl)=ztarg55b(jl)
            ZTARG(JL) = ZTARG(JL) - 2.*Z2S (JL)*
     &                  Z5ALCP(JL)/(ZTARG5(JL)-Z4ES(JL))**3
            Z2S (JL) = 0.
            zqsat5(jl)=zqsat55d(jl)
            ZCOR (JL) = ZCOR (JL) + ZQSAT (JL)*ZQSAT5(JL)
            ZQSAT (JL) = ZQSAT (JL)*ZCOR5(JL)
            ZQSAT(JL) = ZQSAT(JL) + ZCOR(JL)*RETV/
     &                  (1.-RETV*ZQSAT5(JL))**2
            ZCOR(JL) = 0.
            IF (lltest2(jl)) THEN
              ZQSAT (JL)=0.
            ENDIF
            ZFOEEW (JL) = ZFOEEW (JL) + ZQSAT (JL)*ZQP5(JL)
            zfoeew5(jl)=zfoeew55b(jl)
            ZQP (JL) = ZQP (JL) + ZQSAT (JL)*ZFOEEW5(JL)
            ZQSAT (JL) = 0.
            ZTARG(JL) = ZTARG(JL) + ZFOEEW (JL)*R2ES*
     &                  Z3ES(JL)*(RTT-Z4ES(JL))*
     &                  EXP(Z3ES(JL)*(ZTARG5(JL)-RTT)/
     &                 (ZTARG5(JL)-Z4ES(JL)))/          
     &                 (ZTARG5(JL)-Z4ES(JL))**2
            ZFOEEW (JL) = 0.
            PT (JL,KK) = PT (JL,KK) + ZTARG (JL)
            ZTARG (JL) = 0.
            PSP(JL) = PSP(JL) - ZQP(JL)/PSP5(JL)**2
            ZQP(JL) = 0.
          ELSE
            ZCOND (JL)=0.0
          ENDIF
        ENDDO

      ENDIF

      RETURN
      END SUBROUTINE CUADJTQSAD
