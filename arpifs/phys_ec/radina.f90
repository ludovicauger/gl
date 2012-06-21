      SUBROUTINE RADINA
     & ( KIDIA , KFDIA , KLON   , KTDIA  , KLEV   , KMODE 
     & , LDLAND

     & , PALBD , PALBP , PAPRS  , PAPRSF , PCCO2  , PCLFR 
     & , PCLON,  PSLON 
     & , PDP ,   PEMIR , PEMIW  
     & , PGEMU,  PMU0 ,  PQ     , PQS    , PQRAIN , PRAINT  
     & , PQIWP , PQLWP  
     & , PSLM  , PT    , PTS 

     & , PEMTD , PEMTU , PTRSO 
     & , PEMIT , PTH   , PCTRSO , PCEMTR , PTRSOD   
     & )

!**** *RADINA* - RADIATION INTERFACE TO RADIATION SCHEME USED
!                DURING ASSIMILATION

!     PURPOSE.
!     --------


!**   INTERFACE.
!     ----------


!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! KTDIA  : INDEX OF TOP LEVEL FROM WHICH COMPUTATIONS ARE ACTIVE
! KLEV   : NUMBER OF LEVELS

! LDLAND : (KLON)               ; .T. OVER LAND

! PAER5  : (KLON,KLEV ,5)       ; OPTICAL THICKNESS OF THE AEROSOLS
! PALBD  : (KLON,NSW)           ; DIFFUSE ALBEDO IN THE NSW SW INTERVALS
! PALBP  : (KLON,NSW)           ; PARALLEL ALBEDO IN THE NSW SW INTERVALS
! PAPRS  : (KLON,KLEV+1)        ; HALF LEVEL PRESSURE
! PAPRSF : (KLON,KLEV )         ; FULL LEVEL PRESSURE
! PCCO2  :                      ; CONCENTRATION IN CO2 (PA/PA)
! PCLFR  : (KLON,KLEV )         ; CLOUD FRACTIONAL COVER
! PQO3   : (KLON,KLEV )         ; OZONE MIXING RATIO (MASS)
! PDP    : (KLON,KLEV)          ; LAYER PRESSURE THICKNESS
! PEMIR  : (KLON)               ; SURFACE EMISSIVITY OUTSIDE LW WINDOW
! PEMIW  : (KLON)               ; SURFACE LW WINDOW EMISSIVITY
! PGEMU  : (KLON)               ; SINE OF LATITUDE ON THE REAL EARTH
! PMU0   : (KLON)               ; SOLAR ANGLE
! PQ     : (KLON,KLEV )         ; SPECIFIC HUMIDITY PA/PA
! PQS    : (KLON,KLEV )         ; SATURATION SPECIFIC HUMIDITY PA/PA
! PQRAIN : (KLON,KLEV)          ; RAIN WATER KG/KG
! PRAINT : (KLON,KLEV)          ; RAIN RATE (m/s)
! PQIWP  : (KLON,KLEV )         ; ICE    WATER KG/KG
! PQLWP  : (KLON,KLEV )         ; LIQUID WATER KG/KG
! PSLM   : (KLON)               ; LAND-SEA MASK
! PT     : (KLON,KLEV)          ; FULL LEVEL TEMPERATURE
! PTS    : (KLON)               ; SURFACE TEMPERATURE
!     ==== OUTPUTS ===
! PEMTD (KLON,KLEV+1)           ; TOTAL DOWNWARD LONGWAVE EMISSIVITY
! PEMTU (KLON,KLEV+1)           ; TOTAL UPWARD   LONGWAVE EMISSIVITY
! PTRSO (KLON,KLEV+1)           ; TOTAL SHORTWAVE TRANSMISSIVITY
! PTH   (KLON,KLEV+1)           ; HALF LEVEL TEMPERATURE
! PCTRSO(KLON,2)                ; CLEAR-SKY SHORTWAVE TRANSMISSIVITY
! PCEMTR(KLON,2)                ; CLEAR-SKY NET LONGWAVE EMISSIVITY
! PTRSOD(KLON)                  ; TOTAL-SKY SURFACE SW TRANSMISSITY
! PEMIT (KLON)                  ; SURFACE TOTAL LONGWAVE EMISSIVITY

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     MODIFICATIONS.
!     --------------
!        Original : 96-10-11 JJ MORCRETTE

!-----------------------------------------------------------------------

      USE YOERAD   , ONLY : NSW
      USE YOMPHY3  , ONLY : RII0
      USE YOERAD   , ONLY : NAER     ,NOZOCL   ,LEPO3RA
      USE YOEAERD  , ONLY : RCAEROS
      USE YOERDU   , ONLY : NIMP     ,NOUT
      USE YOERDI   , ONLY : RRAE     ,REPCLC   ,REPH2O
      USE YOMPHY   , ONLY : LRAYFM

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

      LOGICAL LDLAND(KLON)

      REAL PALBD(KLON,NSW)   , PALBP(KLON,NSW)
      REAL PEMIR(KLON)       , PEMIW(KLON) 
      REAL PGEMU(KLON)       , PMU0(KLON)
      REAL PCCO2
      REAL PCLON(KLON)       , PSLON(KLON)
      REAL PTS(KLON)
      REAL PT(KLON,KLEV )
      REAL PDP(KLON,KLEV )
      REAL PAPRS(KLON,KLEV+1), PAPRSF(KLON,KLEV )
      REAL PQ(KLON,KLEV )    , PQS   (KLON,KLEV )
      REAL PQRAIN(KLON,KLEV) , PRAINT(KLON,KLEV )
      REAL PQIWP(KLON,KLEV)  , PQLWP (KLON,KLEV )
      REAL PSLM(KLON)
      REAL PCLFR(KLON,KLEV )

!     ==== COMPUTED IN RADLSW ===

      REAL PEMTD(KLON,KLEV+1), PEMTU(KLON,KLEV+1)
      REAL PTRSO(KLON,KLEV+1), PTRSOD(KLON)

      REAL PTH(KLON,KLEV+1)  , PEMIT(KLON)
      REAL PCTRSO(KLON,2)    , PCEMTR(KLON,2)

!     ------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS.
!              -------------

      REAL ZQAER(KLON,KLEV,5) , ZQOZ(KLON,KLEV)
      
      REAL ZFRTHC(KLON,KLEV+1), ZFRSOC(KLON,KLEV+1), ZFRSOD(KLON)
      REAL ZFRTH (KLON,KLEV+1), ZFRSO (KLON,KLEV+1)
      REAL ZTRSO (KLON,KLEV+1)
      
      REAL ZAMU0(KLON)

!     ------------------------------------------------------------------

!*       1.    PREPARATORY WORK
!              ----------------


      NIMP=0
      NOUT=0
      ZRII0=RII0
      
!- various constants      

      ZCRAE=RRAE*(RRAE+2.)

!     ------------------------------------------------------------------

!*         2.     HALF-LEVEL QUANTITIES

! 200 CONTINUE

      DO JK=2,KLEV
        DO JL=KIDIA,KFDIA
          Z1S = PAPRSF(JL,JK-1)*(PAPRSF(JL,JK)-PAPRS(JL,JK))
          Z2S = PAPRSF(JL,JK)*(PAPRS(JL,JK)-PAPRSF(JL,JK-1))
          Z3S = PAPRS(JL,JK)*(PAPRSF(JL,JK)-PAPRSF(JL,JK-1))
          PTH(JL,JK)=(PT(JL,JK-1)*Z1S+PT(JL,JK)*Z2S)/Z3S
        ENDDO
      ENDDO
      
      DO JL=KIDIA,KFDIA
        PTH(JL,1) =
     &   PT(JL,1)-PAPRSF(JL,1)
     &   *(PT(JL,1)-PTH(JL,2))         
     &   /(PAPRSF(JL,1)-PAPRS(JL,2))  

        PTH(JL,KLEV+1)= PTS(JL)
      ENDDO


!     ------------------------------------------------------------------

!*         3.     SOLAR ZENITH ANGLE IS SAMPLED AND EARTH'S CURVATURE
!                                     CORRECTED

! 300 CONTINUE

      DO JL=KIDIA,KFDIA
        ZAMU0(JL)=RRAE/(SQRT(PMU0(JL)**2+ZCRAE)-PMU0(JL))
      ENDDO

!*           3.3     SECURITY COMPUTATIONS FOR CRITICAL VARIABLES.

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          IF (PCLFR(JL,JK).LE.REPCLC) THEN
            PCLFR(JL,JK) = REPCLC
          ELSEIF (PCLFR(JL,JK).GT.(1.-REPCLC)) THEN
            PCLFR(JL,JK) = 1.- REPCLC
          ENDIF    
          IF (PQS(JL,JK).LE.2.*REPH2O) THEN
            PQS(JL,JK) = 2.*REPH2O
          ENDIF
          IF (PQ(JL,JK).LE.2.*REPH2O) THEN
            PQ(JL,JK) = 2.*REPH2O
          ELSEIF (PQ(JL,JK).GT.PQS(JL,JK)*(1.-REPH2O)) THEN
            PQ(JL,JK) = PQS(JL,JK)*(1.-REPH2O)
          ENDIF   
          IF (PQLWP(JL,JK).LE.REPH2O) THEN
            PQLWP(JL,JK) = REPH2O
          ENDIF
          IF (PQIWP(JL,JK).LE.REPH2O) THEN
            PQIWP(JL,JK) = REPH2O
          ENDIF
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*         4.     OZONE AND AEROSOLS


      IF(.NOT.LRAYFM) THEN
        CALL  RADACA ( KIDIA , KFDIA , KLON  , KTDIA , KLEV
     &   , PAPRS, PGEMU, PCLON, PSLON, PTH
     &   , ZQAER, ZQOZ )

        IF (NOZOCL.EQ.1.AND..NOT.LEPO3RA) THEN 
          CALL RADOZC ( KIDIA , KFDIA , KLON, KTDIA, KLEV
     &     , 1     , KLON , 0  
     &     , PAPRS , PGEMU
     &     , ZQOZ  )
        ENDIF

      ENDIF

      IF (NAER.EQ.0) THEN
        DO JAER = 1 , 5
          DO JK = 1 , KLEV
            DO JL = KIDIA,KFDIA
              ZQAER(JL,JK,JAER) = RCAEROS
            ENDDO
          ENDDO
        ENDDO
      ELSE
        DO JK = 1 , KLEV
          DO JL = KIDIA,KFDIA
            ZQAER(JL,JK, 4  ) = RCAEROS
          ENDDO
        ENDDO
      ENDIF

!     ------------------------------------------------------------------


!*         5.      CALL TO ACTUAL RADIATION SCHEME 

            
       CALL RADLSW 
     & ( KIDIA , KFDIA , KLON  , KTDIA , KLEV  ,  KMODE , NAER
     & , ZRII0 
     & , ZQAER , PALBD , PALBP , PAPRS , PAPRSF   
     & , PCCO2 , PCLFR , PDP   , PEMIR , PEMIW 
     & , PSLM  , ZAMU0 , ZQOZ  
     & , PQ    , PQIWP , PQLWP , PQS ,   PQRAIN , PRAINT 
     & , PTH   , PT    , PTS   

     & , PEMIT , ZFRTHC , ZFRTH , ZFRSOC , ZFRSO , ZFRSOD 

     &         ) 
     
!     ------------------------------------------------------------------

!*         6.     TRANSFORM FLUXES TO MODEL HISTORICAL VARIABLES

! 600 CONTINUE

      DO JK=1,KLEV+1
        DO JL=KIDIA,KFDIA
          PTRSO(JL,JK)=ZFRSO(JL,JK)/(ZRII0*ZAMU0(JL))
          PEMTD(JL,JK)=ZFRTH(JL,JK)
          PEMTU(JL,JK)=ZFRTH(JL,JK)
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        PTRSOD(JL)=ZFRSOD(JL)/(ZRII0*ZAMU0(JL))
      ENDDO

      DO JL=KIDIA,KFDIA
        PCTRSO(JL,1) =ZFRSOC(JL,1)/(ZRII0*ZAMU0(JL))
        PCTRSO(JL,2) =ZFRSOC(JL,KLEV+1)/(ZRII0*ZAMU0(JL))

        PCEMTR(JL,1)=ZFRTHC(JL,     1)
        PCEMTR(JL,2)=ZFRTHC(JL,KLEV+1)
      ENDDO
     
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE RADINA
