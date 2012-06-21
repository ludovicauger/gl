#ifdef VPP
@OPTIONS XOPT(HSFUN)
#endif
      SUBROUTINE RADHEATAD
     &  (  KIDIA   , KFDIA   , KLON    , KTDIA   , KLEV , LDZERO
     &  ,  PAPHM15 , PAPM15  
     &  ,  PEMIS   , PEMTED5 , PMU0
     &  ,  PQM15   
     &  ,  PTE5    , PTM15   , PTRSOL5 , PTRSOD5 , PTSM1M5 
     &  ,  PFRSO5  , PFRTH5  , PFRSOD5 , PFRTHD5  
     &  ,  PAPHM1  , PAPM1  
     &  ,  PQM1   
     &  ,  PTE     , PTM1    , PTRSOL  , PTRSOD , PTSM1M 
     &  ,  PFRSO   , PFRTH   , PFRSOD  , PFRTHD )

!**** *RADHEATAD* - COMPUTES TEMPERATURE CHANGES DUE TO RADIATION.
!                   (Adjoint)

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE TENDENCIES OF THE ATMOSPHERE'S
!     TEMPERATURE DUE TO THE EFFECTS OF LONG WAVE AND SHORT WAVE
!     RADIATION. THE COMPUTATION IS DONE ON THE T-1 TIME LEVEL USING
!     VALUES OF ATMOSPHERIC TRANSMISIVITIES AND EMISSIVITIES THAT HAVE
!     BEEN STORED AT THE LAST FULL RADIATION TIME STEP. THE SURFACE
!     SOLAR FLUX LATER TO BE USED IN THE SOIL PROCESS CALCULATIONS IS
!     ALSO STORED.

!**   INTERFACE.
!     ----------

!          *RADHEATAD* IS CALLED FROM *CALLPARAD*.
!          THE ROUTINE TAKES ITS INPUT FROM THE LONG-TERM STORAGE: TS,
!     T AND Q AT T-1 AND P ON LEVEL BOUNDARIES AND IN THE MIDDLE OF THE
!     LAYERS AT THE SAME TIME. ALSO USED ARE THE FOUR PARAMERTERS
!     DESCRIBING THE SUN'S POSITION. THE ROUTINE RETURNS ITS OUTPUT TO
!     THE LONG TERM STORAGE: TENDENCIES OF T AND SURFACE SOLAR FLUX.

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!     INPUT PARAMETERS (LOGICAL):

!    *LDZERO*       TRUE IF NO UPDATING OF TENDENCIES

!     INPUT PARAMETERS (REAL):

!    *PQM15*        SPECIFIC HUMIDITY AT T-1                  (Trajectory)
!    *PTM15*        TEMPERATURE AT T-1                        (Trajectory)
!    *PAPHM15*      PRESSURE AT HALF LEVELS                   (Trajectory) 
!    *PAPM15*       PRESSURE AT FULL LEVELS                   (Trajectory)
!    *PEMIS*        SURFACE EMISSIVITY                        (Trajectory)
!    *PEMTED5*      ATMOSPHERIC EMISSIVITY                    (Trajectory)
!    *PQM1*         SPECIFIC HUMIDITY AT T-1                     KG/KG
!    *PTM1*         TEMPERATURE AT T-1                            K
!    *PAPHM1*       PRESSURE AT HALF LEVELS                       PA
!    *PAPM1*        PRESSURE AT FULL LEVELS                       PA

!     UPDATED PARAMETERS (REAL):

!    *PTE5*         TEMPERATURE TENDENCY                      (Trajectory)
!    *PTE *         TEMPERATURE TENDENCY                         K/S

!     OUTPUT PARAMETERS (REAL):

!    *PFRTH5*       LONGWAVE RADIATION FLUX                   (Trajectory)
!    *PFRTHD5*      DOWNWARD LONGWAVE RADIATION FLUX AT THE SURFACE 
!                                                             (Trajectory) 
!    *PFRTH*        LONGWAVE RADIATION FLUX                         W/M**2
!    *PFRTHD*       DOWNWARD LONGWAVE RADIATION FLUX AT THE SURFACE W/M**2


!     METHOD.
!     -------

!          A CALL TO SUBROUTINE *SOLANG* GIVES FIELDS OF SOLAR ZENITH
!     ANGLES AND RELATIVE DAY LENGTH FROM WHICH AN EFFECTIVE SOLAR
!     INFLUX IS COMPUTED. THE RESULTS ARE OF COURSE DIFFERENT DEPENDING
!     ON THE SWITCH ON OR OFF OF THE DIURNAL CYCLE. PRODUCT OF SOLAR
!     INFLUX BY TRANSMISSIVITIES LEADS TO SOLAR FLUXES. THEN THE
!     TEMPERATURES ARE INTERPOLATED/EXTRAPOLATED TO THE LAYER BOUNDARIES
!     (AT THE BOTTOM ONE TAKES THE SURFACE TEMPERATURE) AND A PRODUCT BY
!     EMISSIVITIES OF SIGMA*T**4 GIVES THERMAL FLUXES. THE TWO FLUXES
!     ARE ADDED AND DIVERGENCES COMPUTED TO GIVE HEATING RATES.

!          WITH THE METEO-FRANCE PHYSICS, THE CONSTANT EMISSIVITY
!     HYPOTHESIS LEADS TO SPURIOUS OSCILLATIONS IN THE STRATOSPHERE. A
!     CONSTANT THERMAL FLUX APPROACH IS THEREFORE USED UNTIL A NEW
!     SUBROUTINE RISES...

!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------

!          SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION FOR DETAILS
!     ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     AUTHOR.
!     -------
!     J.-F. MAHFOUF    E.C.M.W.F.    96/11/19

!     Adapted from

!     J.-F. GELEYN     E.C.M.W.F.    82/06/03.

!     MODIFICATIONS.
!     --------------
!     J.-J. MORCRETTE  E.C.M.W.F.    90/01/17.      ADAPTATION TO I.F.S.
!     J.-J. MORCRETTE  E.C.M.W.F. 95/04/18.    output surf.downward flux
!     Ph. DANDIN Meteo-France        95/04          FMR WITH MF PHYSICS.
!-----------------------------------------------------------------------

      USE YOMPHY3  , ONLY : RII0
      USE YOMCST   , ONLY : RG       ,RSIGMA   ,R        ,RCPD
      USE YOETHF   , ONLY : RVTMP2
      USE YOERDI   , ONLY : RRAE
      USE YOEPHLI  , ONLY : RLPP00

      IMPLICIT LOGICAL (L)

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      REAL PAPHM1(KLON,KLEV+1) , PAPM1(KLON,KLEV)
     &  ,  PEMIS(KLON)
     &  ,  PMU0(KLON)
     &  ,  PTRSOL (KLON,KLEV+1), PTRSOD(KLON)
     &  ,  PQM1(KLON,KLEV)
     &  ,  PTE(KLON,KLEV)
     &  ,  PTM1(KLON,KLEV)     , PTSM1M(KLON)

     &  ,  PFRSO(KLON,KLEV+1)  , PFRTH(KLON,KLEV+1)
     &  ,  PFRSOD(KLON)        , PFRTHD(KLON)

      REAL PAPHM15(KLON,KLEV+1) , PAPM15(KLON,KLEV)
     &  ,  PEMTED5 (KLON,KLEV+1)
     &  ,  PTRSOL5 (KLON,KLEV+1), PTRSOD5(KLON)
     &  ,  PQM15(KLON,KLEV)
     &  ,  PTE5(KLON,KLEV)
     &  ,  PTM15(KLON,KLEV)     , PTSM1M5(KLON)

     &  ,  PFRSO5(KLON,KLEV+1)  , PFRTH5(KLON,KLEV+1)
     &  ,  PFRSOD5(KLON)        , PFRTHD5(KLON)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

      REAL ZDTDT(KLON)             
     &  ,  ZFLB(KLON) , ZFLT(KLON) , ZFSO(KLON) , ZFTE(KLON)
     &  ,  ZI0(KLON)  , ZMU0(KLON)
     &  ,  ZTH(KLON,KLEV+1)
     &  ,  ZTH4(KLON)

      REAL ZDTDT5(KLON)              
     &  ,  ZFLB5(KLON) , ZFLT5(KLON) , ZFSO5(KLON) , ZFTE5(KLON)
     &  ,  ZTH5(KLON,KLEV+1)
     &  ,  ZTH45(KLON)

!*            EXTRA STORAGE FOR TRAJECTORY
!             ----------------------------

      REAL ZFLB55(KLON,KLEV) , ZFLT55(KLON,KLEV)  

!     ------------------------------------------------------------------

!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

      ZCONS1=RRAE*(RRAE+2.)
      ZCONS3=RG/RCPD
      ZRII0=RII0

!     ------------------------------------------------------------------

!*         1.     SECURITIES.
!                 -----------



!     ------------------------------------------------------------------

!*         2.     INCIDENT SOLAR RADIATION
!                 ------------------------


      DO JL=KIDIA,KFDIA
        IF (PMU0(JL).GE.1.E-10) THEN
          ZI0(JL)=RRAE/(SQRT(PMU0(JL)**2+ZCONS1)-PMU0(JL)) * ZRII0
        ELSE
          ZI0(JL)=0.
        ENDIF
      ENDDO

!----------------------------------------------------------------------

!*              ------  TRAJECTORY COMPUTATIONS  ------

!----------------------------------------------------------------------

!*         3.     TEMPERATURES AT LAYERS' BOUNDARIES.
!                 -----------------------------------



      DO JK=2,KLEV
        DO JL=KIDIA,KFDIA
          Z1S5 = PAPM15(JL,JK-1)*(PAPM15(JL,JK)-PAPHM15(JL,JK))
          Z2S5 = PAPM15(JL,JK)*(PAPHM15(JL,JK)-PAPM15(JL,JK-1))
          Z3S5 = PAPHM15(JL,JK)*(PAPM15(JL,JK)-PAPM15(JL,JK-1))
          ZTH5(JL,JK)=(PTM15(JL,JK-1)*Z1S5+PTM15(JL,JK)*Z2S5)/Z3S5
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        ZTH5(JL,KLEV+1)=PTSM1M5(JL)
        ZTH5(JL,1)=PTM15(JL,1)-PAPM15(JL,1)*(PTM15(JL,1)-ZTH5(JL,2))
     &   /(PAPM15(JL,1)-PAPHM15(JL,2))
      ENDDO


!     ------------------------------------------------------------------

!*         4.     FLUXES AND THEIR DIVERGENCES.
!                 ------ --- ----- ------------


!*         4.1     TOP FLUX.


      DO JL=KIDIA,KFDIA
        ZFSO5(JL)=ZI0(JL)*PTRSOL5(JL,1)
        ZFTE5(JL)=   PEMTED5(JL,1)
        ZFLT5(JL)=ZFSO5(JL)+ZFTE5(JL)
        PFRTH5(JL,1)=ZFTE5(JL)
        PFRSO5(JL,1)=ZFSO5(JL)
      ENDDO


!*         4.2     VERTICAL LOOP, BOTTOM FLUX AND HEATING RATE.

!***
      DO JK=1,KLEV
!***
        DO JL=KIDIA,KFDIA
          ZFSO5(JL)=ZI0(JL)*PTRSOL5(JL,JK+1)
          ZFTE5(JL)=   PEMTED5(JL,JK+1)
          ZFLB5(JL)=ZFSO5(JL)+ZFTE5(JL)
          IF(.NOT.LDZERO) THEN
            ZDTDT5(JL)=-ZCONS3*(ZFLB5(JL)-ZFLT5(JL))/((PAPHM15(JL,JK+1)
     &       -PAPHM15(JL,JK))*(1.+RVTMP2*PQM15(JL,JK)))
            ZFLB55(JL,JK) = ZFLB5(JL)
            ZFLT55(JL,JK) = ZFLT5(JL)
            PTE5(JL,JK)=PTE5(JL,JK)+ZDTDT5(JL)
          ENDIF   
        ENDDO

!*         4.4     FLUX SWAP, END OF THE LOOP AND SURFACE SOLAR FLUX.

        DO JL=KIDIA,KFDIA
          ZFLT5(JL)=ZFLB5(JL)
          PFRTH5(JL,JK+1)=ZFTE5(JL)
          PFRSO5(JL,JK+1)=ZFSO5(JL)
        ENDDO
!***
      ENDDO
!***

!*         4.5     SOLAR AND TERRESTRIAL DOWNWARD FLUXES AT SURFACE


      DO JL=KIDIA,KFDIA
        PFRSOD5(JL) = ZI0(JL)*PTRSOD5(JL)
        ZTH45(JL) = RSIGMA*PTSM1M5(JL)**4
        PFRTHD5(JL) = (PEMTED5(JL,KLEV+1)+PEMIS(JL)*ZTH45(JL))/PEMIS(JL)
      ENDDO

!----------------------------------------------------------------------

!*                 ------ ADJOINT COMPUTATIONS ------

!----------------------------------------------------------------------

!*         5.     INITIALISATIONS
!                 ---------------

      ZTH (:,:)  = 0.
      ZDTDT (:)  = 0.
      ZFLB  (:)  = 0.
      ZFLT  (:)  = 0. 
      ZFSO  (:)  = 0. 
      ZFTE  (:)  = 0.
      ZTH4  (:)  = 0.

!*         4.5     SOLAR AND TERRESTRIAL DOWNWARD FLUXES AT SURFACE


      DO JL=KIDIA,KFDIA
        ZTH4 (JL) = ZTH4 (JL) + PFRTHD (JL)
        PFRTHD (JL) = 0.
        PTSM1M(JL) = PTSM1M(JL) + 4.*ZTH4 (JL)*RSIGMA*PTSM1M5(JL)**3
        ZTH4 (JL) = 0.
        PFRSOD (JL) = 0.
      ENDDO

!     ------------------------------------------------------------------

!*         4.     FLUXES AND THEIR DIVERGENCES.
!                 ------ --- ----- ------------


!*         4.2     VERTICAL LOOP, BOTTOM FLUX AND HEATING RATE.

!***
      DO JK=KLEV,1,-1
!***

!*         4.4     FLUX SWAP, END OF THE LOOP AND SURFACE SOLAR FLUX.

        DO JL=KIDIA,KFDIA
          ZFSO (JL) = ZFSO (JL) + PFRSO (JL,JK+1)
          PFRSO (JL,JK+1) = 0.
          ZFTE (JL) = ZFTE (JL) + PFRTH (JL,JK+1)
          PFRTH (JL,JK+1) = 0.
          ZFLB (JL) = ZFLB (JL) + ZFLT (JL)
          ZFLT (JL)=0.
        ENDDO
  
        DO JL=KIDIA,KFDIA
          IF(.NOT.LDZERO) THEN
            ZSTRAT=1./(1.+(RLPP00/PAPM15(JL,JK))**10)

            ZDTDT (JL) = ZDTDT (JL) + PTE (JL,JK)
            ZDTDT (JL) = ZSTRAT*ZDTDT(JL) 
            ZFLB (JL) =  ZFLB (JL) - ZCONS3*ZDTDT (JL)/
     &       ((PAPHM15(JL,JK+1)-PAPHM15(JL,JK))*
     &       (1.+RVTMP2*PQM15(JL,JK)))
            ZFLT (JL) =  ZFLT (JL) + ZCONS3*ZDTDT (JL)/
     &       ((PAPHM15(JL,JK+1)-PAPHM15(JL,JK))*
     &       (1.+RVTMP2*PQM15(JL,JK)))
            PAPHM1 (JL,JK+1) =  PAPHM1 (JL,JK+1) + ZCONS3*ZDTDT (JL)*
     &       (ZFLB55(JL,JK)-ZFLT55(JL,JK))/
     &       ((PAPHM15(JL,JK+1)-PAPHM15(JL,JK))**2*
     &       (1.+RVTMP2*PQM15(JL,JK)))
            PAPHM1 (JL,JK  ) =  PAPHM1 (JL,JK  ) - ZCONS3*ZDTDT (JL)*
     &       (ZFLB55(JL,JK)-ZFLT55(JL,JK))/
     &       ((PAPHM15(JL,JK+1)-PAPHM15(JL,JK))**2*
     &       (1.+RVTMP2*PQM15(JL,JK)))
            PQM1 (JL,JK) =  PQM1 (JL,JK) + ZCONS3*ZDTDT (JL)*RVTMP2*
     &       (ZFLB55(JL,JK)-ZFLT55(JL,JK))/
     &       ((PAPHM15(JL,JK+1)-PAPHM15(JL,JK))*
     &       (1.+RVTMP2*PQM15(JL,JK))**2)
            ZDTDT (JL) = 0.
          ENDIF 
          ZFSO (JL) = ZFSO (JL) + ZFLB (JL)
          ZFTE (JL) = ZFTE (JL) + ZFLB (JL)
          ZFLB (JL) = 0.
          ZTH(JL,JK+1) = ZTH(JL,JK+1) + ZFTE(JL)*
     &     4.*PEMTED5(JL,JK+1)/ZTH5(JL,JK+1) 
          ZFTE (JL) = 0.
          ZFSO (JL) = 0.
        ENDDO
!***
      ENDDO
!***
!*         4.1     TOP FLUX.


      DO JL=KIDIA,KFDIA
        ZFSO (JL) = ZFSO (JL) + PFRSO (JL,1)
        PFRSO (JL,1) = 0.
        ZFTE (JL) = ZFTE (JL) + PFRTH (JL,1)
        PFRTH (JL,1) = 0.
        ZFSO (JL) = ZFSO (JL) + ZFLT (JL)
        ZFTE (JL) = ZFTE (JL) + ZFLT (JL)
        ZFLT (JL) = 0.
        ZTH(JL,1) = ZTH(JL,1) + ZFTE(JL)*
     &   4.*PEMTED5(JL,1)/ZTH5(JL,1)
        ZFTE (JL) = 0.  
        ZFSO (JL) = 0.
      ENDDO

!     ------------------------------------------------------------------

!*         3.     TEMPERATURES AT LAYERS' BOUNDARIES.
!                 -----------------------------------

      DO JL=KIDIA,KFDIA
        PTM1(JL,1)=PTM1(JL,1) + ZTH (JL,1)
        PAPM1 (JL,1)= PAPM1 (JL,1) - ZTH (JL,1)*(PTM15(JL,1)-ZTH5(JL,
     &   2))/
     &   (PAPM15(JL,1)-PAPHM15(JL,2))
        PTM1 (JL,1)=PTM1 (JL,1) - ZTH (JL,1)*PAPM15(JL,1)/
     &   (PAPM15(JL,1)-PAPHM15(JL,2))
        ZTH (JL,2)=ZTH (JL,2) + ZTH (JL,1)*PAPM15(JL,1)/
     &   (PAPM15(JL,1)-PAPHM15(JL,2))
        PAPM1  (JL,1)=PAPM1  (JL,1) + ZTH (JL,1)*
     &   PAPM15(JL,1)*(PTM15(JL,1)-ZTH5(JL,2))/
     &   (PAPM15(JL,1)-PAPHM15(JL,2))**2
        PAPHM1 (JL,2)=PAPHM1 (JL,2) - ZTH (JL,1)*
     &   PAPM15(JL,1)*(PTM15(JL,1)-ZTH5(JL,2))/
     &   (PAPM15(JL,1)-PAPHM15(JL,2))**2
        ZTH (JL,1) = 0.
        PTSM1M (JL) = PTSM1M (JL) + ZTH (JL,KLEV+1)
        ZTH (JL,KLEV+1)=0.
      ENDDO

      DO JK=KLEV,2,-1
        DO JL=KIDIA,KFDIA
          Z1S5 = PAPM15(JL,JK-1)*(PAPM15(JL,JK)-PAPHM15(JL,JK))
          Z2S5 = PAPM15(JL,JK)*(PAPHM15(JL,JK)-PAPM15(JL,JK-1))
          Z3S5 = PAPHM15(JL,JK)*(PAPM15(JL,JK)-PAPM15(JL,JK-1))

          Z1S = 0.
          Z2S = 0.
          Z3S = 0.

          PTM1 (JL,JK-1) = PTM1 (JL,JK-1) + ZTH (JL,JK)*Z1S5/Z3S5
          PTM1 (JL,JK) = PTM1 (JL,JK) + ZTH (JL,JK)*Z2S5/Z3S5
          Z1S = Z1S + ZTH (JL,JK)*PTM15(JL,JK-1)/Z3S5
          Z2S = Z2S + ZTH (JL,JK)*PTM15(JL,JK  )/Z3S5
          Z3S = Z3S - ZTH (JL,JK)*
     &     (PTM15(JL,JK-1)*Z1S5+PTM15(JL,JK)*Z2S5)/Z3S5**2
          ZTH (JL,JK) = 0.
          PAPHM1 (JL,JK) = PAPHM1 (JL,JK) + Z3S*
     &     (PAPM15(JL,JK)-PAPM15(JL,JK-1))
          PAPM1 (JL,JK) = PAPM1 (JL,JK) + Z3S*PAPHM15(JL,JK)
          PAPM1 (JL,JK-1) = PAPM1 (JL,JK-1) - Z3S*PAPHM15(JL,JK)
          PAPM1 (JL,JK) = PAPM1 (JL,JK) + Z2S*
     &     (PAPHM15(JL,JK)-PAPM15(JL,JK-1))
          PAPHM1 (JL,JK) = PAPHM1 (JL,JK) + Z2S*PAPM15(JL,JK)
          PAPM1 (JL,JK-1) = PAPM1 (JL,JK-1) - Z2S*PAPM15(JL,JK)
          PAPM1 (JL,JK-1) = PAPM1 (JL,JK-1) + Z1S*
     &     (PAPM15(JL,JK)-PAPHM15(JL,JK))
          PAPM1 (JL,JK) = PAPM1 (JL,JK) + Z1S*PAPM15(JL,JK-1)
          PAPHM1 (JL,JK) = PAPHM1 (JL,JK) -Z1S*PAPM15(JL,JK-1)
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE RADHEATAD
