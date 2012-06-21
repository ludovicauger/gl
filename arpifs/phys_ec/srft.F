      SUBROUTINE SRFT(
     &  KIDIA  , KFDIA  , KLON   , KLEV , KLEVS ,
     &  PTMST  ,
     &  PSNM1M , PTSAM1M, PWSAM1M,
     &  PTSKM1M, PCVS   , PCVSNOW,
     &  PEMIS  , PDHFT  , PSLRFL , PSSRFL , PTHFL, PVGRAT, PCTSA,
     &  PTSA   ,
     &  PTSDFL ,
     &  LDLAND , LDSICE , LDSI   , LDNH)

!**** *SRFT* - COMPUTES CHANGES IN SOIL TEMPERATURE BEFORE SNOW MELTING.

!     P.VITERBO      E.C.M.W.F.     16/03/93

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE CHANGES IN SURFACE TEMPERATURE AND
!     DEEP TEMPERATURE BEFORE SNOW MELTS.

!**   INTERFACE.
!     ----------

!          *SRFT* IS CALLED FROM *SURF*.


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLEV*       NUMBER OF LEVELS
!    *KLON*       NUMBER OF GRID POINTS PER PACKET
!    *KLEVS*      NUMBER OF SOIL LAYERS

!     INPUT PARAMETERS (REAL):

!    *PTMST*      TIME STEP                                      S

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)
!    *LDSICE*     SEA ICE MASK (.T. OVER SEA ICE)
!    *LDSI*       TRUE IF THERMALLY RESPONSIVE SEA ICE IS WANTED
!    *LDNH*       TRUE FOR NORTHERN HEMISPHERE POINT

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):

!    *PSNM1M*     SNOW (EQUIVALENT WATER DEPTH)                  M
!    *PTSAM1M*    SOIL TEMPERATURE                               K
!    *PWSAM1M*    SOIL MOISTURE                               SCALED M
!    *PEMIS*      MODEL SURFACE LONGWAVE EMISSIVITY
!    *PDHFT*      D/DTS (JH)                                    W/M**2/K
!    *PSSRFL*     NET SHORTWAVE RADIATION AT THE SURFACE         W/M**2
!    *PSLRFL*     NET LONGWAVE  RADIATION AT THE SURFACE         W/M**2
!    *PTHFL*      SENSIBLE + LATENT HEAT FLUX                    W/M**2
!    *PVGRAT*     VEGETATION RATIO
!    *PTSKM1M*    SKIN TEMPERATURE AT T-1
!    *PCVS*       SNOW COVER (GRID BOX FRACTION)
!    *PCVSNOW*    FRACTION OF THE VEGETATION COVERED BY SNOW
!    *PCTSA*      VOLUMETRIC HEAT CAPACITY                      J/K/M**3


!     UPDATED PARAMETERS AT T+1 (UNFILTERED,REAL):

!    *PTSA*       SOIL TEMPERATURE                               K
!    *PTSDFL*     UPWARD FLUX BETWEEN SURFACE AND DEEP LAYER     W/M**2




!     METHOD.
!     -------

!          STRAIGHTFORWARD ONCE THE DEFINITION OF THE CONSTANTS IS
!     UNDERSTOOD. FOR THIS REFER TO DOCUMENTATION.

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!          SEE SOIL PROCESSES' PART OF THE MODEL'S DOCUMENTATION FOR
!     DETAILS ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : RSIGMA   ,R
      USE YOESOIL  , ONLY : RCTDIF1  ,RCTDIF2  ,RCTDIF3  ,RCTDIFW  ,
     &            RWSAT    ,RLICE    ,RGH2O    ,RDARSICE ,RDANSICE ,
     &            RRCSICE  ,RDFSICE  ,RDAT
      USE YOEVDF   , ONLY : RTFREEZ  ,RLAMSK   ,LELWDD

      IMPLICIT LOGICAL(L)


!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------


      LOGICAL LDLAND(KLON),LDSICE(KLON),LDNH(KLON)
      REAL PSNM1M(KLON)   ,PTSAM1M(KLON,KLEVS)   ,PCVS(KLON)
      REAL PCVSNOW(KLON)
      REAL PWSAM1M(KLON,KLEVS)
      REAL PTSKM1M(KLON)
      REAL PEMIS(KLON)    ,PDHFT(KLON)    ,PSLRFL(KLON)    ,
     &     PSSRFL(KLON)   ,PTHFL(KLON)    ,PVGRAT(KLON)
      REAL PTSA(KLON,KLEVS),PCTSA(KLON,KLEVS)
      REAL PTSDFL(KLON)

!      LOCAL VARIABLES

      REAL ZSURFL(KLON),ZDSURFL(KLON),ZTSAGFL(KLON,KLEVS)

!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS.
!                --- -- ---- ----------


!*               PHYSICAL CONSTANTS.
!                -------- ----------

      ZD1=RDAT(1)
      ZD2=RDAT(2)
      ZD3=RDAT(3)
      ZD4=RDAT(4)
      ZGH2O=RGH2O
      ZLICE=RLICE
      ZGICE=0.5*ZGH2O
      ZSNOWI=1./ZD1

!     BULK CONDUCTIVITY OF SKIN LAYER *RLAMSK* E.G.
!     *RLAMSK* W/M2 FOR 1 K TEMPERATURE DIFFERENCE

      ZLARGE=1.E10
      ZDFSICE=RDFSICE
      ZRCSICE=RRCSICE

!     ZEPTICE IS A CORRECTION TO AVOID PROBLEMS WITH THE LOSS
!     OF SIGNIFICANT DIGITS IN THE ICE TEMPERATURE

      ZEPTICE=0.01


!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

      ZTMST=PTMST

!     ------------------------------------------------------------------

!*         2. COMPUTE EXCHANGE COEFFICIENTS.
!             ------------------------------


!     TOP LAYER

      DO JL=KIDIA,KFDIA
        IF (LDLAND(JL)) THEN
          ZCVS=MIN(1.,PSNM1M(JL)*ZSNOWI)
          ZCVSUVG=ZCVS*PVGRAT(JL)*(1.-PCVSNOW(JL))
          ZCVS=ZCVS-ZCVSUVG
          IF (PWSAM1M(JL,1) .LT. RCTDIFW) THEN
            ZDIF=RCTDIF3
          ELSE
            ZDIF=RCTDIF1*(RWSAT/PWSAM1M(JL,1))**RCTDIF2
          ENDIF
          IF (PWSAM1M(JL,2) .LT. RCTDIFW) THEN
            ZDIFP1=RCTDIF3
          ELSE
            ZDIFP1=RCTDIF1*(RWSAT/PWSAM1M(JL,2))**RCTDIF2
          ENDIF
          ZDIFME=0.5*(ZDIF+ZDIFP1)
          ZTSAGFL(JL,1)=(ZCVS*ZLICE+(1.-ZCVS))*ZDIFME

!          SURFACE FLUXES, DERIVATIVES AND BUDGETS

          ZSURFL(JL)=PSSRFL(JL)+PSLRFL(JL)+PTHFL(JL)

!        ONE OVER WEIGHTED AVERAGE OF 1./RLAMSK OVER SNOW FREE FRACTION
!        AND 0 OVER SNOW

          ZLAMSK=ZLARGE/( (1.-PCVS(JL))*ZLARGE/RLAMSK+PCVS(JL) )
          IF (LELWDD) THEN
            ZDQ0=4.*PEMIS(JL)*(RSIGMA*PTSKM1M(JL)**3)
          ELSE
            ZDQ0=4.*(PSLRFL(JL)/PTSKM1M(JL))
          ENDIF
          ZDSURFL(JL)=ZDQ0+PDHFT(JL)
          ZDSURFL(JL)=ZDSURFL(JL)/(1.-ZDSURFL(JL)/ZLAMSK)
          PTSDFL(JL)=ZTSAGFL(JL,1)/
     &     (0.5*(ZD1+ZD2))*(PTSAM1M(JL,2)-PTSAM1M(JL,1))

!          SEA ICE POINTS

        ELSEIF (LDSICE(JL).AND.LDSI) THEN

!          DEFINITION OF COEFFICIENTS

          IF (LDNH(JL)) THEN
            ZDSICE=RDARSICE
          ELSE
            ZDSICE=RDANSICE
          ENDIF


!          SURFACE FLUXES, DERIVATIVES AND BUDGETS

          ZSURFL(JL)=PSSRFL(JL)+PSLRFL(JL)+PTHFL(JL)
          ZDSURFL(JL)=4.*(PSLRFL(JL)/PTSKM1M(JL))+PDHFT(JL)
          PTSDFL(JL)=ZDFSICE*PCTSA(JL,1)/
     &     (0.5*ZDSICE)*(RTFREEZ-PTSAM1M(JL,1))

!          SEA POINTS

        ELSE
          PTSDFL(JL)=0.
        ENDIF
      ENDDO

!     LAYERS 2-3

      DO JK=2,KLEVS-1
        DO JL=KIDIA,KFDIA
          IF (LDLAND(JL)) THEN
            IF (PWSAM1M(JL,JK) .LT. RCTDIFW) THEN
              ZDIF=RCTDIF3
            ELSE
              ZDIF=RCTDIF1*(RWSAT/PWSAM1M(JL,JK))**RCTDIF2
            ENDIF
            IF (PWSAM1M(JL,JK+1) .LT. RCTDIFW) THEN
              ZDIFP1=RCTDIF3
            ELSE
              ZDIFP1=RCTDIF1*(RWSAT/PWSAM1M(JL,JK+1))**RCTDIF2
            ENDIF
            ZTSAGFL(JL,JK)=0.5*(ZDIF+ZDIFP1)
          ENDIF
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*         3. COMPUTE PROVISIONAL TEMPERATURE BEFORE SNOW MELT.
!             ------- ----------- ----------- ------ ---- -----


      DO JL=KIDIA,KFDIA

        IF (LDLAND(JL)) THEN

!          COMPUTE NEW TEMPERATURES

          PTSA(JL,1)=PTSAM1M(JL,1)+ZTMST/(ZD1*PCTSA(JL,1))*
     &     (ZSURFL(JL)+
     &     ZTSAGFL(JL,1)/
     &     (0.5*(ZD1+ZD2))*(PTSAM1M(JL,2)-PTSAM1M(JL,1)))/
     &     (1.-0.5*ZTMST/(ZD1*PCTSA(JL,1))*(ZDSURFL(JL)-
     &     ZTSAGFL(JL,1)/(0.5*(ZD1+ZD2))))
          PTSA(JL,2)=PTSAM1M(JL,2)+ZTMST/(ZD2*PCTSA(JL,2))*
     &     (ZTSAGFL(JL,1)/
     &     (0.5*(ZD1+ZD2))*(PTSAM1M(JL,1)-PTSAM1M(JL,2))-
     &     ZTSAGFL(JL,2)/
     &     (0.5*(ZD2+ZD3))*(PTSAM1M(JL,2)-PTSAM1M(JL,3)))/
     &     (1.+0.5*ZTMST/(ZD2*PCTSA(JL,2))*
     &     (ZTSAGFL(JL,1)/(0.5*(ZD1+ZD2))+
     &     ZTSAGFL(JL,2)/(0.5*(ZD2+ZD3))))
          PTSA(JL,3)=PTSAM1M(JL,3)+ZTMST/(ZD3*PCTSA(JL,3))*
     &     (ZTSAGFL(JL,2)/
     &     (0.5*(ZD2+ZD3))*(PTSAM1M(JL,2)-PTSAM1M(JL,3))-
     &     ZTSAGFL(JL,3)/
     &     (0.5*(ZD3+ZD4))*(PTSAM1M(JL,3)-PTSAM1M(JL,4)))/
     &     (1.+0.5*ZTMST/(ZD3*PCTSA(JL,3))*
     &     (ZTSAGFL(JL,2)/(0.5*(ZD2+ZD3))+
     &     ZTSAGFL(JL,3)/(0.5*(ZD3+ZD4))))
          PTSA(JL,4)=PTSAM1M(JL,4)+ZTMST/(ZD4*PCTSA(JL,4))*
     &     ZTSAGFL(JL,3)/
     &     (0.5*(ZD3+ZD4))*(PTSAM1M(JL,3)-PTSAM1M(JL,4))/
     &     (1.+0.5*ZTMST/(ZD4*PCTSA(JL,4))*
     &     ZTSAGFL(JL,3)/(0.5*(ZD3+ZD4)))

!          SEA ICE POINTS

        ELSEIF (LDSICE(JL).AND.LDSI) THEN

!          DEFINITION OF COEFFICIENTS

          IF (LDNH(JL)) THEN
            ZDSICE=RDARSICE
          ELSE
            ZDSICE=RDANSICE
          ENDIF

!          COMPUTE NEW TEMPERAURES

          PTSA(JL,1)=PTSAM1M(JL,1)+ZTMST/ZDSICE*
     &     (ZSURFL(JL)/ZRCSICE+
     &     ZDFSICE/(0.5*ZDSICE)*(RTFREEZ-PTSAM1M(JL,1)))/
     &     (1.-0.5*ZTMST/ZDSICE*(1./ZRCSICE*ZDSURFL(JL)-
     &     ZDFSICE/(0.5*ZDSICE)))
          PTSA(JL,1)=MIN(RTFREEZ-ZEPTICE,PTSA(JL,1))
          PTSA(JL,2)=PTSAM1M(JL,2)
          PTSA(JL,3)=PTSAM1M(JL,3)
          PTSA(JL,4)=PTSAM1M(JL,4)

!          SEA POINTS

        ELSE
          PTSA(JL,1)=PTSAM1M(JL,1)
          PTSA(JL,2)=PTSAM1M(JL,2)
          PTSA(JL,3)=PTSAM1M(JL,3)
          PTSA(JL,4)=PTSAM1M(JL,4)
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE SRFT
