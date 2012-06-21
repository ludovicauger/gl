      SUBROUTINE SRFWEXC(
     &  KIDIA,KFDIA,KLON,KLEVS,
     &  PTMST,
     &  PWSAM1M,
     &  PCVGHL,PDHFQ,PQHFL,PRSFC,PRSFL,
     &  PROS,PCFW,PRHSW,PDHDIF,
     &  PSAWGFL,PFWEL1,PFWE234,
     &  LDLAND)

!**** *SRFWEXC* -  COMPUTES THE FLUXES BETWEEN THE SOIL LAYERS AND
!                  THE RIGHT-HAND SIDE OF THE SOIL WATER EQUATIONS.

!     P.VITERBO      E.C.M.W.F.      9/02/93

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE DIFFERENT COEFFICIENTS IN THE
!     SOIL MOISTURE EQUATIONS (BEFORE SNOW MELTS). THE AIM IS TO COMPUTE
!     THE MODIFIED DIFFUSIVITIES AND THE RIGHT-HAND SIDE OF THE EQUATIONS.
!     IT SHOULD BE FOLLOWED BY A CALL TO *SRFWDIF* AND *SRFWINC*.

!**   INTERFACE.
!     ----------

!          *SRFWEXC* IS CALLED FROM *SRFMAIN*.


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLON*       NUMBER OF GRID POINTS PER PACKET
!    *KLEVS*      NUMBER OF SURFACE LAYERS

!     INPUT PARAMETERS (REAL):

!    *PTMST*      TIME STEP                                      S

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):

!    *PWSAM1M*    SCALED MULTI-LAYER SOIL MOISTURE               M
!    *PCVGHL*     JQV/(JQV+JQG)
!    *PDHFQ*      D/DWS (JQV+JQG)                              KG/M**3/S
!    *PQHFL*      LATENT HEAT FLUX                             KG/M**2/S
!    *PRSFC*      CONVECTIVE RAIN FLUX AT THE SURFACE          KG/M**2/S
!    *PRSFL*      LARGE SCALE RAIN FLUX AT THE SURFACE         KG/M**2/S


!     OUTPUT PARAMETERS (REAL):

!    *PCFW*       MODIFIED DIFFUSIVITIES                         M
!    *PDHDIF*     EXTRA RCOEF IN SURFACE EQUATION DUE TO SPECIAL  M
!                 TREATMENT OF EVAPORATION FLUX
!    *PRHSW*      RIGHT-HAND SIDE OF SOIL MOISTURE EQUATIONS     M
!    *PROS*       RUN-OFF FOR THE SURFACE LAYER                  M
!    *PFWEL1*     BARE GROUND AND TOP LAYER EXTRACTION
!                 CONTRIBUTION TO EVAPORATION FROM
!                 THE SKIN AND TOP LAYER                         M/S
!    *PFWE234*    ROOT EXTRACTION FROM LAYERS 2+3+4              M/S

!     INSTANTANEOUS DIAGNOSTIC OUTPUT PARAMETERS (REAL):

!    *PSAWGFL*    GRAVITY PART OF WATER FLUX                  KG/M**2/S



!     METHOD.
!     -------

!          STRAIGHTFORWARD ONCE THE DEFINITION OF THE CONSTANTS IS
!     UNDERSTOOD. FOR THIS REFER TO DOCUMENTATION.

!     EXTERNALS.
!     ----------

!          NONE.

!     REFERENCE.
!     ----------

!          SEE SOIL PROCESSES' PART OF THE MODEL'S DOCUMENTATION FOR
!     DETAILS ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : R
      USE YOETHF   , ONLY : RHOH2O
      USE YOESOIL  , ONLY : RWB      ,RCWPSIS  ,RWCONS   ,RWSAT    ,
     &            RWPWP    ,RSIMP    ,RPSFR    ,RDAW
      USE YOEVEG   , ONLY : RVROOTSA


!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------


      REAL PWSAM1M(KLON,KLEVS)
      REAL PCVGHL(KLON)   ,PDHFQ(KLON)    ,PQHFL(KLON)    ,
     &     PRSFC(KLON)    ,PRSFL(KLON)
      REAL PROS(KLON),PCFW(KLON,KLEVS),PRHSW(KLON,KLEVS),PDHDIF(KLON),
     &     PSAWGFL(KLON,KLEVS),PFWEL1(KLON),PFWE234(KLON)
      LOGICAL LDLAND(KLON)

!*         0.2    DECLARATION OF LOCAL VARIABLES.
!                 ----------- -- ----- ----------

      REAL ZSAWEXT(KLON,KLEVS),ZEXT(KLON)

!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS.
!                --- -- ---- ----------


!*               PHYSICAL CONSTANTS.
!                -------- ----------

      ZWSAT=RWSAT
      ZPSFR=RPSFR
      ZDSAT=-(RWB*RWCONS*RCWPSIS/(RWSAT/RDAW(1)))

!*    SECURITY PARAMETERS
!     -------- ----------

      ZEPEXT=1.E-20

!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

      ZTMST=PTMST
      ZCONS=-RWB*RWCONS*RCWPSIS*RDAW(1)/ZWSAT**(RWB+3)


!     ------------------------------------------------------------------

!*          2. COMPUTATION OF THE MODIFIED DIFFUSIVITY COEFFICIENTS
!              ----------- -- --- -------- ----------- ------------



!*          2.1 PRELIMINARY QUANTITIES

      DO JL=KIDIA,KFDIA
        ZEXT(JL)=PWSAM1M(JL,1)*RVROOTSA(1)
      ENDDO

      DO JK=2,KLEVS
        DO JL=KIDIA,KFDIA
          ZEXT(JL)=ZEXT(JL)+PWSAM1M(JL,JK)*RVROOTSA(JK)
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        ZEXT(JL)=MAX(ZEXT(JL),ZEPEXT)
      ENDDO

!*          2.2 COEFFICIENTS FOR TOP LAYER

      DO JL=KIDIA,KFDIA

        IF (LDLAND(JL)) THEN


!           HYDRAULIC PROPERTIES.

          ZW=MAX(MAX(PWSAM1M(JL,1),PWSAM1M(JL,2)),RWPWP)
          ZK=RWCONS*(ZW/ZWSAT)**(2.*RWB+3.)
          ZD=ZCONS*(ZW**(RWB+2.))

!          SURFACE RUNOFF DUE TO INFILTRATION RATE LIMIT.

          ZINFMAX=(ZDSAT*(ZWSAT-PWSAM1M(JL,1))/(0.5*RDAW(1)**2)+RWCONS)
     &     *RHOH2O

!          LARGE SCALE PRECIPITATION

          ZROL=MAX(0.,PRSFL(JL)-ZINFMAX)

!          CONVECTIVE PRECIPITATION

          ZROC=MAX(0.,ZPSFR*PRSFC(JL)-ZINFMAX)/ZPSFR

          ZROT=ZROL+ZROC

!          DISTRIBUTE THE WATER UPTAKE DUE TO THE EVAPORATION
!          IN THE DIFFERENT RESERVOIRS.

          ZEXTK=RVROOTSA(1)*PWSAM1M(JL,1)/ZEXT(JL)

!          FLUXES AND DERIVATIVES

          IF (PQHFL(JL).LT.0.) THEN
            ZCJK=(1.-PCVGHL(JL))+PCVGHL(JL)*ZEXTK
            ZSAWEXT(JL,1)=PCVGHL(JL)*PQHFL(JL)*ZEXTK
          ELSE
            ZCJK=1.
            ZSAWEXT(JL,1)=PCVGHL(JL)*PQHFL(JL)
          ENDIF
          ZWSFL=PRSFL(JL)+PRSFC(JL)-ZROT+
     &     ZCJK*(PQHFL(JL)-PDHFQ(JL)*PWSAM1M(JL,1))

!           SOIL WATER DIFFUSIVITY

          PCFW(JL,1)=ZD*ZTMST*RSIMP/(0.5*(RDAW(1)+RDAW(2)))

!           EXTRA TERM IN THE SURFACE SOIL MOISTURE EQUATION DUE TO
!     IMPLICIT TREATMENT OF EVAPORATIVE FLUX

          PDHDIF(JL)=-ZTMST*RSIMP*ZCJK*PDHFQ(JL)/RHOH2O

!           RIGHT-HAND SIDE

          PRHSW(JL,1)=ZTMST*(-ZK+ZWSFL/RHOH2O)

!          BUDGETS AND RUN-OFF PROPERLY SCALED.

          PSAWGFL(JL,1)=RHOH2O*(-ZK)
          PROS(JL)=(ZTMST/RHOH2O)*ZROT
          PFWEL1(JL)=PFWEL1(JL)+ZCJK*PQHFL(JL)/RHOH2O
        ELSE

!          SEA POINTS.

          PCFW(JL,1)=0.
          PRHSW(JL,1)=0.

          PROS(JL)=0.
          PSAWGFL(JL,1)=0.
          ZSAWEXT(JL,1)=0.
        ENDIF
      ENDDO

!*          2.3 COEFFICIENTS FOR OTHER LAYERS

      DO JK=2,KLEVS
        DO JL=KIDIA,KFDIA

          IF (LDLAND(JL)) THEN


!           HYDRAULIC PROPERTIES.

            IF (JK.LT.KLEVS) THEN
              ZW=MAX(MAX(PWSAM1M(JL,JK),PWSAM1M(JL,JK+1)),RWPWP)
              ZD=ZCONS*(ZW**(RWB+2.))
            ELSE
              ZW=MAX(PWSAM1M(JL,JK),RWPWP)
              ZD=0.
            ENDIF
            ZWM=MAX(MAX(PWSAM1M(JL,JK-1),PWSAM1M(JL,JK)),RWPWP)
            ZK=RWCONS*(ZW/ZWSAT)**(2.*RWB+3.)
            ZKM=RWCONS*(ZWM/ZWSAT)**(2.*RWB+3.)

!          DISTRIBUTE THE WATER UPTAKE DUE TO THE EVAPORATION
!          IN THE DIFFERENT RESERVOIRS.

            ZEXTK=RVROOTSA(JK)*PWSAM1M(JL,JK)/ZEXT(JL)

!          FLUXES AND DERIVATIVES

            IF (PQHFL(JL).LT.0.) THEN
              ZCJK=PCVGHL(JL)*ZEXTK
              ZSAWEXT(JL,JK)=ZCJK*PQHFL(JL)
            ELSE
              ZCJK=0.
              ZSAWEXT(JL,JK)=0.
            ENDIF

!           SOIL WATER DIFFUSIVITY

            IF (JK.LT.KLEVS) THEN
              PCFW(JL,JK)=ZD*ZTMST*RSIMP/(0.5*(RDAW(JK)+RDAW(JK+1)))
            ELSE
              PCFW(JL,JK)=0.
            ENDIF

!           RIGHT-HAND SIDE

            PRHSW(JL,JK)=ZTMST*(RDAW(1)/RDAW(JK))*(ZKM-ZK+
     &       ZCJK*PQHFL(JL)/RHOH2O)

!          BUDGETS AND RUN-OFF PROPERLY SCALED.

            PSAWGFL(JL,JK)=RHOH2O*(-ZK)
            PFWE234(JL)=PFWE234(JL)+ZSAWEXT(JL,JK)/RHOH2O
          ELSE

!          SEA POINTS.

            PCFW(JL,JK)=0.
            PRHSW(JL,JK)=0.

            PSAWGFL(JL,JK)=0.
            ZSAWEXT(JL,JK)=0.
          ENDIF
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE SRFWEXC
