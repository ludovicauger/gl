      SUBROUTINE SRFWL(
     &  KIDIA,KFDIA,KLON,
     &  PTMST,
     &  PWLM1M,
     &  PDHFQW,PVGRAT,PWLMX,
     &  PQHFL,PRSFC,PRSFL,
     &  PWL,PFWEL1,PTSFC,PTSFL,
     &  LDLAND)

!**** *SRFWL* - COMPUTES CHANGES IN THE SKIN RESERVOIR.

!     P.VITERBO      E.C.M.W.F.     16/01/89

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE CHANGES IN THE SKIN RESERVOIR AND
!     THE RUN-OFF BEFORE THE SNOW MELTS.

!**   INTERFACE.
!     ----------

!          *SRFWL* IS CALLED FROM *SURF*.


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLON*       NUMBER OF GRID POINTS PER PACKET

!     INPUT PARAMETERS (REAL):

!    *PTMST*      TIME STEP                                      S

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):

!    *PWLM1M*     SKIN RESERVOIR WATER CONTENT                   M
!    *PDHFQW*     D/DWL (JQL)                                  KG/M**3/S
!    *PVGRAT*     VEGETATION RATIO
!    *PWLMX*      MAXIMUM SKIN RESERVOIR CAPACITY                M
!    *PRSFC*      CONVECTIVE RAIN FLUX AT THE SURFACE          KG/M**2/S
!    *PRSFL*      LARGE SCALE RAIN FLUX AT THE SURFACE         KG/M**2/S


!     INPUT/OUTPUT PARAMETERS (AT THE OUTPUT CONTAINING THE
!        VALUES CORRECTED AFTER THIS PROCESS):

!    *PQHFL*      LATENT HEAT FLUX                             KG/M**2/S

!     OUTPUT PARAMETERS AT T+1 (UNFILTERED,REAL):

!    *PWL*        SKIN RESERVOIR WATER CONTENT                   M
!    *PFWEL1*     SKIN CONTIRBUTION TO THE EVAPORATION FROM
!                        SKIN AND TOP LAYER                      M/S
!    *PTSFC*      CONVECTIVE THROUGHFALL AT THE SURFACE        KG/M**2/S
!    *PTSFL*      LARGE SCALE THROUGHFALL AT THE SURFACE       KG/M**2/S
!                  (THROUGHFALL=RAINFALL-INTERCEPTION)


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
      USE YOESOIL  , ONLY : RPSFR
      USE YOEVEG   , ONLY : RVINTER


!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------


      REAL PWLM1M(KLON)
      REAL PDHFQW(KLON)   ,PVGRAT(KLON)   ,PWLMX(KLON)
      REAL PQHFL(KLON)    ,PRSFC(KLON)    ,PRSFL(KLON)    ,
     &     PTSFC(KLON)    ,PTSFL(KLON)
      REAL PWL(KLON)      ,PFWEL1(KLON)
      LOGICAL LDLAND(KLON)

!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS.
!                --- -- ---- ----------


!*               PHYSICAL CONSTANTS.
!                -------- ----------

      ZVINTER=RVINTER
      ZPSFR=RPSFR

!*    SECURITY PARAMETERS
!     -------- ----------

      ZEPPRCP=1.E-20


!*    COMPUTATIONAL CONSTANTS.
!     ------------- ----------

      ZTMST=PTMST

      ZCONS1=ZTMST/RHOH2O

!     ------------------------------------------------------------------

!*          2.  MOISTURE CHANGES.
!               -------- --------


      DO JL=KIDIA,KFDIA
        IF (LDLAND(JL)) THEN

!           INITIALISE PWL (TO MAKE THE CODE SIMPLER).

          PWL(JL)=PWLM1M(JL)

!           EVAPORATION OF THE SKIN RESERVOIR (JQL.LT.0).

!               (NOTE: JQL=(D/DWL(JQL))*WL)

          IF (PDHFQW(JL).LT.0) THEN
            ZDHFQW=ZCONS1*PDHFQW(JL)
            ZQHFLW=ZDHFQW*PWLM1M(JL)
            PWL(JL)=PWLM1M(JL)+ZQHFLW/(1.-0.5*ZDHFQW)
            PWL(JL)=MAX(0.,PWL(JL))
            ZQHFLW=(PWL(JL)-PWLM1M(JL))*(1.-0.5*ZDHFQW)/ZCONS1
            PQHFL(JL)=PQHFL(JL)-ZQHFLW
          ENDIF

!              COLLECTION OF DEW BY THE SKIN RESERVOIR (JQ.GT.0.).

          IF (PQHFL(JL).GT.0.) THEN
            ZQHFLW=ZCONS1*PQHFL(JL)
            PWL(JL)=PWL(JL)+ZQHFLW
            PQHFL(JL)=MAX(0.,(PWL(JL)-PWLMX(JL))/ZCONS1)
            PWL(JL)=MIN(PWL(JL),PWLMX(JL))
          ENDIF

!              BUDGETS.

          PFWEL1(JL)=PFWEL1(JL)+(PWL(JL)-PWLM1M(JL))/ZTMST

!             INTERCEPTION OF PRECIPITATION BY THE VEGETATION.


!          LARGE SCALE PRECIPITATION.

          IF (PRSFL(JL).GT.ZEPPRCP) THEN
            ZTPRCP=PRSFL(JL)
            ZIPRCP=ZTPRCP*PVGRAT(JL)*ZVINTER
            ZMPRCP=MIN(ZIPRCP,(PWLMX(JL)-PWL(JL))/ZCONS1)
            PWL(JL)=PWL(JL)+ZMPRCP*ZCONS1
            PTSFL(JL)=PRSFL(JL)-ZMPRCP
          ELSE
            PTSFL(JL)=0.
          ENDIF

!          CONVECTIVE PRECIPITATION.

          IF (PRSFC(JL).GT.ZEPPRCP) THEN
            ZTPRCP=PRSFC(JL)*ZPSFR
            ZIPRCP=ZTPRCP*PVGRAT(JL)*ZVINTER
            ZMPRCP=MIN(ZIPRCP,(PWLMX(JL)-PWL(JL))/ZCONS1)/ZPSFR
            PWL(JL)=PWL(JL)+ZMPRCP*ZCONS1
            PTSFC(JL)=PRSFC(JL)-ZMPRCP
          ELSE
            PTSFC(JL)=0.
          ENDIF

!          SEA POINTS.

        ELSE
          PWL(JL)=0.
          PTSFC(JL)=PRSFC(JL)
          PTSFL(JL)=PRSFL(JL)
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE SRFWL
