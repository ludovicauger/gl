      SUBROUTINE SRFMAIN(
     &   KIDIA, KFDIA, KLON, KLEV, KLEVS, KSTEP
     & , PTSPHY
     & , LDLAND  , LDSICE, LDSURF, LDSI, LDNH
     & , PTSKM1M
     & , PSNM1M  , PTSAM1M
     & , PWLM1M, PWSAM1M
     & , PQHFLV , PQHFLG , PCVS  ,PCVSNOW, PDHFQ , PDHFQS, PDHFQW
     & , PDHFT   ,  PQHFL
     & , PRSFC   , PRSFL , PEMIS, PSLRFL
     & , PSSRFL, PSSFC , PSSFL ,PTHFL
     & , PVGRAT, PWLMX
!-DIAGNOSTICS OUTPUT
     & , PTSDFL , PROFD  , PROFS  ,  PWFSD  , PMELT
     & , PFWEL1, PFWE234 , PFWEV
!-TENDENCIES OUTPUT
     & , PSNE1  , PTSAE1  , PWLE1  , PWSAE1)

!**** *SURF* - UPDATES LAND VALUES OF TEMPERATURE, MOISTURE AND SNOW.

!     P.VITERBO       E.C.M.W.F.     16/03/93.

!     PURPOSE.
!     --------

!          THIS ROUTINE UPDATES THE SEA ICE VALUES OF TEMPERATURE
!     AND THE LAND VALUES OF SOIL TEMPERATURE,
!     SKIN SOIL WATER, MOISTURE IN SOIL LAYERS (IN M SCALED TO THE
!     FIRST RESERVOIR) ) AND SNOW DEPTH (IN WATER EQUIVALENT).
!     THIS IS DONE FOR TEMPERATURE VIA A FORWARD TIME STEP
!     DAMPED WITH SOME IMPLICIT LINEAR CONSIDERATIONS: AS IF ALL FLUXES
!     THAT EXPLICITELY DEPEND ON THE VARIABLE HAD ONLY A LINEAR
!     VARIATION AROUND THE T-1 VALUE. FOR MOISTURE THE ATMOSPHERIC
!     FLUXES ARE TREATED IMPLICIT, WHILE THE SOIL TRANSFER IS "FULLY
!     SEMI-IMPLICIT" SIMILAR TO VERTICAL DIFFUSION. FOR CONSISTENCY WITH T
!     ATMOSPHERIC TREATMENT A TIME FILTER IS APPLIED TO ALL SURFACE
!     PRONOSTIC VARIABLES. HOWEVER ONLY THE FORWARD HALF OF THE TIME
!     FILTER IS USED TO KEEP THE PING INDEFINITELY TRACES OF SNOW FOR
!     EXAMPLE. LOWER BOUNDARY CONDITONS ARE NO HEAT FLUX AND FREE
!     DRAINAGE.

!**   INTERFACE.
!     ----------

!          *SURF* IS CALLED FROM *CALLPAR*.
!          THE ROUTINE TAKES ITS INPUT FROM THE LONG-TERM STORAGE:
!     TSA,WL,WSA,SN AT T-1,TSK,SURFACE FLUXES COMPUTED IN OTHER PARTS OF
!     THE PHYSICS, AND W AND LAND-SEA MASK. IT RETURNS AS AN OUTPUT
!     TENDENCIES TO THE SAME VARIABLES (TSA,WL,WSA,SN).


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLEV*       NUMBER OF LEVELS
!    *KLON*       NUMBER OF GRID POINTS PER PACKET
!    *KLEVS*      NUMBER OF SOIL LAYERS
!    *KSTEP*      CURRENT TIME STEP

!     INPUT PARAMETERS (REAL):

!    *PSICE*      .LT.0.5 FOR LATITUDE ROWS WITH NO SEA ICE POINTS
!    *PEPS*       COEFFICIENT FOR TIME FILTER
!    *PTSPHY*     TIME STEP FOR THE PHYSICS                      S

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)
!    *LDSURF*     TRUE IF SURFACE COMPUTATION WANTED
!    *LDSICE*     SEA ICE MASK (.T. OVER SEA ICE)
!    *LDSI*       TRUE IF THERMALLY RESPONSIVE SEA ICE IS WANTED
!    *LDNH*       TRUE FOR NORTHERN HEMISPHERE LATITUDE ROW

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):

!    *PSNM1M*     SNOW (EQUIVALENT WATER DEPTH)                  M
!    *PTSAM1M*    SOIL TEMPERATURE                               K
!    *PWLM1M*     SKIN RESERVOIR WATER CONTENT                   M
!    *PWSAM1M*    SOIL MOISTURE                               SCALED M
!    *PQHFLV*       JQV            ; JQV: MOIST.FL. VEGET    KG/(SM2)
!    *PQHFLG*       JQG            ; JQG: MOIST.FL. BARE S.  KG/(SM2)
!    *PCVS*       SNOW COVER (GRID BOX FRACTION)
!    *PCVSNOW*    FRACTION OF THE VEGETATION COVERED BY SNOW
!    *PDHFQ*      D/DWS (JQV+JQG)                              KG/M**3/S
!    *PDHFQS*     D/DSN (JQSN)                                 KG/M**3/S
!    *PDHFQW*     D/DWL (JQL)                                  KG/M**3/S
!    *PDHFT*      D/DTS (JH)                                    W/M**2/K
!    *PQHFL*      LATENT HEAT FLUX                              W/M**2
!    *PRSFC*      CONVECTIVE RAIN FLUX AT THE SURFACE          KG/M**2/S
!    *PRSFL*      LARGE SCALE RAIN FLUX AT THE SURFACE         KG/M**2/S
!    *PEMIS*      MODEL SURFACE LONGWAVE EMISSIVITY
!    *PSLRFL*     NET LONGWAVE  RADIATION AT THE SURFACE         W/M**2
!    *PSSRFL*     NET SHORTWAVE RADIATION AT THE SURFACE         W/M**2
!    *PSSFC*      CONVECTIVE  SNOW FLUX AT THE SURFACE         KG/M**2/S
!    *PSSFL*      LARGE SCALE SNOW FLUX AT THE SURFACE         KG/M**2/S
!    *PTHFL*      SENSIBLE + LATENT HEAT FLUX                    W/M**2
!    *PVGRAT*     VEGETATION RATIO
!    *PWLMX*      MAXIMUM SKIN RESERVOIR CAPACITY                M
!    *PTSKM1M*    SKIN TEMPERATURE                               K

!     OUTPUT PARAMETERS (TENDENCIES):

!    *PSNE1*      SNOW (EQUIVALENT WATER DEPTH) TENDENCY        M/S
!    *PTSAE1*     SOIL TEMPERATURE TENDENCY                     K/S
!    *PWLE1*      SKIN RESERVOIR WATER CONTENT TENDENCY         M/S
!    *PWSAE1M*    SOIL MOISTURE TENDENCY                   (SCALED M)/S

!     OUTPUT PARAMETERS (DIAGNOSTIC):

!    *PTSDFL*     UPWARD FLUX BETWEEN SURFACE AND DEEP LAYER   W/M**2
!    *PROFD*      DEEP LAYER RUN-OFF                            M/S
!    *PROFS*      SURFACE RUN-OFF                               M/S
!    *PWFSD*      WATER FLUX BETWEEN LAYER 1 AND 2              M/S
!    *PMELT*      WATER FLUX CORRESPONDING TO SURFACE SNOW MELT M/S
!    *PFWEL1*     EVAPORATION FROM THE SKIN AND TOP LAYER       M/S
!                 (BARE GROUND+SKIN+ROOT EXTRACTION 1ST LAYER)
!    *PFWE234*    ROOT EXTRACTION FROM LAYERS 2+3+4             M/S
!    *PFWEV*      EVAPORATION OVER LAND SURFACE                 M/S
!                    (PFWEL1+PFWE234)


!     METHOD.
!     -------

!          STRAIGHTFORWARD ONCE THE DEFINITION OF THE CONSTANTS IS
!     UNDERSTOOD. FOR THIS REFER TO DOCUMENTATION. FOR THE TIME FILTER
!     SEE CORRESPONDING PART OF THE DOCUMENTATION OF THE ADIABATIC CODE.

!     EXTERNALS.
!     ----------

!          *SRFT*   COMPUTES THE TEMPERATURE CHANGES BEFORE THE SNOW
!                   MELTING.
!          *SRFWL*  COMPUTES THE SKIN RESERVOIR CHANGES.
!          *SRFWEXC*COMPUTES THE RUN-OFF AND SETS THE COEFFICIENTS OF
!                   THE TRIDIAGONAL MOISTURE SYSTEM OF EQUATIONS.
!          *SRFWDIF*SOLUTION OF THE TRIDIAGONAL MOISTURE SYSTEM OF EQUATIO
!          *SRFWINC*INCRMENTS OF SOIL MOSITURE, COMPUTATION OF DIAGNOSTICS
!          *SRFSN*  COMPUTES SNOW DEPTH CHANGES BEFORE SNOW MELTING.
!          *SRFSML* COMPUTES TEMPERATURE, SKIN RESERVOIR, SOIL WATER
!                   AND SNOW DEPTH CHANGES DUE TO SNOW MELTING.
!          *SRFWNG* CORRECTIONS TO AVOID NEGATIVE SOIL MOISTURE.

!     REFERENCE.
!     ----------

!          SEE SOIL PROCESSES' PART OF THE MODEL'S DOCUMENTATION FOR
!     DETAILS ABOUT THE MATHEMATICS OF THIS ROUTINE.

!     ------------------------------------------------------------------


      USE YOETHF   , ONLY : RHOH2O
      USE YOEVEG   , ONLY : REPEVAP


!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------


      REAL PTSKM1M(KLON)
      REAL PSNM1M(KLON)   ,PTSAM1M(KLON,KLEVS)   ,
     &     PWLM1M(KLON)   ,PWSAM1M(KLON,KLEVS)
      REAL PQHFLV(KLON)   ,PQHFLG(KLON)          ,PCVS(KLON)     ,
     &     PCVSNOW(KLON)  ,
     &     PDHFQ(KLON)    ,PDHFQS(KLON)          ,PDHFQW(KLON)   ,
     &     PDHFT(KLON)    ,PQHFL(KLON)           ,PRSFC(KLON)    ,
     &     PRSFL(KLON)    ,PEMIS(KLON)           ,PSLRFL(KLON)   ,
     &     PSSRFL(KLON)   ,PSSFC(KLON)           ,PSSFL(KLON)    ,
     &     PTHFL(KLON)    ,PVGRAT(KLON)          ,PWLMX(KLON)
      REAL PTSDFL(KLON)   ,PROFD(KLON)           ,PROFS(KLON)    ,
     &     PMELT(KLON)    ,PWFSD(KLON)           ,PFWEL1(KLON)   ,
     &     PFWE234(KLON)  ,PFWEV(KLON)
      REAL PSNE1(KLON)    ,PTSAE1(KLON,KLEVS)    ,
     &     PWLE1(KLON)    ,PWSAE1(KLON,KLEVS)

      LOGICAL LDSURF,LDSI
      LOGICAL LDLAND(KLON),LDSICE(KLON)          ,LDNH(KLON)

!*         0.2    DECLARATION OF LOCAL VARIABLES.
!                 ----------- -- ----- ----------

      REAL ZSN(KLON)      ,ZTSA(KLON,KLEVS)      ,
     &     ZWL(KLON)      ,ZWSA(KLON,KLEVS)
      REAL ZROS(KLON)     ,ZROD(KLON)            ,ZDHDIF(KLON)   ,
     &     ZCFW(KLON,KLEVS),ZRHSW(KLON,KLEVS), ZWSADIF(KLON,KLEVS),
     &     ZSAWGFL(KLON,KLEVS),ZCTSA(KLON,KLEVS)
      REAL ZTSFC(KLON),ZTSFL(KLON),ZCVGHL(KLON)

!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS, INITIALISE ARRAYS.
!                --- -- ---- -----------------------------

!     COMPUTATIONAL CONSTANTS.

      ZTMST=PTSPHY
      IF(KSTEP.EQ.0) THEN
        ZDIAGT=ZTMST
        ZDIAGS=1.0
      ELSE
        ZDIAGT=0.5*ZTMST
        ZDIAGS=0.5
      ENDIF
      ZDIAGW=ZDIAGT/RHOH2O
      ZBUD=1.
      DO JL=KIDIA,KFDIA
        PFWEL1(JL)=0.
        PFWE234(JL)=0.
        IF(LDLAND(JL)) THEN
          ZCVGHL(JL)=ABS(PQHFLV(JL))/
     &               MAX(REPEVAP,ABS(PQHFLV(JL))+ABS(PQHFLG(JL)))
        ELSE
          ZCVGHL(JL)=1.
        ENDIF
      ENDDO


!     ------------------------------------------------------------------

!*         2.     NEW SURFACE VALUES BEFORE SNOW MELT.
!                 --- ------- ------ ------ ---- -----

!*         2.1     COMPUTE SOIL HEAT CAPACITY.

      CALL SRFRCG(
     &       KIDIA  , KFDIA  , KLON   , KLEVS ,
     &       LDLAND , LDSICE ,
     &       PSNM1M , PTSAM1M, PCVSNOW, PVGRAT,
     &       ZCTSA)

!*         2.2     TEMPERATURE CHANGES.

      CALL SRFT(
     &       KIDIA  , KFDIA  , KLON   , KLEV ,KLEVS  ,
     &       ZTMST  ,
     &       PSNM1M , PTSAM1M, PWSAM1M,
     &       PTSKM1M, PCVS   , PCVSNOW,
     &       PEMIS  , PDHFT  , PSLRFL , PSSRFL , PTHFL, PVGRAT, ZCTSA,
     &       ZTSA,
     &       PTSDFL ,
     &       LDLAND , LDSICE , LDSI   ,LDNH)

!*         2.3     SKIN RESERVOIR AND ASSOCIATED RUNOFF CHANGES.

      CALL SRFWL(
     &      KIDIA,KFDIA,KLON,
     &      ZTMST,
     &      PWLM1M,
     &      PDHFQW,PVGRAT,PWLMX,
     &      PQHFL,PRSFC,PRSFL,
     &      ZWL,PFWEL1,ZTSFC,ZTSFL,
     &      LDLAND)

!*         2.4  COMPUTATION OF SOIL MOISTURE DIFFUSIVITY AND RIGHT HAND
!                 SIDES

      CALL SRFWEXC(
     &       KIDIA,KFDIA,KLON,KLEVS,
     &       ZTMST,
     &       PWSAM1M,
     &       ZCVGHL,PDHFQ,PQHFL,ZTSFC,ZTSFL,
     &       PROFS,ZCFW,ZRHSW,ZDHDIF,
     &       ZSAWGFL,PFWEL1,PFWE234,
     &       LDLAND)

!*         2.5  SOLUTION OF TRIDIAGONAL SYSTEM OF EQUATIONS

      CALL SRFWDIF(
     &    KIDIA,KFDIA,KLON,KLEVS,
     &    PWSAM1M,ZCFW,ZRHSW,ZDHDIF,
     &    ZWSADIF,
     &    LDLAND)

!*         2.6  UPDATE SOIL MOISTURE VALUES

      CALL SRFWINC(
     &    KIDIA,KFDIA,KLON,KLEVS,
     &    ZTMST,
     &    PWSAM1M,ZWSADIF,ZSAWGFL,ZCFW,
     &    ZWSA,PWFSD,
     &    LDLAND)

!*         2.7     SNOW DEPTH CHANGES.

      CALL SRFSN(
     &       KIDIA,KFDIA,KLON,
     &       ZTMST,
     &       PSNM1M,
     &       PCVS,PDHFQS,PSSFC,PSSFL,
     &       ZSN,
     &       LDLAND)

!     ------------------------------------------------------------------

!*         3.     SNOW MELT AND CORRECTIONS (INCLUDING RUN OFF).
!                 ---- ---- --- ----------- ---------- --- -----

!*         3.1    SNOW MELT.

      CALL SRFSML(
     &       KIDIA,KFDIA,KLON,
     &       ZTMST,
     &       PCVSNOW,PVGRAT,PWLMX,
     &       ZTSA(1,1),ZTSA(1,2),ZSN,ZWL,ZWSA(1,1),
     &       PROFS,PMELT,
     &       LDLAND)

!     ------------------------------------------------------------------

!*         4. NEGATIVE SOIL MOISTURE CORRECTIONS.
!             -------- ---- -------- ------------

!*         4.1     WATER CORRECTIONS.

      CALL SRFWNG(
     &       KIDIA,KFDIA,KLON,KLEVS,
     &       ZTMST,
     &       ZWL,ZWSA,
     &       PROFS,PROFD,PVGRAT,PWFSD,
     &       LDLAND)

!*         4.2     CONTRIBUTION OF BOTTOM DRAINAGE TO TOTAL RUNOFF.

      DO JL=KIDIA,KFDIA
        IF(LDLAND(JL)) THEN
          PROFD(JL)=PROFD(JL)-ZSAWGFL(JL,KLEVS)*ZTMST/RHOH2O
        ENDIF
      ENDDO


!     ------------------------------------------------------------------

!*         5.     COMPUTE TENDENCIES (TEND. FOR TSK COMP. IN VDIFF)
!                 ------- ---------- ------------------------------

!*         5.1   TENDENCIES
      DO JL=KIDIA,KFDIA
        PWLE1(JL) =PWLE1(JL)+(ZWL(JL)-PWLM1M(JL))/ZTMST
        PSNE1(JL) =PSNE1(JL)+(ZSN(JL)-PSNM1M(JL))/ZTMST
      ENDDO
      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          PTSAE1(JL,JK)=PTSAE1(JL,JK)+(ZTSA(JL,JK)-PTSAM1M(JL,JK))/ZTMST
          PWSAE1(JL,JK)=PWSAE1(JL,JK)+(ZWSA(JL,JK)-PWSAM1M(JL,JK))/ZTMST
        ENDDO
      ENDDO

!*         5.2  DIAGNOSTICS
      DO JL=KIDIA,KFDIA
        PFWEV(JL)=PFWEL1(JL)+PFWE234(JL)
        PROFS(JL) =PROFS(JL)/ZTMST
        PROFD(JL) =PROFD(JL)/ZTMST
        PTSDFL(JL)=-PTSDFL(JL)
        PWFSD(JL) =-PWFSD(JL)
      ENDDO

      RETURN
      END SUBROUTINE SRFMAIN
