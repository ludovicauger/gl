      SUBROUTINE SRFRCG(
     &  KIDIA  , KFDIA  , KLON     , KLEVS ,
     &  LDLAND , LDSICE ,
     &  PSNM1M , PTSAM1M, PCVSNOW  , PVGRAT,
     &  PCTSA)

!**** *SRFT* - COMPUTES SOIL VOLUMETRIC HEAT CAPACITY.

!     P.VITERBO      E.C.M.W.F.     14/10/93

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE APARENT VOLUMETRIC HEAT CAPACITY
!          IN THE SOIL, TAKING INTO ACCOUNT SNOW. APPARENT STANDS FOR
!          THE FACT THAT THE EFFECTS OF FREEZING AND MELTING OF WATER
!          IN THE SOIL ARE TAKEN INTO ACCOUNT.

!**   INTERFACE.
!     ----------

!          *SRFRCG* IS CALLED FROM *SRFT* AND DIAGNOSTIC (DDH) ROUTINES.


!     PARAMETER   DESCRIPTION                                    UNITS
!     ---------   -----------                                    -----

!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*      START POINT
!    *KFDIA*      END POINT
!    *KLON*       NUMBER OF GRID POINTS PER PACKET
!    *KLEVS*      NUMBER OF SOIL LAYERS

!     INPUT PARAMETERS (LOGICAL):

!    *LDLAND*     LAND/SEA MASK (TRUE/FALSE)
!    *LDSICE*     SEA ICE MASK (.T. OVER SEA ICE)

!     INPUT PARAMETERS AT T-1 OR CONSTANT IN TIME (REAL):

!    *PSNM1M*     SNOW (EQUIVALENT WATER DEPTH)                  M
!    *PTSAM1M*    SOIL TEMPERATURE                               K
!    *PVGRAT*     VEGETATION RATIO
!    *PCVSNOW*    FRACTION OF THE VEGETATION COVERED BY SNOW


!     OUTPUT PARAMETERS:

!    *PCTSA*      VOLUMETRIC HEAT CAPACITY                      J/K/M**3


!     METHOD.
!     -------

!          STRAIGHTFORWARD ONCE THE DEFINITION OF THE CONSTANTS IS
!     UNDERSTOOD. FOR THIS REFER TO DOCUMENTATION.

!     EXTERNALS.
!     ----------

!          NONE.

!     REFERENCE.
!     ----------

!     ------------------------------------------------------------------

      USE YOMCST   , ONLY : R        ,RLMLT
      USE YOETHF   , ONLY : RHOH2O
      USE YOESOIL  , ONLY : RRCSOIL  ,RWCAP    ,RGH2O    ,RTF1     ,
     &            RTF2     ,RTF3     ,RTF4     ,RRCSICE  ,RDAT     ,RDAW

      IMPLICIT LOGICAL(L)


!*         0.1    DECLARATION OF GLOBAL VARIABLES.
!                 ----------- -- ------ ----------


      LOGICAL LDLAND(KLON),LDSICE(KLON)
      REAL PSNM1M(KLON)   ,PTSAM1M(KLON,KLEVS)   ,PCVSNOW(KLON)
      REAL PVGRAT(KLON)
      REAL PCTSA(KLON,KLEVS)

      REAL ZDFDT(KLON,KLEVS)

!     ------------------------------------------------------------------

!*         1.    SET UP SOME CONSTANTS.
!                --- -- ---- ----------


!*               PHYSICAL CONSTANTS.
!                -------- ----------

      ZD1=RDAT(1)
      ZD2=RDAT(2)
      ZD3=RDAT(3)
      ZD4=RDAT(4)
      ZGICE=0.5*RGH2O
      ZSNOWI=1./ZD1
      ZRCSICE=RRCSICE

!     ------------------------------------------------------------------

!*         2. CONTRIBUTION TO APPARENT HEAT CAPACITY.
!             ---------------------------------------

!          CONTRIBUTION TO APPARENT HEAT CAPACITY, TAKING INTO ACCOUNT
!          FREEZING/MELTING OF SOIL WATER.


      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          IF (LDLAND(JL)) THEN

!     NOTE: ZDFDT STANDS FOR D/DT OF THE FUNCTION F(T) IN THE
!           ROUTINE SRFENE

            IF(PTSAM1M(JL,JK).LT.RTF1.AND.PTSAM1M(JL,JK).GT.RTF2) THEN
              ZDFDT(JL,JK)=-0.5*RTF4*COS(RTF4*(PTSAM1M(JL,JK)-RTF3))
            ELSE
              ZDFDT(JL,JK)=0.
            ENDIF
          ENDIF 
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*         3. COMPUTE HEAT CAPACITIES.
!             ------------------------

      DO JL=KIDIA,KFDIA

        IF (LDLAND(JL)) THEN

!          SOIL THERMAL COEFFICIENTS MODIFIED WHEN SNOW COVERS
!          THE GROUND AND IS PARTIALLY MASKED BY THE VEGETATION.

          ZWA=PVGRAT(JL)*RWCAP/RDAW(1)
          ZCVS=MIN(1.,PSNM1M(JL)*ZSNOWI)
          ZCVSUVG=ZCVS*PVGRAT(JL)*(1.-PCVSNOW(JL))
          ZCVS=ZCVS-ZCVSUVG
          ZRCGS=RRCSOIL
          ZRCGS=ZRCGS-RLMLT*RHOH2O*ZWA*ZDFDT(JL,1)
          PCTSA(JL,1)=ZCVS*ZGICE+(1.-ZCVS)*ZRCGS
          ZRCGD=RRCSOIL
          ZRCGD=ZRCGD-RLMLT*RHOH2O*ZWA*ZDFDT(JL,2)
          PCTSA(JL,2)=(ZD1/ZD2)*ZCVSUVG*ZGICE+
     &               (1.-(ZD1/ZD2)*ZCVSUVG)*ZRCGD
          PCTSA(JL,3)=RRCSOIL-RLMLT*RHOH2O*ZWA*ZDFDT(JL,3)
          PCTSA(JL,4)=RRCSOIL-RLMLT*RHOH2O*ZWA*ZDFDT(JL,4)

!          SEA ICE POINTS

        ELSEIF (LDSICE(JL)) THEN
          PCTSA(JL,1)=ZRCSICE
          PCTSA(JL,2)=0.
          PCTSA(JL,3)=0.
          PCTSA(JL,4)=0.

!          SEA POINTS

        ELSE
          PCTSA(JL,1)=0.
          PCTSA(JL,2)=0.
          PCTSA(JL,3)=0.
          PCTSA(JL,4)=0.
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE SRFRCG
