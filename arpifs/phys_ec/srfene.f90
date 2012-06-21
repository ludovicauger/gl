      SUBROUTINE SRFENE(
     &  KIDIA  , KFDIA  , KLON  , KLEVS,
     &  LDLAND , LDSICE ,
     &  PSNM1M , PCVS  , PTSAM1M, PVGRAT,
     &  PENES)

!**** *SRFENE* - COMPUTES SOIL ENERGY FOR EACH LAYER.

!     P.VITERBO      E.C.M.W.F.     26/03/96

!     PURPOSE.
!     --------

!          THIS ROUTINE COMPUTES THE SOIL ENERGY
!          IN THE SOIL, AVOIDING DELICATE SNOW SITUATIONS. APPARENT
!          STANDS FOR THE FACT THAT THE EFFECTS OF FREEZING AND MELTING
!          OF WATER IN THE SOIL ARE TAKEN INTO ACCOUNT.

!**   INTERFACE.
!     ----------

!          *SRFENE* IS CALLED FROM DIAGNOSTIC (DDH) ROUTINES.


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
!    *PCVS*       SNOW COVER (GRID BOX FRACTION)
!    *PTSAM1M*    SOIL TEMPERATURE                               K
!    *PVGRAT*     VEGETATION RATIO


!     OUTPUT PARAMETERS:

!    *PENES*      SOIL VOLUMETRIC ENERGY                         J/M**3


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


      LOGICAL LDLAND(KLON)   ,LDSICE(KLON)
      REAL PSNM1M(KLON)      ,PTSAM1M(KLON,KLEVS)
      REAL PVGRAT(KLON)      ,PCVS(KLON)
      REAL PENES(KLON,KLEVS)

      REAL ZF(KLON,KLEVS)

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

!*         2. CONTRIBUTION TO APPARENT ENERGY.
!             --------------------------------

!          CONTRIBUTION TO APPARENT ENERGY, TAKING INTO ACCOUNT
!          FREEZING/MELTING OF SOIL WATER.

      DO JK=1,KLEVS
        DO JL=KIDIA,KFDIA
          IF (LDLAND(JL)) THEN

!     NOTE: FUNCTION F(T). THE FUNCTION DFDT IN ROUTINE SRFRCG HAS
!           TO BE D/DT (F(T))

            IF(PTSAM1M(JL,JK).LT.RTF1.AND.PTSAM1M(JL,JK).GT.RTF2) THEN
              ZF(JL,JK)=0.5*(1.-SIN(RTF4*(PTSAM1M(JL,JK)-RTF3)))
            ELSEIF (PTSAM1M(JL,JK).LE.RTF2) THEN
              ZF(JL,JK)=1.
            ELSE
              ZF(JL,JK)=0.
            ENDIF
          ENDIF
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*         3. COMPUTE ENERGY.
!             ---------------


!          APPARENT SOIL ENERGY, TAKING INTO ACCOUNT FREEZING/
!          MELTING OF SOIL WATER. NOTHING IS DONE TO THE FIRST LAYER
!          IN THE PRESENCE OF A SIGNIFICANT AMOUNT OF SNOW, BECAUSE OF
!          THE MIXED THERMAL NATURE OF THE SOIL. 

      DO JL=KIDIA,KFDIA

!          SOIL THERMAL COEFFICIENTS MODIFIED WHEN SNOW COVERS
!          THE GROUND AND IS PARTIALLY MASKED BY THE VEGETATION.

        IF (LDLAND(JL)) THEN
          ZWA=PVGRAT(JL)*RWCAP/RDAW(1)
          ZCVS=MIN(1.,PSNM1M(JL)*ZSNOWI)
          ZCVSUVG=ZCVS*PVGRAT(JL)*(1.-PCVS(JL))
          ZCVS=ZCVS-ZCVSUVG
          ZENE=RRCSOIL*PTSAM1M(JL,1)
          ZENE=ZENE-RLMLT*RHOH2O*ZWA*ZF(JL,1)
          PENES(JL,1)=ZCVS*ZGICE*PTSAM1M(JL,1)+(1.-ZCVS)*ZENE
          ZENE=RRCSOIL*PTSAM1M(JL,2)
          ZENE=ZENE-RLMLT*RHOH2O*ZWA*ZF(JL,2)
          PENES(JL,2)=ZD1/ZD2*ZCVSUVG*ZGICE*PTSAM1M(JL,2)+
     &               (1.-ZD1/ZD2*ZCVSUVG)*ZENE
          PENES(JL,3)=RRCSOIL*PTSAM1M(JL,3)
          PENES(JL,3)=PENES(JL,3)-RLMLT*RHOH2O*ZWA*ZF(JL,3)
          PENES(JL,4)=RRCSOIL*PTSAM1M(JL,4)
          PENES(JL,4)=PENES(JL,4)-RLMLT*RHOH2O*ZWA*ZF(JL,4)

!          SEA ICE POINTS

        ELSEIF (LDSICE(JL)) THEN
          PENES(JL,1)=ZRCSICE*PTSAM1M(JL,1)
          PENES(JL,2)=0.
          PENES(JL,3)=0.
          PENES(JL,4)=0.

!          SEA POINTS

        ELSE
          PENES(JL,1)=0.
          PENES(JL,2)=0.
          PENES(JL,3)=0.
          PENES(JL,4)=0.
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE SRFENE
