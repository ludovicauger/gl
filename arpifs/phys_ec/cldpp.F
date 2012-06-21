      SUBROUTINE CLDPP ( KIDIA  , KFDIA , KLON   , KTDIA  , KLEV
     &                 , PAPHM1 , PA    , PL     , PI    
     &                 , PCC    , PCH   , PCL    , PCM    , PCT
     &                 , PCLC   , PQIWP , PQLWP )

!**** *CLDPP*  - COMPUTES CLOUD COVER AND LIQUID WATER PATH

!     PURPOSE.
!     --------
!         THIS ROUTINE COMPUTES CLOUD AMOUNTS FOR THE POSTPROCESSING
!         AND LIQUID WATER PATH, CLOUD WATER AND CLOUD ICE CONTENTS
!         REQUIRED BY THE RADIATION SCHEME FOR THE COMPUTATION 
!         OF THE FLUXES. INPUT ARE THE LIQUID WATER CONTENT AND CLOUD 
!         FRACTION CALCULATED IN CLOUDSC IN THE PREVIOUS TIME STEP

!**   INTERFACE.
!     ----------
!              *CLDPP* IS CALLED FROM *CALLPAR*

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
!     ==== OUTPUTS ===

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS

!     INPUT PARAMETERS (REAL)

!    *PAPRSM1*      PRESSURE ON HALF-LEVELS (T-1)                  PA
!    *PA*           FRACTIONAL CLOUD COVER (T-1)
!    *PL*           LIQUID WATER CONTENT (T-1) (IN GRID VOLUME)   KG/KG
!    *PI*           ICE WATER CONTENT (T-1) (IN GRID VOLUME)      KG/KG

!     OUTPUT PARAMETERS (REAL)

!     FOR POSTPROCESSING:

!    *PCC*          CONVECTIVE CLOUD COVER (0. AT THE MOMENT)
!    *PHC*          CLOUD COVER HIGH CLOUDS
!    *PLC*          CLOUD COVER LOW CLOUDS
!    *PLM*          CLOUD COVER MID-LEVEL CLOUDS
!    *PTT*          TOTAL CLOUD COVER

!     FOR RADIATION:

!    *PCLC*         FRACTIONAL CLOUD COVER
!    *PQIWP*        CLOUD ICE CONTENT                             KG/KG
!    *PQLWP*        CLOUD WATER CONTENT                           KG/KG

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S"

!     AUTHOR.
!     -------
!     CH. JAKOB         *ECMWF*       94-01-27

!     MODIFICATIONS.
!     --------------

!-----------------------------------------------------------------------

      USE YOMCST   , ONLY : R
      USE YOECLD   , ONLY : RETAHB   ,RETAMB   ,REPSEC
      USE YOERDI   , ONLY : REPCLC

      IMPLICIT LOGICAL (L)

!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------


      REAL    PAPHM1(KLON,KLEV+1),     PI(KLON,KLEV),
     &        PA(KLON,KLEV),           PL(KLON,KLEV)

      REAL    PCT(KLON),              
     &        PQIWP(KLON,KLEV),        PQLWP(KLON,KLEV),
     &        PCC(KLON),               PCM(KLON),
     &        PCH(KLON),               PCL(KLON),
     &        PCLC(KLON,KLEV)

!     -----------------------------------------------------------------


!*         1.     SET LEVEL BOUNDARIES FOR CLOUD TYPES
!                 AND INITIALIZE
!                 ------------------------------------


      DO JL=KIDIA,KFDIA
        PCLC(JL,1)=MIN(MAX(PA(JL,1),REPCLC),1.-REPCLC)
        PCT(JL)=1.-PCLC(JL,1)
        PCH(JL)=1.-PCLC(JL,1)
        PCM(JL)=1.
        PCL(JL)=1.
        PCC(JL)=0.
      ENDDO


!          2.     CALCULATE LIQUID WATER PATH, CLOUD WATER AND
!                 ICE CONTENT AND CLOUD FRACTIONS
!                 -----------------------------------------------


      DO JK=2,KLEV
        DO JL=KIDIA,KFDIA
          PCLC(JL,JK)=MIN(MAX(PA(JL,JK),REPCLC),1.-REPCLC)
          ZZETA=PAPHM1(JL,JK)/PAPHM1(JL,KLEV+1)
          LLL=ZZETA.GT.RETAMB
          LLM=ZZETA.LE.RETAMB.AND.ZZETA.GE.RETAHB
          LLH=ZZETA.LT.RETAHB
          IF(PA(JL,JK-1).LT.1.-REPSEC) THEN        
            PCT(JL)=PCT(JL)*(1.-MAX(PA(JL,JK),PA(JL,JK-1)))
     &       /(1.-MIN(PA(JL,JK-1),1.-REPSEC))

            IF(LLH)
     &       PCH(JL)=PCH(JL)*(1.-MAX(PA(JL,JK),PA(JL,JK-1)))
     &       /(1.-MIN(PA(JL,JK-1),1.-REPSEC))

            IF(LLM)
     &       PCM(JL)=PCM(JL)*(1.-MAX(PA(JL,JK),PA(JL,JK-1)))     
     &       /(1.-MIN(PA(JL,JK-1),1.-REPSEC))

            IF(LLL)
     &       PCL(JL)=PCL(JL)*(1.-MAX(PA(JL,JK),PA(JL,JK-1)))    
     &       /(1.-MIN(PA(JL,JK-1),1.-REPSEC))
          ENDIF
        ENDDO
      ENDDO

      DO JK=1,KLEV
        DO JL=KIDIA,KFDIA
          IF(PCLC(JL,JK).GT.REPCLC) THEN
            PQLWP(JL,JK)=PL(JL,JK)
            PQIWP(JL,JK)=PI(JL,JK)      
          ELSE
            PQLWP(JL,JK)=0.
            PQIWP(JL,JK)=0.
          ENDIF
        ENDDO
      ENDDO

      DO JL=KIDIA,KFDIA
        PCT(JL)=1.-PCT(JL)
        PCH(JL)=1.-PCH(JL)
        PCM(JL)=1.-PCM(JL)
        PCL(JL)=1.-PCL(JL)
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CLDPP
