      SUBROUTINE AITOSU 
     & (KLON, KPROF, KFDIA, KLEV, IPFID, PCLDFR, PCLDEM, PAIT, PAIS)

!**** *AITOA*   - LONGWAVE RADIATION, CLOUD EFFECTS

!     PURPOSE.
!     --------
!           COMPUTES THE WEIGHTS OF THE BLACK BODY-DERIVED FLUXES
!           RADIANCES
!
!      NB : NO DISTINCTION IS MADE BETWEEN UPWARD AND DOWNWARD CLOUD
!           EMISSIVITY. THIS HAS NEGLIGIBLE EFFECT ON IR, BECAUSE IR
!           SURFACE EMISSIVITY IS HIGH, AND HAS NO EFFECT ON
!           MICROWAVE.

!**   INTERFACE.
!     ----------

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
! IPFID  : (KLON)              ; PROFILE INDICES (FOR INPUT VECTORS)
! PCLDFR : (KLEV,KPROF)        ; HORIZONTAL CLOUD COVER
! PCLDEM : (KLEV,KLON)         ; UPWARD CLOUD EMISSIVITY
!     ==== OUTPUTS ===
! PAIT   : (KLEV+1,KLON)       ; TOA COEFFICIENTS
! PAIS   : (KLEV+1,KLON)       ; SURFACE COEFFICIENTS

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------
!     Washinsgton and Williamson, 1977
!     Raisanen, 1998

!     EXTERNALS.
!     ----------

!          NONE

!     AUTHOR.
!     -------
!        F. Chevallier 00-03   

!     MODIFICATIONS.
!     --------------
!-----------------------------------------------------------------------

      IMPLICIT NONE

      INTEGER, PARAMETER :: NOVLP = 2
      REAL   , PARAMETER :: REPCLC = 1.E-12

!     DUMMY INTEGER SCALARS
      INTEGER :: KFDIA
      INTEGER :: KLEV
      INTEGER :: KLON

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

      INTEGER :: KPROF
      INTEGER :: IPFID(KLON)
      REAL :: PCLDFR(KLEV,KPROF)
      REAL :: PCLDEM(KLEV,KLON)
      REAL :: PAIT(KLEV+1,KLON)
      REAL :: PAIS(KLEV+1,KLON)

!-----------------------------------------------------------------------

!*       0.2   LOCAL ARRAYS
!              ------------

      REAL :: ZCLEAR(KLON)     , ZCLOUD(KLON),  ZCLM(KLON,KLEV+1)
      REAL :: ZCMAX(KLON)      , ZCONT(KLON),  ZSUM(KLON)
      REAL :: ZCLDFR(KLEV,KLON), ZCLDEM(KLEV,KLON), ZEFFEM(KLEV,KLON)


!     LOCAL INTEGER SCALARS

      INTEGER :: JK, JK1, JL
      REAL :: ZCADJ, ZTR1, ZTR2

!     ------------------------------------------------------------------

!*         1.     EFFECT OF CLOUDINESS ON UPWARD RADIANCES
!                 ----------------------------------------

      ZCLOUD(:) = 0.
      PAIT(:,:) = 0.

!*         1.2     CLOUD COVER MATRIX
!                  ------------------

!*    IN THIS SECTION, 
!     ZCLM(JK2) IS THE OBSCURATION FACTOR BY CLOUD LAYERS BETWEEN
!     HALF-LEVELS JK1 AND JK2 AS SEEN FROM JK1
!     JK1 IS THE TOP OF THE ATMOSPHERE

      ZCLM(:,:) = 0.

!*         1.3     CLOUD COVER BELOW THE LEVEL OF CALCULATION
!                  ------------------------------------------

      DO JL=1,KFDIA
        DO JK=1,KLEV
          ZCLDEM(JK,JL)= MIN(MAX(PCLDEM(JK,JL),REPCLC),1.-REPCLC)
          ZCLDFR(JK,JL)= MIN(MAX(PCLDFR(JK,IPFID(JL)),REPCLC),1.-REPCLC)
          ZEFFEM(JK,JL)= PCLDEM(JK,JL) * PCLDFR(JK,IPFID(JL))
          ZEFFEM(JK,JL)= MIN(MAX(ZEFFEM(JK,JL),REPCLC),1.-REPCLC)
        ENDDO
      ENDDO

!* level of top of the atmosphere
      JK1 = 1

      DO JL = 1,KFDIA
        ZCLEAR(JL)=1.
        ZCLOUD(JL)=0.
        ZCONT(JL) = ZEFFEM(JK1,JL)
        ZSUM(JL) = ZCONT(JL)
        ZCLM(JL,JK1+1) = ZSUM(JL)
        ZCMAX(JL) = ZCLDFR(JK1,JL)
      ENDDO

      IF (NOVLP == 1) THEN
!* maximum-random
        DO JK = JK1 , KLEV       ! layer loop
          DO JL = 1,KFDIA
            ZCLEAR(JL)=ZCLEAR(JL)*(1.-MAX(ZEFFEM(JK,JL),ZCLOUD(JL)))
     &        /(1.-MIN(ZCLOUD(JL),1.-REPCLC))
            ZCLM(JL,JK+1) = 1. - ZCLEAR(JL)
            ZCLOUD(JL) = ZEFFEM(JK,JL)
          ENDDO
        ENDDO
      ELSEIF (NOVLP == 2) THEN
!* maximum-random (improved)
        DO JK = JK1 + 1 , KLEV  ! layer loop
          DO JL = 1,KFDIA
            ZTR1 = ZCONT(JL)/ZEFFEM(JK-1,JL)
            ZTR2 = (1.-(ZSUM(JL)-ZCONT(JL))-ZTR1*ZCLDFR(JK-1,JL))
     &        /(1.-ZCLDFR(JK-1,JL))
            ZCADJ = MIN(ZCLDFR(JK,JL),ZCLDFR(JK-1,JL))
            ZCONT(JL) = ZCLDEM(JK,JL)*(ZCADJ*(1.-ZCLDEM(JK-1,JL))*ZTR1 
     &        +(ZCLDFR(JK,JL)-ZCADJ)*ZTR2)
            ZSUM(JL) = ZSUM(JL) + ZCONT(JL)
            ZCLM(JL,JK+1) = ZSUM(JL)
          ENDDO
        ENDDO
      ENDIF

!*         1.3     FLUXES FOR PARTIAL/MULTIPLE LAYERED CLOUDINESS
!                  ----------------------------------------------

!*                 CONTRIBUTION FROM CLEAR-SKY FRACTION

      DO JL = 1,KFDIA
        PAIT(KLEV+1,JL) = 1. - ZCLM(JL,KLEV+1)
      ENDDO

!*                 CONTRIBUTION FROM CLOUDY LAYERS

      DO JK = JK1, KLEV  ! layer loop
        DO JL = 1,KFDIA
          PAIT(JK,JL) = ZCLM(JL,JK+1) - ZCLM(JL,JK)
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*         2.      EFFECT OF CLOUDINESS ON DOWNWARD RADIANCES
!                  ------------------------------------------

      ZCLOUD(:) = 0.
      PAIS(:,:) = 0.

!*         2.1     CLOUD COVER MATRIX
!                  ------------------

!*    ZCLM(JK) IS NOW THE OBSCURATION FACTOR BY CLOUD LAYERS BETWEEN
!     SURFACE AND JK AS SEEN FROM THE SURFACE

      ZCLM(:,:) = 0.

!*         2.2     CLOUD COVER BELOW THE LEVEL OF CALCULATION
!                  ------------------------------------------

      DO JL=1,KFDIA
        DO JK=1,KLEV
          ZEFFEM(JK,JL)= MIN(MAX(ZEFFEM(JK,JL),REPCLC),1.-REPCLC)
        ENDDO
      ENDDO

      DO JL = 1,KFDIA
        ZCLEAR(JL)=1.
        ZCLOUD(JL)=0.
        ZCONT(JL) = ZEFFEM(KLEV,JL)
        ZSUM(JL) = ZCONT(JL)
        ZCLM(JL,KLEV) = ZSUM(JL)
        ZCMAX(JL) = ZCLDFR(KLEV,JL)
      ENDDO

      IF (NOVLP == 1) THEN
!* maximum-random
        DO JK = KLEV, 1, -1       ! layer loop
          DO JL = 1,KFDIA
            ZCLEAR(JL)=ZCLEAR(JL)*(1.-MAX(ZEFFEM(JK,JL),ZCLOUD(JL)))
     &        /(1.-MIN(ZCLOUD(JL),1.-REPCLC))
            ZCLM(JL,JK) = 1. - ZCLEAR(JL)
            ZCLOUD(JL) = ZEFFEM(JK,JL)
          ENDDO
        ENDDO
      ELSEIF (NOVLP == 2) THEN
!* maximum-random (improved)
        DO JK = KLEV - 1, 1, -1  ! layer loop
          DO JL = 1,KFDIA
            ZTR1 = ZCONT(JL)/ZEFFEM(JK+1,JL)
            ZTR2 = (1.-(ZSUM(JL)-ZCONT(JL))-ZTR1*ZCLDFR(JK+1,JL))
     &        /(1.-ZCLDFR(JK+1,JL))
            ZCADJ = MIN(ZCLDFR(JK,JL),ZCLDFR(JK+1,JL))
            ZCONT(JL) = ZCLDEM(JK,JL)*(ZCADJ*(1.-ZCLDEM(JK+1,JL))*ZTR1 
     &        +(ZCLDFR(JK,JL)-ZCADJ)*ZTR2)
            ZSUM(JL) = ZSUM(JL) + ZCONT(JL)
            ZCLM(JL,JK) = ZSUM(JL)
          ENDDO
        ENDDO
      ENDIF

!*         2.3     FLUXES FOR PARTIAL/MULTIPLE LAYERED CLOUDINESS
!                  ----------------------------------------------

!*                 CONTRIBUTION FROM CLEAR-SKY FRACTION

      DO JL = 1,KFDIA
        PAIS(KLEV+1,JL) = 1. - ZCLM(JL,1)
      ENDDO

!*                 CONTRIBUTION FROM CLOUDY LAYERS

      DO JK = 1, KLEV  ! layer loop
        DO JL = 1,KFDIA
          PAIS(JK,JL) = ZCLM(JL,JK) - ZCLM(JL,JK+1)
        ENDDO
      ENDDO

!-----------------------------------------------------------------------

      RETURN
      END SUBROUTINE AITOSU
