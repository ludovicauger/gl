      SUBROUTINE TESTLI

!**** *TESTLI*  - Verify the tangent linear model / direct model


!     PURPOSE.
!     --------
!           Verify the tangent linear model / direct model.

!**   INTERFACE.
!     ----------
!        *CALL* *TESTLI*

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        NONE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.   SU2YOM - INITIALIZE LEVEL 2 COMMONS
!     ----------   SUALLT - ALLOCATE SPACE FOR TRAJECTORY
!                  CNT3   - CONTROLS DIRECT INTEGRATION
!                  SUPERT - INITIALIZE PERTURBATION
!                  CAIN   - CANONICAL INJECTION
!                  CNT3TL - CONTROLS TANGENT LINEAR INTEGRATION
!                  CAININ - INVERSE OF THE CANONICAL INJECTION
!                  SCAAS  - SCALAR PRODUCT
!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        Patrick Moll  *DMN*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 89-04-01
!        J.N Thepaut:91-09-18 . physically sound perturbations (to takeover
!        the mistakes dawned by Patrick's intrinsic alcoholism.
!        A. Horanyi: 95-07-30 for ALADIN
!        L. Isaksen : 95-06-06 Reordering of spectral arrays
!        L. Isaksen : 96-02-20 Change VATRA to ZVATRA
!        M.Hamrud   : 98-01-10 Minimisation parallelized
!        E.Holm     : 98-04-26 Ozone included
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE   ,LSPO3
      USE YOMCT0   , ONLY : LELAM
      USE YOMCT1   , ONLY : N1HIS
      USE YOMCVA   , ONLY : NVADIM   ,VAZX
      USE YOMCAIN  , ONLY : CAIN     ,CAININ
      USE YOM_DISTRIBUTED_VECTORS

      IMPLICIT LOGICAL(L)

      TYPE (DISTRIBUTED_VECTOR) ZVATRA(8)
      REAL ZVATRA_ND(NVADIM,8)
      REAL ZVAZX(NVADIM)
!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ----------------
      DO JJ=1,8
        CALL ALLOCATE_VECTOR(ZVATRA(JJ),NVADIM)
      ENDDO

!*       1.1   INITIALIZE YOMCT2

      CALL SU2YOM

!*       1.2   ALLOCATE EXTRA SPACE FOR TRAJECTORY.

      CALL SUALLT
      IF (LELAM) CALL SUELLT

!*       1.3   INITIALIZATION OF THE BASIC PERTURBATION

      ZVALU=1.
      CALL SUPERT(0,ZVAZX,ZVALU)
      VAZX=ZVAZX(:)

!*       1.4   STORAGE OF THE BASIC STATE

      IF (LELAM) THEN
        CALL ECAININ(NVADIM,ZVATRA(5))
      ELSE 
        CALL CAININ(ZVATRA(5))
      ENDIF

!*       1.5   COMPUTATION OF THE TRAJECTORY

      IF (LELAM) THEN
        CALL ECAIN(NVADIM,ZVATRA(5))
      ELSE
        CALL CAIN(ZVATRA(5))
      ENDIF
      N1HIS=1
      CALL CNT3
      IF (LELAM) THEN
        CALL ECAININ(NVADIM,ZVATRA(1))
      ELSE 
        CALL CAININ (ZVATRA(1))
      ENDIF

!*       1.6   COMPUTATION OF THE PERTURBATION

      ZVATRA(2)%LOCAL(:)=VAZX%LOCAL(:)

!*       1.7   COMPUTATION OF CNT3TL * PERT

      IF (LELAM) THEN
        CALL ECAIN(NVADIM,ZVATRA(2))
      ELSE
        CALL CAIN(ZVATRA(2))
      ENDIF 
      N1HIS=0
      CALL CNT3TL
      N1HIS=1
      IF (LELAM) THEN
        CALL ECAININ(NVADIM,ZVATRA(3))
      ELSE 
        CALL CAININ(ZVATRA(3))
      ENDIF
!     ------------------------------------------------------------------

!*       2.    LOOP OVER LAMBDA ( PERT. = LAMBDA * BASIC PERT. )
!              -------------------------------------------------

      DO JLAMDA=10,0,-1

!*       2.1   COMPUTATION OF ( STATE + PERT )

        ZVATRA(4)%LOCAL(:)=ZVATRA(5)%LOCAL(:)+
     &   ZVATRA(2)%LOCAL(:)*10.**(-JLAMDA)

!*       2.2   COMPUTATION OF CNT3 ( STATE + PERT )

        IF (LELAM) THEN
          CALL ECAIN(NVADIM,ZVATRA(4))
        ELSE
          CALL CAIN(ZVATRA(4))
        ENDIF
        N1HIS=0
        CALL CNT3
        N1HIS=1
        IF (LELAM) THEN
          CALL ECAININ(NVADIM,ZVATRA(6))
        ELSE 
          CALL CAININ(ZVATRA(6))
        ENDIF

!*     2.3   COMPUTATION OF CNT3(STATE+PERT)-CNT3(STATE) /CNT3TL(PERT)


        ZVATRA(7)%LOCAL(:)=ZVATRA(6)%LOCAL(:)-ZVATRA(1)%LOCAL(:)
        WHERE(ZVATRA(3)%LOCAL(:).NE.0.)
        ZVATRA(8)%LOCAL(:)=ZVATRA(7)%LOCAL(:)/
     &   (ZVATRA(3)%LOCAL(:)*10.**(-JLAMDA))
        ELSEWHERE
         ZVATRA(8)%LOCAL(:)=-5555555555.
        END WHERE


!*       2.4   PRINT OF THE RESULTS

        DO JJ=1,8
          ZVATRA_ND(:,JJ)=ZVATRA(JJ)
        ENDDO

        WRITE(UNIT=NULOUT,FMT='('' TEST OF THE TANGENT LINEAR '')')
        WRITE(UNIT=NULOUT,FMT='('' LAMBDA =  '',I3)') -JLAMDA
        INMAS=NVADIM/50
        IPARA=NFLSUR*NSEFRE
        DO JNME=1,NVADIM,INMAS
          IF(JNME.LE.IPARA) THEN
            WRITE(UNIT=NULOUT,FMT='('' VORT.  I = '',I6,'' RAT = '',
     &       E22.16,2X,
     &       7(E11.5,1X))')
     &       JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),
     &       ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),
     &       ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),
     &       ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
          ELSEIF(JNME.LE.2*IPARA) THEN
            WRITE(UNIT=NULOUT,FMT='('' DIVE.  I = '',I6,'' RAT = '',
     &       E22.16,2X,
     &       7(E11.5,1X))')
     &       JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),
     &       ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),
     &       ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),
     &       ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
          ELSEIF(JNME.LE.3*IPARA) THEN
            WRITE(UNIT=NULOUT,FMT='('' TEMP.  I = '',I6,'' RAT = '',
     &       E22.16,2X,
     &       7(E11.5,1X))')
     &       JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),
     &       ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),
     &       ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),
     &       ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
          ELSEIF(JNME.LE.4*IPARA) THEN
            WRITE(UNIT=NULOUT,FMT='('' HUMI.  I = '',I6,'' RAT = '',
     &       E22.16,2X,
     &       7(E11.5,1X))')
     &       JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),
     &       ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),
     &       ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),
     &       ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
          ELSEIF(JNME.LE.5*IPARA .AND. LSPO3) THEN
            WRITE(UNIT=NULOUT,FMT='('' OZONE  I = '',I6,'' RAT = '',
     &       E22.16,2X,
     &       7(E11.5,1X))')
     &       JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),
     &       ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),
     &       ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),
     &       ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
          ELSE
            WRITE(UNIT=NULOUT,FMT='('' PRES.  I = '',I6,'' RAT = '',
     &       E22.16,2X,
     &       7(E11.5,1X))')
     &       JNME,ZVATRA_ND(JNME,8),ZVATRA_ND(JNME,7),
     &       ZVATRA_ND(JNME,6),ZVATRA_ND(JNME,5),
     &       ZVATRA_ND(JNME,4),ZVATRA_ND(JNME,3),
     &       ZVATRA_ND(JNME,2),ZVATRA_ND(JNME,1)
          ENDIF
        ENDDO

      ENDDO

      DO JJ=1,8
        CALL DEALLOCATE_VECTOR(ZVATRA(JJ))
      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE TESTLI
