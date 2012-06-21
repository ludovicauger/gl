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
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NFLSUR   ,NSEFRE
      USE YOMCT0   , ONLY : LELAM
      USE YOMCT1   , ONLY : N1HIS
      USE YOMCVA   , ONLY : NVADIM   ,VAZX

      IMPLICIT LOGICAL(L)

      REAL ZVATRA(8*NVADIM)
!     ------------------------------------------------------------------

!*       1.    INITIALIZATIONS.
!              ----------------


!*       1.1   INITIALIZE YOMCT2

      CALL SU2YOM

!*       1.2   ALLOCATE EXTRA SPACE FOR TRAJECTORY.

      CALL SUALLT
      IF (LELAM) CALL SUELLT

!*       1.3   INITIALIZATION OF THE BASIC PERTURBATION

      ZVALU=1.
      CALL SUPERT(0,VAZX,ZVALU)

!*       1.4   STORAGE OF THE BASIC STATE

      IF (LELAM) THEN
        CALL ECAININ(NVADIM,ZVATRA(NVADIM*4+1))
      ELSE 
        CALL CAININ(NVADIM,ZVATRA(NVADIM*4+1))
      ENDIF

!*       1.5   COMPUTATION OF THE TRAJECTORY

      IF (LELAM) THEN
        CALL ECAIN(NVADIM,ZVATRA(NVADIM*4+1))
      ELSE
        CALL CAIN(NVADIM,ZVATRA(NVADIM*4+1))
      ENDIF
      N1HIS=1
      CALL CNT3
      IF (LELAM) THEN
        CALL ECAININ(NVADIM,ZVATRA(1))
      ELSE 
        CALL CAININ(NVADIM,ZVATRA(1))
      ENDIF

!*       1.6   COMPUTATION OF THE PERTURBATION

      DO JNME=1,NVADIM
        ZVATRA(NVADIM+JNME)=VAZX(JNME)
      ENDDO

!*       1.7   COMPUTATION OF CNT3TL * PERT

      IF (LELAM) THEN
        CALL ECAIN(NVADIM,ZVATRA(NVADIM+1))
      ELSE
        CALL CAIN(NVADIM,ZVATRA(NVADIM+1))
      ENDIF 
      N1HIS=0
      CALL CNT3TL
      N1HIS=1
      IF (LELAM) THEN
        CALL ECAININ(NVADIM,ZVATRA(2*NVADIM+1))
      ELSE 
        CALL CAININ(NVADIM,ZVATRA(2*NVADIM+1))
      ENDIF
!     ------------------------------------------------------------------

!*       2.    LOOP OVER LAMBDA ( PERT. = LAMBDA * BASIC PERT. )
!              -------------------------------------------------

      DO JLAMDA=10,0,-1

!*       2.1   COMPUTATION OF ( STATE + PERT )

        DO JNME=1,NVADIM
          ZVATRA(3*NVADIM+JNME)=ZVATRA(4*NVADIM+JNME)+ZVATRA(NVADIM+
     &     JNME)*
     &     10.**(-JLAMDA)
        ENDDO

!*       2.2   COMPUTATION OF CNT3 ( STATE + PERT )

        IF (LELAM) THEN
          CALL ECAIN(NVADIM,ZVATRA(3*NVADIM+1))
        ELSE
          CALL CAIN(NVADIM,ZVATRA(3*NVADIM+1))
        ENDIF
        N1HIS=0
        CALL CNT3
        N1HIS=1
        IF (LELAM) THEN
          CALL ECAININ(NVADIM,ZVATRA(5*NVADIM+1))
        ELSE 
          CALL CAININ(NVADIM,ZVATRA(5*NVADIM+1))
        ENDIF

!*     2.3   COMPUTATION OF CNT3(STATE+PERT)-CNT3(STATE) /CNT3TL(PERT)

        DO JNME=1,NVADIM
          ZVATRA(6*NVADIM+JNME)=ZVATRA(5*NVADIM+JNME)-ZVATRA(JNME)
          IF(ZVATRA(2*NVADIM+JNME).NE.0.) THEN
            ZVATRA(7*NVADIM+JNME)=ZVATRA(6*NVADIM+JNME)/
     &       (ZVATRA(2*NVADIM+JNME)*10.**(-JLAMDA))
          ELSE
            ZVATRA(7*NVADIM+JNME)=-5555555555.
          ENDIF
        ENDDO

!*       2.4   PRINT OF THE RESULTS

        WRITE(UNIT=NULOUT,FMT='('' TEST OF THE TANGENT LINEAR '')')
        WRITE(UNIT=NULOUT,FMT='('' LAMBDA =  '',I3)') -JLAMDA
        INMAS=NVADIM/50
        IPARA=NFLSUR*NSEFRE
        DO JNME=1,NVADIM,INMAS
          IF(JNME.LE.IPARA) THEN
            WRITE(UNIT=NULOUT,FMT='('' VORT.  I = '',I6,'' RAT = '',
     &       E22.16,2X,
     &       7(E11.5,1X))')
     &       JNME,ZVATRA(7*NVADIM+JNME),ZVATRA(6*NVADIM+JNME),
     &       ZVATRA(5*NVADIM+JNME),ZVATRA(4*NVADIM+JNME),
     &       ZVATRA(3*NVADIM+JNME),ZVATRA(2*NVADIM+JNME),
     &       ZVATRA(1*NVADIM+JNME),ZVATRA(JNME)
          ELSEIF(JNME.LE.2*IPARA) THEN
            WRITE(UNIT=NULOUT,FMT='('' DIVE.  I = '',I6,'' RAT = '',
     &       E22.16,2X,
     &       7(E11.5,1X))')
     &       JNME,ZVATRA(7*NVADIM+JNME),ZVATRA(6*NVADIM+JNME),
     &       ZVATRA(5*NVADIM+JNME),ZVATRA(4*NVADIM+JNME),
     &       ZVATRA(3*NVADIM+JNME),ZVATRA(2*NVADIM+JNME),
     &       ZVATRA(1*NVADIM+JNME),ZVATRA(JNME)
          ELSEIF(JNME.LE.3*IPARA) THEN
            WRITE(UNIT=NULOUT,FMT='('' TEMP.  I = '',I6,'' RAT = '',
     &       E22.16,2X,
     &       7(E11.5,1X))')
     &       JNME,ZVATRA(7*NVADIM+JNME),ZVATRA(6*NVADIM+JNME),
     &       ZVATRA(5*NVADIM+JNME),ZVATRA(4*NVADIM+JNME),
     &       ZVATRA(3*NVADIM+JNME),ZVATRA(2*NVADIM+JNME),
     &       ZVATRA(1*NVADIM+JNME),ZVATRA(JNME)
          ELSEIF(JNME.LE.4*IPARA) THEN
            WRITE(UNIT=NULOUT,FMT='('' HUMI.  I = '',I6,'' RAT = '',
     &       E22.16,2X,
     &       7(E11.5,1X))')
     &       JNME,ZVATRA(7*NVADIM+JNME),ZVATRA(6*NVADIM+JNME),
     &       ZVATRA(5*NVADIM+JNME),ZVATRA(4*NVADIM+JNME),
     &       ZVATRA(3*NVADIM+JNME),ZVATRA(2*NVADIM+JNME),
     &       ZVATRA(1*NVADIM+JNME),ZVATRA(JNME)
          ELSE
            WRITE(UNIT=NULOUT,FMT='('' PRES.  I = '',I6,'' RAT = '',
     &       E22.16,2X,
     &       7(E11.5,1X))')
     &       JNME,ZVATRA(7*NVADIM+JNME),ZVATRA(6*NVADIM+JNME),
     &       ZVATRA(5*NVADIM+JNME),ZVATRA(4*NVADIM+JNME),
     &       ZVATRA(3*NVADIM+JNME),ZVATRA(2*NVADIM+JNME),
     &       ZVATRA(1*NVADIM+JNME),ZVATRA(JNME)
          ENDIF
        ENDDO

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE TESTLI
