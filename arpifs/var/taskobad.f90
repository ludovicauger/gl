      SUBROUTINE TASKOBAD(PFJO)
!****-------------------------------------------------------------------
!**** *TASKOBAD* - Task treating the first set of non correlated obs
!**** which is available and repeating the action until no set left.
!****
!***  Purpose : Control the execution of one task treating one set of
!***  -------   observations which are not correlated in the horizontal.
!***
!**   Interface : *CALL* * TASKOBAD(PFJO)*
!**   ---------   OR *CALL TSKSTART(.,TASKOB,CDOBJOB,ZFJO)
!**   ---------   DEPENDING ON MULTITASKING IMPLEMENTATION
!**         PFJO: table to store the cost function for this task (output).
!**         The common YOMOBSET is an implicit input of TASKOB

!     EXTERNALS. 
!     ----------  SURFACAD - JO FOR SURFACE OBS - ADJOINT
!                 UPPERAAD - JO FOR UPPER AIR OBS - ADJOINT
!                 SATEMAD  - JO FOR SATEM - ADJOINT
!                 TOVCLRAD - JO FOR TOVS RADIANCES - ADJOINT

!     Author: Mats Hamrud 
!     Date  : 97-02-21   (from TASKOB adjoint option)

!     MODIFICATIONS
!     -------------
!****-------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA
      USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP
      USE YOMMUL   , ONLY : MCSET
      USE YOMOBSET , ONLY : MTYPOB
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NSTMCD   ,NSTOVS   ,
     &            NGTHR2   ,NSSMI    ,NPAOB    ,NSCATT   ,NGTHR1   ,
     &            NGTHRB

      IMPLICIT LOGICAL (L)

!     PFJO is needed for the multi-tasking (one per task)
!     ZFJO is needed for reproducibility (zeroed once per set)
      REAL PFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)
      REAL ZFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA)

!        0.        Initialize job configuration
!                  ----------------------------


!*       1.       CALL THE AD HOC OBS ROUTINE, DEPENDING ON OBS TYPE
!                 --------------------------------------------------

!   GET NEXT OBSERVATION SET NUMBER (LOOP START)
!   COUNTING BACKWARDS IN ORDER TO DO TOVS FIRST
      DO 
        ICSET = INCINT(MCSET,-1)

        IF (ICSET.LE.0) EXIT

!*       1.1  OBSERVATION TYPE

        ITYPOB = MOD(MTYPOB(ICSET),100)

!*       1.2  ZERO ZFJO

        ZFJO(1,:,:,:,:) = 0.0
        ZFJO(2,:,:,:,:) = MIN(0.0,PFJO(2,:,:,:,:))

!*       1.3      CALL THE APPROPRIATE OBS OPERATOR

        IF (ITYPOB.EQ.NSYNOP .OR. ITYPOB.EQ.NDRIBU .OR.
     &      ITYPOB.EQ.NPAOB  .OR. ITYPOB.EQ.NSCATT     ) THEN
          CALL SURFACAD(ICSET,ZFJO)
        ELSEIF (ITYPOB.EQ.NAIREP .OR. ITYPOB.EQ.NSATOB .OR.
     &          ITYPOB.EQ.NTEMP  .OR. ITYPOB.EQ.NPILOT) THEN
          CALL UPPERAAD(ICSET,ZFJO)
        ELSEIF (ITYPOB.EQ.NSATEM) THEN
          ICDTYPE = MOD(MTYPOB(ICSET)/100,1000)
          IF (ICDTYPE.EQ.NSSMI .OR.
     &     ICDTYPE.EQ.NSTOVS .OR. ICDTYPE.EQ.NSTMCD ) THEN
            CALL SATEMAD(ICSET,ZFJO)
          ELSEIF (ICDTYPE.EQ.NGTHR1 .OR. 
     &       ICDTYPE.EQ.NGTHR2 .OR. ICDTYPE.EQ.NGTHRB) THEN
            CALL TOVCLRAD(ICSET,ZFJO)
          ENDIF
        ENDIF

!*       1.4      SUM UP TOTAL (DIAGNOSTIC) JO OF THIS OBSERVATION SET
!                 (JO is not computed by the adjoint routines)


!*       1.5      NEXT AVAILABLE SET

      ENDDO
!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE TASKOBAD
