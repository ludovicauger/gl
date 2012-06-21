      SUBROUTINE CNT3AD

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,LGUESS   ,LCVROSS  ,LSIMOB
      USE YOMNMIA  , ONLY : NVMOD    ,NVMODPP  ,LNMIRQ   ,LINITER  ,
     &            LNPROJ   ,LRPROJ   ,LGPROJ
      USE YOMVAR   , ONLY : LJC
      USE YOMSENS  , ONLY : NGNMI    ,LOROCTV
      USE YOMJG    , ONLY : LBEQLTL  ,LSTABAL
      USE YOMMP    , ONLY : NUMVMO

#ifdef DOC

!**** *CNT3AD*  - LEVEL 3 CONTROL ROUTINE OF THE ADJOINT MODEL

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *CNT3AD

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!      Called by SU3YOM, CDSTA, CNT4AD, COSJG, SPNORM, FLTRGAD,
!                CNMIAD, FLTMODE, COSJC.
!      Called by TESADJ, ...

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 91-09-25 p.c and J.N.T - remove useless logic and prepare
!                                            filter initial state adjoint
!                                          - Jg and Jc are now called at this
!                                            level.
!        Modified : 91-10-10 W Heckley     - option to restict contributions
!                                            to gradient to ROSSBY modes only
!        Modified : 92-10-19 Bill Heckley - reduce gravity mode amplitude
!                                           to aid 3/4DVAR conditioning
!        Modified : 95-01-20 Mike Fisher  - don't call COSJG if LBEQLTL
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS.
!              ---------------------------

      WRITE(UNIT=NULOUT,FMT='('' START CNT3AD'')')
      CALL SU3YOM
!      -----------------------------------------------------------

!*       2.    START ADJOINT INTEGRATION.
!              --------------------------

      CALL CDSTA
!      -----------------------------------------------------------

!*       5.    ADJOINT INTEGRATION.
!              --------------------

      CALL CNT4AD

!      -----------------------------------------------------------

!*       4.    FILTERING
!              ---------


!*       4.4   Jg COMPUTATION.
!              ---------------

      IF (.NOT.LBEQLTL .AND. .NOT. LSTABAL) THEN
        IF((NCONF.EQ.101.OR.NCONF.EQ.131.OR.NCONF.EQ.151)
     &   .AND..NOT.LSIMOB) THEN
          IF (LGUESS) THEN
            CALL COSJG
          ENDIF
        ELSEIF(NCONF/100.EQ.8.AND.LOROCTV)THEN
          IF (LGUESS) THEN
            CALL COSJGOR
          ENDIF
        ENDIF
      ENDIF


!*       4.3   Jc COMPUTATION.
!              ---------------

      IF (NCONF.EQ.101.OR.NCONF.EQ.131.OR.NCONF.EQ.151) THEN
        IF (LJC .AND. .NOT.LCVROSS) THEN
          CALL COSJC
        ENDIF
      ENDIF


!*       4.2   HOUGH FILTERING OF INCREMENTS
!              -----------------------------

!        moved up to SIM4D.

!*       4.1   NORMAL MODE INITIALIZATION ADJOINT.
!              -----------------------------------

      IF(LNMIRQ.AND.NGNMI.EQ.0) THEN
        IF (.NOT.LCVROSS) THEN
          CALL CNMIAD
        ELSE
!           SAVE SETTINGS
          LLNITER = LINITER
          LLNPROJ = LNPROJ
          LLRPROJ = LRPROJ
          LLGPROJ = LGPROJ

!           SET SWITCHES FOR PROJECTION ON TO GRAVITY MODES ONLY
          LINITER =.FALSE.
          LNPROJ  =.TRUE.
          LRPROJ  =.TRUE.
          LGPROJ  =.FALSE.

!           PROJECT
          CALL FLTMODE(NVMOD,NVMODPP,NUMVMO)

!           RESET SWITCHES
          LINITER = LLNITER
          LNPROJ  = LLNPROJ
          LRPROJ  = LLRPROJ
          LGPROJ  = LLGPROJ
        ENDIF
      ENDIF

!      -----------------------------------------------------------

      WRITE(UNIT=NULOUT,FMT='('' END CNT3AD'')')
      RETURN
      END SUBROUTINE CNT3AD
