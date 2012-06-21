      SUBROUTINE CNT1

!**** *CNT1*  - Controls integration job at level 1.

!     Purpose.
!     --------
!           Controls the integration job at level 1.

!**   Interface.
!     ----------
!        *CALL* *CNT1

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
!        SU1YOM  - initialize level 1 commons
!        SUOBSC1 - set up observations
!        CNT2    - control integration job at level 2
!        SCREEN  - observation screening
!        SACMAC1 - save CMA files and evaluate cost function 

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!      J.N.Thepaut: 87-10-15  comparison to observations during forecast.
!      H. Jarvinen: 95-09-15  observation screening.
!      H. Jarvinen: 95-10-02  compress CMA file for assimilation.
!      J.N.Thepaut: 95-12-18  disable setup of obs. in case of postpro.
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : LFPART2  ,LFPOS    ,LOBSC1   ,LSCREEN
      USE YOMVFP   , ONLY : LREFFP   ,LARCHFP

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------------

!*       1.    Initialize YOMCT1.
!              ------------------

      CALL SU1YOM
!      -----------------------------------------------------------------

!*       2.    set up observations (LOBSC1)
!              ----------------------------

      IF(LFPOS.AND.LARCHFP) THEN
        IF(LOBSC1.AND..NOT.LFPART2) THEN
          IF( LREFFP) THEN
            CALL SUOBSC1
          ENDIF
          LREFFP=.TRUE.
        ENDIF
      ELSE
        IF(LOBSC1) THEN
          CALL SUOBSC1
        ENDIF
      ENDIF

!      -----------------------------------------------------------------

!*       3.    Call level 2 control routine.
!              -----------------------------

      CALL CNT2

!      -----------------------------------------------------------------

!*       4.    Observation screening (LSCREEN)
!              -------------------------------

      IF(LSCREEN) THEN
        CALL GSTATS(45,0)
        CALL SCREEN
        CALL GSTATS(45,1)
      ENDIF

!      -----------------------------------------------------------------

!*       5.    save CMA files and evaluate cost function (LOBSC1)
!              --------------------------------------------------

      IF(LSCREEN.OR.LOBSC1) CALL GSTATS(46,0)
      IF(LFPOS.AND.LARCHFP) THEN
        IF(LOBSC1.AND.LREFFP.AND..NOT.LFPART2) THEN
          CALL SACMAC1
          LREFFP=.FALSE.
        ENDIF
      ELSE
        IF(LOBSC1) THEN
          CALL SACMAC1
        ENDIF
      ENDIF

!      -----------------------------------------------------------------

!*       6.    Compress the CMA file and write it out (LSCREEN)
!              ------------------------------------------------

      IF(LSCREEN) THEN
        CALL COMPRES
      ENDIF
      IF(LSCREEN.OR.LOBSC1) CALL GSTATS(46,1)

!      -----------------------------------------------------------------

      RETURN
      END SUBROUTINE CNT1
