      SUBROUTINE CNT3

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LFPART2  ,NCONF    ,NSTOP    ,LNF      ,
     &            LFPOS    ,LGUESS   ,LOBSC1   ,LOBSREF  ,LELAM
      USE YOMSENS  , ONLY : NGNMI    ,LOROCTV
      USE YOMNMIA  , ONLY : NVMOD    ,NVMODPP  ,LNMIRQ   ,LSTDNMI  ,
     &            LNPROJ   ,LIFILT
      USE YOMJG    , ONLY : LJGBAL   ,LJGFLT   ,LSTABAL
      USE YOMINI   , ONLY : NEINI
      USE YOMFPC   , ONLY : LFPBACK
      USE YOMTIM   , ONLY : RSTART   ,RVSTART  ,RTIMEF
      USE YOMDYN   , ONLY : SIPR     ,SITR
      USE YOMVAR   , ONLY : LTEST
      USE YOMVFP   , ONLY : LREFFP   ,LARCHFP
      USE YOMMP    , ONLY : NUMVMO

#ifdef DOC

!**** *CNT3*  - Controls integration job at level 3

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *CNT3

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
!      Calls SU3YOM, SUALSPA, RERESF, CSTA, UPSPEC, SUORCTV, ARCHFP,
!            CNMI, CMAC, FLTMODE, FLTRG, EDFI, CNT4, SPNORM, MATCLOSE.
!      Called by CNT2, TESTLI, ...

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified : 90-01-22 Bill Heckley - option to filter initial state
!        Modified : 91-09-25 p.c and JN.T - remove useless logic
!        Modified : 92-10-19 Bill Heckley - reduce gravity mode amplitude
!                                           to aid 3/4DVAR conditioning
!        Modified : 92-12-24 G. Radnoti   - option for digital filter init.
!        Modified : 92-12-25 J-N Thepaut  - update spectral array (conf 131)
!        Modified : 93-04-13 L. Labbe     - Init. grid point orography as
!                                           control variable
!        Modified : 94-03-03 R. El Khatib - Full-POS inplementation
!        Modified : 94-03_09  "   "       - Use of NMI after the run (821)
!        Modified : 94-07-05 J-N Thepaut  - dummy call to cnt4 (conf 131)
!        Modified : 94-07-26 D. Giard     - call to MATCLOSE after filtering
!        Modified : 95-09-04 R. El Khatib - FullPOS internal part 2 out of CNT4
!        Modified : 95-10-30 M.Hamrud     - Changed CLCONF
!        Modified : 95-09-25 J-N Thepaut  - write spec traj with FullPos
!        Modified : 97-11-06 P. Le Moigne - Phasing with CY19 of Arpege/Ifs
!        Modified : 97-10-02 D. Dent      - replace SECOND with USER_CLOCK 
!        Modified : 98-04-20 M. Siroka    - new JB => do not call EFLTRG
!        Modified : 98-06-09 C. Fischer   - Read coupling data in E601
!        Modified : 98-12-02 C. Fischer   - Read coupling data in E401 and E501
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

      CHARACTER*9 CLCONF
!      -----------------------------------------------------------

!*       1.    Initialize LEVEL 3 COMMONS.
!              ---------------------------

      WRITE(UNIT=NULOUT,FMT='('' START CNT3'')')
      CALL SU3YOM
!      -----------------------------------------------------------

!*       2.    RESTART.
!              --------

      IF(NCONF.EQ.1) THEN
!  ** OPDIS IS CALLED HERE ONLY TO AVOID MEMORY FRAGMENTAION **       
        CLCONF='000000000'
        CALL USER_CLOCK(PELAPSED_TIME=ZWT,PVECTOR_CP=ZVT,PTOTAL_CP=ZCT)
        ZCT=ZCT-RSTART
        ZVT=ZVT-RVSTART
        ZWT=ZWT-RTIMEF
        CALL OPDIS(CLCONF,'CNT3    ',ZCT,ZVT,ZWT,RSTART,RVSTART,RTIMEF)
        CALL SUALSPA
      ENDIF

      IF (.NOT.LELAM) THEN

        IF (NCONF.EQ.1.AND..NOT.LFPART2) THEN
          CALL RERESF
        ELSE
          LNF=.TRUE.
        ENDIF
!      -----------------------------------------------------------

!*       3.    START.
!              ------

        IF(LNF) THEN
          CALL CSTA
        ENDIF


!*       3.1  INITIALIZE CLIMATOLOGY FOR HORIZONTAL POST-PROCESSING
!             -----------------------------------------------------

        IF(LFPOS)THEN
          CALL SU3FPOS
        ENDIF

!*       3.2   Update spectral array.
!              ----------------------

        IF (.NOT.LFPART2) THEN
  
          IF(LOBSC1) THEN
            CALL UPSPEC
            IF(LFPOS.AND.LARCHFP .AND. .NOT.LREFFP) THEN
              RETURN
            ENDIF
          ENDIF

!*       3.3  INITIALIZE OROGRAPHY AS CONTROL VARIABLE
!             -----------------------------------------

          IF(LOROCTV)THEN
            CALL SUORCTV
          ENDIF

        ENDIF

!      -----------------------------------------------------------

!*       4.    FILTERING
!              ---------

        IF (.NOT.LFPART2) THEN

!*       4.1   Jc COMPUTATION.
!              ---------------
!        ALL COMPUTATION IN CNT3AD

!*       4.2   NORMAL MODE INITIALIZATION.
!              ---------------------------

          IF(LNF.AND.NGNMI.NE.1) THEN
            CALL SPNORM(0)
            IF (LNMIRQ) THEN
              IF (LSTDNMI) THEN
                CALL CNMI
              ELSE
                LIFILT=.FALSE.
                CALL CMAC
              ENDIF
            ELSEIF (LNPROJ) THEN
              CALL FLTMODE(NVMOD,NVMODPP,NUMVMO)
            ENDIF
          ENDIF

!*       4.3   HOUGH FILTERING OF INCREMENTS
!              -----------------------------

          IF ( (NCONF.EQ.101.OR.NCONF.EQ.131.OR.NCONF.EQ.151)
     &     .AND.LGUESS.AND.LJGBAL.AND.LJGFLT.AND.LOBSREF.AND.
     &     .NOT.LSTABAL) THEN
            WRITE(NULOUT,*) ' HOUGH FILTER OF INCREMENTS'
            WRITE(NULOUT,*) ' X before filtering'
            CALL SPNORM(0)
            CALL FLTRG
            WRITE(NULOUT,*) ' X after filtering'
            CALL SPNORM(0)
          ENDIF

!*       4.4   Jg COMPUTATION.
!              ---------------
!        ALL COMPUTATION IN CNT3AD

!      -----------------------------------------------------------

!*       4.5   DIGITAL FILTER INITIALIZATION
!              -----------------------------

          IF (LNF.AND.(NEINI.EQ.2.OR.NEINI.EQ.4)) CALL EDFI
!      -----------------------------------------------------------

!*       4.6   CLOSING MATRIX FILES (if needed)
!              --------------------------------

          CALL MATCLOSE(1)

        ENDIF

              ELSE

!*       4.7   LAM INITIALIZATION
!              ------------------


!******** temporarly moved into elsac  **********
!         IF (LFPOS) THEN
!            CALL SU3FPOS
!         ENDIF
!***********************************************

        IF (NCONF/100.EQ.0.OR.NCONF/100.EQ.2.OR.NCONF.EQ.801.OR.
     &      NCONF.EQ.501.OR.NCONF.EQ.401.OR.
     &      NCONF.EQ.601) THEN
          IF(LTEST.AND.NCONF.EQ.801) CALL SWAP37
          CALL ELSAC
          IF(LTEST.AND.NCONF.EQ.801) CALL SWAP73
        ENDIF

!              filtering in case of LAM conf. 131

        IF ( (NCONF.EQ.131)
     &   .AND.LGUESS.AND.LJGBAL.AND.LJGFLT.AND.LOBSREF.AND.
     &   .NOT.LSTABAL) THEN
          WRITE(NULOUT,*) ' FILTER OF INCREMENTS - LAM'
          WRITE(NULOUT,*) ' X before filtering'
          CALL ESPNORMSM(0)
!      filtering is not checked yet !!!!!!!
          WRITE(NULOUT,*) ' filtering not implemented yet!!!!'
          CALL EFLTRG
          WRITE(NULOUT,*) ' X after filtering'
          CALL ESPNORMSM(0)
        ENDIF
      ENDIF

!      -----------------------------------------------------------

!*       5.    INTEGRATION.
!              ------------

      IF (.NOT.LFPART2) THEN

! Deallocate arrays only used in normal mode initialization

        IF (NCONF/100.EQ.0.AND.NGNMI.NE.1) THEN
          CALL DEALNMI
        ENDIF 

! Recompute semi-implicit and vertical normal modes with standard values

        IF (NCONF/100.EQ.1.AND.NSTOP.GT.0) THEN
          SITR=300.
          SIPR=80000.
          CALL SUSINMI(NULOUT)
        ENDIF
        CALL CNT4

! Recompute semi-implicit and vertical normal modes with Var values

        IF (NCONF/100.EQ.1.AND.NSTOP.GT.0) THEN
          SITR=270.
          SIPR=100000.
          CALL SUSINMI(NULOUT)
        ENDIF
      ELSE
        CALL SU4FPOS(.TRUE.,.FALSE.,.FALSE.,0)
        CLCONF(1:1)='0'
        CALL CPREP4(CLCONF,LFPBACK,LLOVER)
      ENDIF
!      ---------------------------------------------------------

!*       6.    NORMAL MODE POST-INITIALIZATION (case 8xx job)
!              ----------------------------------------------

      IF (.NOT.LFPART2) THEN
        IF(NGNMI.EQ.1)THEN
          IF (LNMIRQ) THEN
            CALL CNMI
          ENDIF
        ENDIF
      ENDIF

      WRITE(UNIT=NULOUT,FMT='('' END CNT3'')')

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CNT3
