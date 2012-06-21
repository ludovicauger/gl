      SUBROUTINE CNTOBSPR

!**** SUBROUTINE CNTOBSPR - OBSERVATION PRE-PROCESSING CONTROL

!        D. VASILJEVIC   ECMWF     30/9/94

!     PURPOSE
!     -------

!        RUN OBSERVATION PRE-PROCESSING

!**   METHOD
!     ------

!     EXTERNALS
!     ---------

!        SUINOUT - SETUP INPUT/OUTPUT UNITS
!        SUIOD   - IO UNITS/NAMES
!        ININAM  - INITIALISE NAMELIST FILE
!        READNL  - READ NAMELIST
!        MAKECMA - CREATE CMA
!        TOOLS   - TOOLS
!        BUFDBACK- BUFR FEEDBACK
!        CMFDBACK- CMA FEEDBACK
!        FINNAM  - FINISH NAMELIST PROCESSING

!-----------------------------------------------------------------------

      USE COMRUN   , ONLY : LMPP     ,LCOLLECT ,LSPREAD  ,LMATCHUP ,
     &            LADJMER  ,LCMASORT ,LFREACMA ,LFWRICMA ,LMKCMA   ,
     &            LCMAMERG ,LFEEDBAC ,LBFDBACK ,LCFDBACK ,LTOOLS   ,
     &            LOBSSTAT ,LOBSPLOT
      USE YOMCIOD  , ONLY : COUT
      USE YOMIOD   , ONLY : NOUT     ,NSTDERR
#ifdef PARAL
      USE YOMMPP   , ONLY : MYPROC   ,NPROC    ,COMMUNICATOR,NPROCA   ,
     &            NPROCB   ,MYPROC   ,NPROC    ,COMMUNICATOR,NPROCA   ,
     &            NPROCB   ,L_SUIOD_CALLED,L_SUIOD_CALLED
#endif

#include "implic.h"
#include "namrun.h"
#ifdef PARAL
      logical LL_open_logfile, LL_use_lib_option
      logical LL_parallel_proc, LL_close_logfile
      character*80 filename(1)
#include "timerdefs.h"
#endif
!*
!-----------------------------------------------------------------------

!        1.             INITIALISATION
!                       --------------

!--   Most of the following (except LMPP) should actually go some
!     elsewhere ...
#ifdef PARAL
      LMPP     = .TRUE.
      LMATCHUP = .TRUE.
      LADJMER  = .TRUE.
      LFWRICMA = .TRUE.  ! Should be set to .FALSE. when system is stable
      LFREACMA = .FALSE.
      LCMASORT = .TRUE.
#else
      LMPP     = .FALSE.
!--   The following are NOT even applicable for non-PARAL runs!
      LMATCHUP = .FALSE.
      LADJMER  = .FALSE.
      LFWRICMA = .FALSE. 
      LFREACMA = .FALSE.
      LCMASORT = .FALSE.
#endif


!*          1.0.1       Input/Output parameters

      CALL SUINOUT
#ifdef PARAL

!*          1.0.1       Prepare for parallel processing

!--   Reset some global variables in "yommpp.h"
      L_suiod_called    = .FALSE. ! SUIOD() is not yet called

!--   Input parameters
      LL_open_logfile   = .TRUE.
      LL_use_lib_option = .TRUE.
      LL_parallel_proc  = .TRUE.

!--   Set some values for NPROCA & NPROCB.
!     setup_obsort() will resolve us the proper values 
!     from corresponding UNIX-environment variables

      NPROCA = 1
      NPROCB = 1

      CALL setup_obsort(
     &     LL_open_logfile, LL_use_lib_option, LL_parallel_proc,
     &     NOUT, COUT,
     &     nprocA, nprocB,
     &     myproc, nproc, communicator,
     &     iret)

      if (iret .ne. 0) then
        WRITE(NOUT,'(''0Problems to initialize the'',
     &   '' OBSORT-environment'')')
        call endrun
      endif
#endif

!*          1.0         RUN NAME/SWITCHES

      CLRUN    = 'NOT DEF.'
      LMKCMA   = .FALSE.
      LFEEDBAC = .FALSE.
      LBFDBACK = .FALSE.
      LCFDBACK = .FALSE.
      LTOOLS   = .FALSE.
      LOBSSTAT = .FALSE.
      LOBSPLOT = .FALSE.
      LCMAMERG = .FALSE.

!*          1.1         GET IO UNITS/NAMES

      CALL SUIOD (CLRUN)

!*          1.2         PRINT TITLE


      WRITE(NOUT,'(''1'')')
      WRITE(NOUT,'('' '',40X,''ECMWF DATA ASSIMILATION'')')
      WRITE(NOUT,'('' '',40X,''-----------------------'')')
      WRITE(NOUT,'('' '',39X,''OBSERVATION PRE-PROCESSOR'')')
      WRITE(NOUT,'('' '',39X,''-------------------------'')')

!*
!-----------------------------------------------------------------------

!        2.             GET RUN DEFINITION
!                       ------------------


!*          2.0         INITIALISE NAMELIST FILE

      CALL ININAM(CLRUN)

!*          2.1         READ IN RUN NAMELIST

      CALL READNL('NAMRUN')
#ifdef PARAL
      if (.not. LMPP .and. nproc .gt. 1) then
        WRITE(NOUT,*) '*** ERROR IN CNTOBSPR ***'
        WRITE(NOUT,*) 'LMPP-flag was set to FALSE and yet no. of '//
     &   'processors > 1'
        call endrun
      endif
#endif
!*
!-----------------------------------------------------------------------

!        3.             BRANCH OFF
!                       ----------


!*          3.1         MAKE CMA

      IF(LMKCMA)                     THEN
        CLRUN = 'MAKE CMA'
        CALL SUIOD(CLRUN)
        LLRNAML = .TRUE.
        CALL SUNUMC(NOUT,LLRNAML)
        CALL SETCOM(CLRUN)
        CALL DEFRUN(CLRUN)
#ifdef PARAL
        IF (LMPP) CALL PREPROC_MPP_MAKECMA
        t1 = iusrcl()
#endif
        WRITE(NOUT,'(''0SUBROUTINE CNTOBSPR;'',
     &   '' REQUEST SENT TO MAKECMA'')')
        CALL MAKECMA 
#ifdef PARAL
        t2 = iusrcl()
        WRITE(NOUT,9200)'MAKECMA', timediff(t1,t2), nproc
        if (myproc .eq. 1) then
          WRITE(NSTDERR,9200)'MAKECMA', timediff(t1,t2), nproc
        endif
        IF (LMPP) CALL POSTPROC_MPP_MAKECMA
#endif

!*          3.2         TOOLS

      ELSEIF(LTOOLS)                THEN
        CLRUN = 'TOOLS'
        CALL SUIOD(CLRUN)
        LLRNAML = .TRUE.
        CALL SUNUMC(NOUT,LLRNAML)
        CALL SETCOM(CLRUN)
        CALL DEFRUN(CLRUN)
        WRITE(NOUT,'(''0SUBROUTINE CNTOBSPR;'',
     &   '' REQUEST SENT TO TOOLS'')')
        CALL TOOLS

!*          3.3         FEEDBACK

      ELSEIF(LFEEDBAC)              THEN

!*          3.3.1       BUFR FEEDBACK

        IF(LBFDBACK)              THEN
          CLRUN = 'BUFDBACK'
          CALL SUIOD(CLRUN)
          LLRNAML = .TRUE.
          CALL SUNUMC(NOUT,LLRNAML)
          CALL SETCOM(CLRUN)
          CALL DEFRUN(CLRUN)
#ifdef PARAL
          IF (LMPP) CALL PREPROC_MPP_BUFDBACK
          t1 = iusrcl()
#endif
          WRITE(NOUT,'(''0SUBROUTINE CNTOBSPR;'',
     &     '' REQUEST SENT TO BUFDBACK'')')
          CALL BUFDBACK
#ifdef PARAL
          t2 = iusrcl()
          WRITE(NOUT,9200)'BUFDBACK', timediff(t1,t2), nproc
          if (myproc .eq. 1) then
            WRITE(NSTDERR,9200)'BUFDBACK', timediff(t1,t2), nproc
          endif
          IF (LMPP) CALL POSTPROC_MPP_BUFDBACK
#endif

!*          3.3.2       CMA FEEDBACK

        ELSEIF(LCFDBACK)              THEN
          CLRUN = 'CMFDBACK'
          CALL SUIOD(CLRUN)
          LLRNAML = .TRUE.
          CALL SUNUMC(NOUT,LLRNAML)
          CALL SETCOM(CLRUN)
          CALL DEFRUN(CLRUN)
          WRITE(NOUT,'(''0SUBROUTINE CNTOBSPR;'',
     &     '' REQUEST SENT TO CMFDBACK'')')
          CALL CMFDBACK
        ENDIF

!*          3.4         OBS. STAT. RUN

      ELSEIF(LOBSSTAT)              THEN
        CLRUN = 'OBS STAT'
        CALL SUIOD(CLRUN)
        LLRNAML = .TRUE.
        CALL SUNUMC(NOUT,LLRNAML)
        CALL SETCOM(CLRUN)
        CALL DEFRUN(CLRUN)
        WRITE(NOUT,'(''0SUBROUTINE CNTOBSPR; REQUEST: '',A,
     &   '' NOT CATERED FOR YET'')') CLRUN
        CALL ENDRUN

!*          3.5         OBS. PLOT RUN

      ELSEIF(LOBSPLOT)              THEN
        CLRUN = 'OBS PLOT'
        CALL SUIOD(CLRUN)
        LLRNAML = .TRUE.
        CALL SUNUMC(NOUT,LLRNAML)
        CALL SETCOM(CLRUN)
        CALL DEFRUN(CLRUN)
        WRITE(NOUT,'(''0SUBROUTINE CNTOBSPR; REQUEST: '',A,
     &   '' NOT CATERED FOR YET'')') CLRUN
        CALL ENDRUN

!*          3.6         CMA MERGE

      ELSEIF(LCMAMERG)              THEN
        CLRUN = 'CMA MERG'
        CALL SUIOD(CLRUN)
        LLRNAML = .TRUE.
        CALL SUNUMC(NOUT,LLRNAML)
        CALL SETCOM(CLRUN)
        CALL DEFRUN(CLRUN)
        WRITE(NOUT,'(''0SUBROUTINE CNTOBSPR; REQUEST: '',A,
     &   '' NOT CATERED FOR YET'')') CLRUN
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.             FINISH WITH NAMELIST


      CALL FINNAM(CLRUN)
!*
!-----------------------------------------------------------------------

!        5.             END



!*       5.1 Stop parallel processing

#ifdef PARAL
      LL_close_logfile  = .TRUE.
      LL_use_lib_option = .TRUE.
      LL_parallel_proc  = .TRUE.

      CALL finish_obsort(
     &     NOUT,
     &     LL_close_logfile, LL_use_lib_option, LL_parallel_proc,
     &     iret)

      if (iret .ne. 0) then
        WRITE(NOUT,'(''0Problems to close down the'',
     &   '' OBSORT-environment'')')
        call endrun
      endif
#endif
      RETURN
      END SUBROUTINE CNTOBSPR
