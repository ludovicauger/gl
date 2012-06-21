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
     &            LOBSSTAT ,LOBSPLOT ,LVMATCHUP,LECMAFINT
      USE YOMCIOD  , ONLY : COUT
      USE YOMIOD   , ONLY : NOUT     ,lnewcmaio, lnewbufrio

      USE YOMMPP   , ONLY : MYPROC   ,NPROC    ,COMMUNICATOR,NPROCA   ,
     &            NPROCB   ,L_SUIOD_CALLED, nonparallel

      implicit logical(l)
      logical LL_open_logfile, LL_use_lib_option
      logical LL_parallel_proc, LL_close_logfile
      character*80 filename(1)
      character*8 clrun
      double precision zdummy

#include "namrun.h"
#include "timerdefs.h"

!*
!-----------------------------------------------------------------------

!        1.             INITIALISATION
!                       --------------

!--   Determine if NONPARALLEL (=1) execution and initialize LMPP
!     The default is NONPARALLEL == 0 i.e. assume *PARALLEL* execution 

      call util_igetenv('NONPARALLEL',0,nonparallel)

!--   Initialize LMPP
!     (Must not conflict with the value LMPP to be read from the NAMELIST)
      LMPP = (nonparallel == 0)

      if (LMPP) then
         LMATCHUP = .TRUE.
         LVMATCHUP = .FALSE.
         LECMAFINT = .FALSE.
         LADJMER  = .TRUE.
         LFWRICMA = .FALSE.
         LFREACMA = .FALSE.
         LCMASORT = .TRUE.
      else
!--   The following are NOT even applicable to non-PARAL runs!
         LMATCHUP = .FALSE.
         LVMATCHUP = .FALSE.
         LECMAFINT = .FALSE.
         LADJMER  = .FALSE.
         LFWRICMA = .FALSE. 
         LFREACMA = .FALSE.
         LCMASORT = .FALSE.
      endif

!*          1.0.1       Input/Output parameters

      CALL SUINOUT

      if (LMPP) then

!*          1.0.1       Prepare for parallel processing

!--   Reset some global variables in "yommpp.h"
         L_suiod_called    = .FALSE. ! SUIOD() is not yet called
         nonparallel       = 0

!--   Input parameters
         LL_open_logfile   = .TRUE.
         LL_use_lib_option = .TRUE.
         LL_parallel_proc  = .TRUE.

!--   Set some values for NPROCA & NPROCB.
!     setup_obsort() will resolve us the proper values 
!     from corresponding UNIX-environment variables

         NPROCA = 1
         NPROCB = 1
         myproc = 0
         nproc  = 0

         CALL setup_obsort(
     &        LL_open_logfile, LL_use_lib_option, LL_parallel_proc,
     &        NOUT, COUT,
     &        nprocA, nprocB,
     &        myproc, nproc, communicator,
     &        iret)

         if (iret .ne. 0) then
            WRITE(0,'(''0Problems to initialize the'',
     &           '' OBSORT-environment'')')
            call endrun
         endif
      else
         L_suiod_called  = .FALSE.
         nonparallel = 1
         myproc      = 1
         nproc       = 1
      endif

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

!--   NAMELIST inconsistent with the prior definitions
      if (.not. LMPP .and. nproc .gt. 1) then
        WRITE(NOUT,*) '*** ERROR IN CNTOBSPR ***'
        WRITE(NOUT,*) 'LMPP-flag was set to FALSE and yet no. of '//
     &   'processors > 1'
        call endrun
      endif

      if (.not. LMPP .and. nonparallel .eq. 0) then
        WRITE(NOUT,*) '*** ERROR IN CNTOBSPR ***'
        WRITE(NOUT,*) 'LMPP-flag was set to FALSE, but variable '//
     &   'NONPARALLEL has value 0 indicating parallel execution'
        call endrun
      endif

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

        IF (LMPP) CALL PREPROC_MPP_MAKECMA
        t1 = iusrcl()

        WRITE(NOUT,'(''0SUBROUTINE CNTOBSPR;'',
     &   '' REQUEST SENT TO MAKECMA'')')
        CALL MAKECMA 

        t2 = iusrcl()
        WRITE(NOUT,9200)'MAKECMA', timediff(t1,t2), nproc
        IF (LMPP) CALL POSTPROC_MPP_MAKECMA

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

          IF (LMPP) CALL PREPROC_MPP_BUFDBACK
          t1 = iusrcl()

          WRITE(NOUT,'(''0SUBROUTINE CNTOBSPR;'',
     &     '' REQUEST SENT TO BUFDBACK'')')
          CALL BUFDBACK

          t2 = iusrcl()
          WRITE(NOUT,9200)'BUFDBACK', timediff(t1,t2), nproc
          IF (LMPP) CALL POSTPROC_MPP_BUFDBACK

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

      if (lnewcmaio) CALL cma_wrapup(iret)


!*       5.1 Stop parallel processing

      if (LMPP) then
         LL_close_logfile  = .TRUE.
         LL_use_lib_option = .TRUE.
         LL_parallel_proc  = .TRUE.

         CALL finish_obsort(
     &        NOUT,
     &        LL_close_logfile, LL_use_lib_option, LL_parallel_proc,
     &        iret)

         if (iret .ne. 0) then
            WRITE(0,'(''0Problems to close down the'',
     &           '' OBSORT-environment'')')
            call endrun
         endif
      endif

      RETURN
      END SUBROUTINE CNTOBSPR
