      SUBROUTINE PREAMB(CDRUN)

!**** SUBROUTINE PREAMB - PRINT THE PREAMBLE

!        D. VASILJEVIC   ECMWF     28/9/94

!     PURPOSE
!     -------

!        PRINT THE PREAMBLE TO THE DATA ASSIMILATION
!     PRE-PROCESSING

!**   INTERFACE
!     ---------

!        CALL PREAMB(CDRUN)
!     WHERE:
!           CDRUN  = RUN NAME

!        PREAMB IS CALLED FROM

!     METHOD
!     ------

!        THE DATE AND TIME OF EXECUTION ARE PRINTED. THE USER MAY SUPPLY
!     ANY NUMBER OF RUN COMMENT CARDS, TERMINATED BY A CARD WITH 'END'
!     IN COLUMNS 1-3, AND THESE ARE READ AND LISTED. THE ANALYSIS DATE,
!     TIME AND RESOLUTION ARE PRINTED, FOLLOWED BY THE OTHER RUN
!     CONTROL PARAMETERS.

!     EXTERNALS
!     ---------


!-----------------------------------------------------------------------



      USE COMBUFR  , ONLY : LIBUFMER ,LOBUFMER
      USE YOMCMA   , ONLY : LICMAMER ,LOCMAMER
      USE YOMOCMA  , ONLY : LIOCMMER ,LOOCMMER
      USE YOMSIM   , ONLY : LISIMMER
      USE COMRUN   , ONLY : LMPP     ,NPPROCV1 ,NPPROCV2
      USE YOMIOD   , ONLY : LBUFERIO ,LIEEEIN  ,LIEEEOUT ,NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDRUN

!-----------------------------------------------------------------------

      CHARACTER*80
     & CLINE

      integer itime(8), izdate, iztime
!*
!-----------------------------------------------------------------------

!        1.       PRINT RUN DESCRIPTION
!                 ---------------------


!*          1.1   EXECUTION DATE AND TIME

      WRITE(NOUT,'(''0PRE-PROCESSOR VERSION NO.: '',A4,A4)')
     &                 NPPROCV1,NPPROCV2

!--   Thanks to a hint provided by Jean-Francois Estrade (Wed, 24 Sep 97 16:24)
      CALL DATE_AND_TIME (values=ITIME)
      iztime=ITIME(5)*10000+ITIME(6)*100+ITIME(7)
      izdate=ITIME(1)*10000+ITIME(2)*100+ITIME(3)

!     CALL CLOCK(ZTIME)
!     CALL DATE (ZDATE)
!     WRITE(CLDATE,'(A8)') ZDATE
!     WRITE(NOUT,'(''0EXECUTION COMMENCED AT '',A8,'' ON '',A)')
!    &                     ZTIME,CLDATE(4:6)//CLDATE(1:3)//CLDATE(7:8)

      WRITE(NOUT,'(''0EXECUTION COMMENCED AT '',I8,'' ON '',
     &     i2.2,''/'',i2.2,''/'',i4.4)')
     &     iztime, 
     $     ITIME(3), ITIME(2), ITIME(1)

      IF(LMPP)         THEN
        WRITE(NOUT,'(''0MPP VERSION TO BE RUN'')')
      ELSE
        WRITE(NOUT,'(''0SINGLE TASK (NON-MPP) VERSION TO BE RUN'')')
      ENDIF

      IF(LBUFERIO)     THEN
        WRITE(NOUT,'(''0BUFFER IN/OUT ARE GOING TO BE USED'')')
      ELSE
        WRITE(NOUT,'(''0PB I/O ROUTINES ARE GOING TO BE USED'')')
      ENDIF

      IF(LIEEEIN )     THEN
        WRITE(NOUT,'(''0INPUT STRUCTURE IS IEEE'')')
      ELSE
        WRITE(NOUT,'(''0INPUT STRUCTURE IS NOT IEEE'')')
      ENDIF

      IF(LIEEEOUT)     THEN
        WRITE(NOUT,'(''0OUTPUT STRUCTURE IS IEEE'')')
      ELSE
        WRITE(NOUT,'(''0OUTPUT STRUCTURE IS NOT IEEE'')')
      ENDIF

      IF(LICMAMER)     THEN
        WRITE(NOUT,'(''0INPUT CMA OBS. MEMORY RESIDENT'')')
      ELSE
        WRITE(NOUT,'(''0INPUT CMA OBS. FILE RESIDENT'')')
      ENDIF

      IF(LIOCMMER)     THEN
        WRITE(NOUT,'(''0INPUT OLD CMA OBS. MEMORY RESIDENT'')')
      ELSE
        WRITE(NOUT,'(''0INPUT OLD CMA OBS. FILE RESIDENT'')')
      ENDIF

      IF(LIBUFMER)     THEN
        WRITE(NOUT,'(''0INPUT BUFR OBS. MEMORY RESIDENT'')')
      ELSE
        WRITE(NOUT,'(''0INPUT BUFR OBS. FILE RESIDENT'')')
      ENDIF

      IF(LISIMMER)     THEN
        WRITE(NOUT,'(''0INPUT SIM. OBS. MEMORY RESIDENT'')')
      ELSE
        WRITE(NOUT,'(''0INPUT SIM. OBS. FILE RESIDENT'')')
      ENDIF

      IF(LOCMAMER)     THEN
        WRITE(NOUT,'(''0OUTPUT CMA OBS. MEMORY RESIDENT'')')
      ELSE
        WRITE(NOUT,'(''0OUTPUT CMA OBS. FILE RESIDENT'')')
      ENDIF

      IF(LOOCMMER)     THEN
        WRITE(NOUT,'(''0OUTPUT OLD CMA OBS. MEMORY RESIDENT'')')
      ELSE
        WRITE(NOUT,'(''0OUTPUT OLD CMA OBS. FILE RESIDENT'')')
      ENDIF

      IF(LOBUFMER)     THEN
        WRITE(NOUT,'(''0OUTPUT BUFR OBS. MEMORY RESIDENT'')')
      ELSE
        WRITE(NOUT,'(''0OUTPUT BUFR OBS. FILE RESIDENT'')')
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.       MAKE CMA
!                 --------

      IF(CDRUN.EQ.'MAKE CMA')                 THEN

!*          2.1   PREAMB FOR MAKE CMA

        CALL PRAMBMKC
!*
!-----------------------------------------------------------------------

!        3.       TOOLS
!                 -----

      ELSEIF(CDRUN.EQ.'TOOLS')               THEN

!*          3.1   PREAMB FOR TOOLS

        CALL PRAMBTOL
!*
!-----------------------------------------------------------------------

!        4.       BUFR FEEDBACK
!                 -------------

      ELSEIF(CDRUN.EQ.'BUFDBACK')            THEN

!*          4.1   PREAMB FOR BUFR FEEDBACK

        CALL PRAMBBFB
!*
!-----------------------------------------------------------------------

!        5.       OLD CMA FEEDBACK
!                 ----------------

      ELSEIF(CDRUN.EQ.'CMFDBACK')            THEN

!*          5.1   PREAMB FOR BUFR FEEDBACK

        CALL PRAMBCFB
!*
!-----------------------------------------------------------------------

!        6.       OTHER RUN
!                 ---------

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE PREAMB'')')
        WRITE(NOUT,'('' UNKNOWN RUN NAME: '',A)') CDRUN
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        9.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PREAMB
