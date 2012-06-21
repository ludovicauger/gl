      SUBROUTINE PREAMB

!**** SUBROUTINE PREAMB - PRINT THE PREAMBLE TO THE VAR. ANALYSIS

!        D. VASILJEVIC   ECMWF     13/3/90

!     PURPOSE
!     -------

!        PRINT THE PREAMBLE TO THE VAR. JOB

!**   INTERFACE
!     ---------

!        PREAMB IS CALLED FROM SUBROUTINE SUOBS

!     METHOD
!     ------

!        THE DATE AND TIME OF EXECUTION ARE PRINTED. THE USER MAY SUPPLY
!     ANY NUMBER OF RUN COMMENT CARDS, TERMINATED BY A CARD WITH 'END'
!     IN COLUMNS 1-3, AND THESE ARE READ AND LISTED. THE ANALYSIS DATE,
!     TIME AND RESOLUTION ARE PRINTED, FOLLOWED BY THE OTHER RUN
!     CONTROL PARAMETERS.

!     ------------------------------------------------------------------



      USE YOMDIMO  , ONLY : NOBTOT   ,NMXOBS   ,NMXTOV   ,NMXNTV   ,
     &            NMXSCA   ,NOBTOV   ,NOBSCA   ,NOBNTV
      USE YOMCMA   , ONLY : NDEPLIST ,NODEPT   ,NRESUPD
      USE YOMLUN   , ONLY : NULOUT
      USE YOMANA   , ONLY : NANDAT   ,NANTIM
      USE YOMVAR   , ONLY : NSIMU
      USE YOMOBS   , ONLY : LOBAPR   ,LSPLOB   ,LINCREM  ,NOCTRQ   ,
     &            RDINLAT  ,RDISLAT  ,RDIWLON  ,RDIELON
      USE YOMOBF   , ONLY : CCPREOBVN

      IMPLICIT LOGICAL(L)


      CHARACTER*80 CLINE
      CHARACTER*8  CLDATE,CLTIME

!     ------------------------------------------------------------------

!*       1.       PRINT RUN DESCRIPTION
!                 ---------------------

!*          1.1   EXECUTION DATE AND TIME
      WRITE(NULOUT,'(''1'',40X,''ECMWF DATA ASSIMILATION'',/,
     &                   41X,''-----------------------'',/,
     &                   41X,''VARIATIONAL JOB (OBS. PART)'',/,
     &                   41X,''---------------------------'',/)')
      CALL CLOCK(ZTIME)
      CALL DATE(ZDATE)
      WRITE(CLDATE,'(A8)') ZDATE
      WRITE(NULOUT,'(''0EXECUTION COMMENCED AT '',A8,'' ON '',A)')
     &                     ZTIME,CLDATE(4:6)//CLDATE(1:3)//CLDATE(7:8)

!*          1.2   USER SUPPLIED RUN COMMENTS
      ICOUNT=0

!*          1.3   DATA INPUT
      WRITE(NULOUT,'(''  OBSERVATION INPUT:      CENTRAL MEMORY'',
     &                '' ARRAY FILE(S)'')')

!*          1.3.1 PREOB VERSION NO.
      WRITE(NULOUT,'('' PREPARED WITH PREOB VERSION NO.:'',A8)') 
     &                  CCPREOBVN

!*          1.3.2 INCREMENTAL/NON-INCREMENTAL
      IF(LINCREM)     THEN
        WRITE(NULOUT,'('' FOR INCREMENTAL APPROACH VARIATIONAL'', 
     &                 '' ANALYSIS'')')
        WRITE(NULOUT,'('' WITH PLANNED NO. OF UPDATES:'',I10)') 
     &                    NRESUPD
        WRITE(NULOUT,'('' AND NO. OF ADDITIAONAL DEPARTURES'',
     &                 '' TO SAVE PER UPDATE:'',I10)') 
     &                    NODEPT
      ELSE
        WRITE(NULOUT,'('' NO. OF ADDITIAONAL DEPARTURES'',
     &                 '' TO SAVE :'',I10)') 
     &                    NODEPT
      ENDIF

!*          1.4   ANALYSIS TIME AND DATE
      WRITE(CLDATE,'(I6)') NANDAT
      WRITE(CLTIME,'(I6)') NANTIM
      WRITE(NULOUT,'(''0ANALYSIS DATE: '',A)')
     &               CLDATE(5:6)//'/'//CLDATE(3:4)//'/'//CLDATE(1:2)
      WRITE(NULOUT,'('' ANALYSIS TIME: '',A)')
     &               CLTIME(1:2)//':'//CLTIME(3:4)//':'//CLTIME(5:6)
!*
!     ------------------------------------------------------------------

!        2.       DIAGNOSTICS
!                 -----------

!*          2.1   DIAGNOSTIC AREA
      LLODIA = LOBAPR
      IF(LLODIA) THEN
        WRITE(NULOUT,'('' DIAGNOSTICS REQUESTED'')')
        WRITE(NULOUT,'(''0DIAGNOSTICS'',
     &               '' AREA WITH THE FOLLOWING BOUNDARIES:'')')
        WRITE(NULOUT,'(''    NORTH:'',F10.4)') RDINLAT
        WRITE(NULOUT,'(''    SOUTH:'',F10.4)') RDISLAT
        WRITE(NULOUT,'(''    WEST: '',F10.4)') RDIWLON
        WRITE(NULOUT,'(''    EAST: '',F10.4)') RDIELON
      ENDIF

!*          2.2   OBSERVATION DIGNOSTICS
      IF(LOBAPR) THEN
        WRITE(NULOUT,'(''0DIAGNOSTICS REQUESTED FOR THE OBERVATION/'',
     &                ''CODE TYPE :'',I10)') NOCTRQ
      ENDIF

!*          2.3   OBSERVATION SELECTION
      IF(LSPLOB) THEN
        WRITE(NULOUT,'('' OBS. (CMA) FILES SPLIT ACCORDING'',
     &               '' TO OBSERVATION TYPE'')')
      ELSE
        WRITE(NULOUT,'('' OBSERVATIONS NOT SPLIT'',
     &                 '' ACCORDING TO TYPES'')')
      ENDIF
      WRITE(NULOUT,'(1X,'' MAX. NO. OF OBS. PRESENT IN MEMORY: '',I10)')
     &     NOBTOT
      WRITE(NULOUT,'(1X,'' MAX. NO. OF OBS.ALLOWED IN MEMORY : '',I10)')
     &     NMXOBS
      WRITE(NULOUT,'(1X,'' MAX. NO. OF TOVS PRESENT IN MEMORY: '',I10)')
     &     NOBTOV
      WRITE(NULOUT,'(1X,'' MAX. NO. OF TOVS ALLOWED          : '',I10)')
     &     NMXTOV
      WRITE(NULOUT,'(1X,'' NO. OF NON-TOVS PRESENT IN MEMORY : '',I10)')
     &     NOBNTV
      WRITE(NULOUT,'(1X,'' MAX. NO. OF NON-TOVS ALLOWED      : '',I10)')
     &     NMXNTV
      WRITE(NULOUT,'(1X,'' NO. OF SCA OBS. PRESENT IN MEMORY : '',I10)')
     &     NOBSCA
      WRITE(NULOUT,'(1X,'' MAX. NO. OF SCA OBS. ALLOWED      : '',I10)')
     &     NMXSCA
      WRITE(NULOUT,'(1X,'' LIST OF OBS. DEPAR. TO BE SAVED '')')
      WRITE(NULOUT,'(1X,50(I1,1X),/)') (NDEPLIST(J),J=0,NSIMU-1)
!*
!     ------------------------------------------------------------------

!        5.       RETURN
!                 ------

      RETURN
      END SUBROUTINE PREAMB
