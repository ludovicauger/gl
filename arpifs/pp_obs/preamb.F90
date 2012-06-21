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


#include "tsmbkind.h"

USE YOMDIMO  , ONLY : NOBTOT   ,NOBTOV   ,NOBSCA   ,NOBNTV
USE YOMCMA   , ONLY : NDEPLIST ,NODEPT   ,NRESUPD
USE YOMLUN   , ONLY : NULOUT
USE YOMANA   , ONLY : NANDAT   ,NANTIM
USE YOMVAR   , ONLY : NSIMU
USE YOMOBS   , ONLY : LINCREM


IMPLICIT NONE


CHARACTER    CLDATE*8,CLTIME*10

!     LOCAL INTEGER SCALARS
INTEGER_M :: J

!     LOCAL LOGICAL SCALARS


!     ------------------------------------------------------------------
!*       1.       PRINT RUN DESCRIPTION
!                 ---------------------

!*          1.1   EXECUTION DATE AND TIME

WRITE(NULOUT,'(''1'',40X,''ECMWF DATA ASSIMILATION'',/,&
                     &41X,''-----------------------'',/,&
                     &41X,''VARIATIONAL JOB (OBS. PART)'',/,&
                     &41X,''---------------------------'',/)')
CALL DATE_AND_TIME(CLDATE,CLTIME)
WRITE(NULOUT,'(''0EXECUTION COMMENCED AT '',A2,'':'',A2,'':'',A2,&
               &'' ON '',A2,''/'',A2,''/'',A4)')&
     &CLTIME(1:2),CLTIME(3:4),CLTIME(5:6),&
     &CLDATE(7:8),CLDATE(5:6),CLDATE(3:4)

!*          1.3   DATA INPUT

WRITE(NULOUT,'(''  OBSERVATION INPUT:      CENTRAL MEMORY'',&
               &'' ARRAY FILE(S)'')')

!*          1.3.2 INCREMENTAL/NON-INCREMENTAL

IF(LINCREM)     THEN
  WRITE(NULOUT,'('' FOR INCREMENTAL APPROACH VARIATIONAL'', '' ANALYSIS'')')
  WRITE(NULOUT,'('' WITH PLANNED NO. OF UPDATES:'',I10)') NRESUPD
  WRITE(NULOUT,'('' AND NO. OF ADDITIAONAL DEPARTURES'',&
   &'' TO SAVE PER UPDATE:'',I10)') NODEPT
ELSE
  WRITE(NULOUT,'('' NO. OF ADDITIAONAL DEPARTURES'',&
   &'' TO SAVE :'',I10)') NODEPT
ENDIF

!*          1.4   ANALYSIS TIME AND DATE

WRITE(CLDATE,'(I6)') NANDAT
WRITE(CLTIME,'(I6)') NANTIM
WRITE(NULOUT,'(''0ANALYSIS DATE: '',A)')&
               &CLDATE(5:6)//'/'//CLDATE(3:4)//'/'//CLDATE(1:2)
WRITE(NULOUT,'('' ANALYSIS TIME: '',A)')&
               &CLTIME(1:2)//':'//CLTIME(3:4)//':'//CLTIME(5:6)

!     ------------------------------------------------------------------
!*       2.       DIAGNOSTICS
!                 -----------


WRITE(NULOUT,'(1X,'' NO. OF OBS. PRESENT IN MEMORY: '',I10)')NOBTOT
WRITE(NULOUT,'(1X,'' NO. OF TOVS PRESENT IN MEMORY: '',I10)')NOBTOV
WRITE(NULOUT,'(1X,'' NO. OF NON-TOVS PRESENT IN MEMORY : '',I10)')NOBNTV
WRITE(NULOUT,'(1X,'' NO. OF SCA OBS. PRESENT IN MEMORY : '',I10)')NOBSCA
WRITE(NULOUT,'(1X,'' LIST OF OBS. DEPAR. TO BE SAVED '')')
WRITE(NULOUT,'(1X,50(I1,1X),/)') (NDEPLIST(J),J=0,NSIMU-1)

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE PREAMB
