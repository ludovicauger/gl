SUBROUTINE DECIS

!**** SUBROUTINE DECIS - CONTROLS IFS OBS. SCREENING DECISIONS

!          HEIKKI JARVINEN   ECMWF          15/MAR/1995

!*    PURPOSE
!     -------

!        CONTROLS IFS OBS. SCREENING DECISIONS

!**   INTERFACE
!     ---------

!     ***CALL* *DECIS

!        DECIS IS CALLED BY SUBROUTINE SCREEN

!*    METHOD
!     ------

!        CONTROLS IFS OBSERVATION SCREENING DECISION MAKING.
!     OBSERVATIONS ARE HANDLED IN SETS AS DEFINED IN ECSET.

!*    EXTERNALS
!     ---------

!        PRECH - PRELIMINARY CHECKS: RDB FLAGS, REPORTING PRACTICE ETC.
!        BLACK - BLACKLISTING
!        FIRST - FIRST GUESS CHECK
!        VERCO - VERTICAL CONSISTENCY OF MULTILEVEL REPORTS
!        MISCE - A MISCELLANEOUS COLLECTION OF INDEPENDENT CHECKS
!        GLOBA - MAKE GLOBAL TIME-LOCATION ARRAYS FOR SELECTED PLATFORMS
!        DISTR - DISTRIBUTE A SUBSET OF REPORTS FOR GLOBAL RED.CHECK
!        REDUN - ALL REDUNDANCY CHECKS
!        THINN - THINNING OF DATA

!**   MODIFICATIONS
!     -------------
!    08/07/1999 : D. Puech : pas d'appel scaqc pour LMFSCREEN
!                            balcktovs -> blacksat
!    08/09/1999 : P. Moll  : appel conditionnel de blackcln (cleaning
!                            a haute resolution) 

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMOBSET , ONLY : NSETOT
USE YOMOBS   , ONLY : LMFSCREEN    ,LOBCLN
USE YOMLUN   , ONLY : NULOUT
USE YOMSCC   , ONLY : LFIRST



IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: JSET


!*
!     ------------------------------------------------------------------

!*       1.       START
!                 -----

WRITE(NULOUT,'('' *** SCREEN '',I5,'' SETS'')') NSETOT
!*
!     ------------------------------------------------------------------

!*       2.       MAKE THE INDEPENDENT DECISIONS FIRST
!                 ------------------------------------

!           2.1   LOOP OVER ALL THE SETS

DO JSET = 1, NSETOT

!           2.2   PRELIMINARY CHECKS: RDB FLAGS, REPORTING PRACTICE ETC.

  CALL PRECH(JSET)

!           2.3   BLACKLISTING

  IF ( LMFSCREEN ) THEN
    CALL BLACKSAT(JSET)
  ELSE
    CALL BLACK(JSET)
  ENDIF

!           2.4   FIRST GUESS CHECK

  IF (LFIRST) CALL FIRST(JSET)

!           2.5   VERTICAL CONSISTENCY OF MULTILEVEL REPORTS

  CALL VERCO(JSET)

!*          2.6   NEXT AVAILABLE SET

ENDDO

!           2.7   REMAINING INDEPENDENT DECISIONS

CALL MISCE
!*
!     ------------------------------------------------------------------

!*       3.       COMMUNICATE THE ACTIVE DATA TO THE OTHER PROCESSORS
!                 ---------------------------------------------------

!*          3.1   TRANSFORM THE FLAG INFORMATION INTO REPORT/DATUM STATUS

CALL FLGTST

!*          3.2   REMOVE DUPLICATED AIREP REPORTS

CALL DUPLI

!*          3.3   MAKE GLOBAL TIME-LOCATION ARRAYS FOR SELECTED PLATFORMS
!                 - SHIP SYNOP/AIREP/DRIBU/TOVS

CALL GLOBA

!*          3.4   DISTRIBUTE A SUBSET OF REPORTS FOR GLOBAL RED.CHECK
!                 - SYNOP/TEMP/PILOT

CALL DISTR
!*
!     ------------------------------------------------------------------

!*       4.       MAKE THE DECISIONS THAT DEPEND ALSO ON OTHER SETS
!                 -------------------------------------------------

!           4.1   ALL REDUNDANCY CHECKS, INCLUDING LEVEL SELECTION

CALL REDUN

!           4.2   GLOBAL QUALITY CHECK OF THE SCATT DATA

IF(.NOT.LMFSCREEN) CALL SCAQC

!           4.3   THINNING OF DATA

CALL THINN
!*
!     ------------------------------------------------------------------

!*       5.       SOMETHING ELSE
!                 --------------

DO JSET = 1, NSETOT
  IF ( LMFSCREEN .AND. LOBCLN ) CALL BLACKCLN(JSET)
ENDDO
!*
!     ------------------------------------------------------------------

!        6.       RETURN
!                 ------

RETURN
END SUBROUTINE DECIS
