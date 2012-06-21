      SUBROUTINE REINI

!**** SUBROUTINE REINI - RE-INITIALIZE FLAGS AND EVENTS

!          HEIKKI JARVINEN   ECMWF          15/JAN/1998

!*    PURPOSE
!     -------

!        RE-INITIALIZE FLAGS AND EVENTS IN CASE OF RERUNNING IFS

!**   INTERFACE
!     ---------

!     ***CALL* *REINI

!        REINI IS CALLED BY SUBROUTINE OBADAT

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------

!     ------------------------------------------------------------------

      USE YOMOBA   , ONLY : ROBSAR
      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMNLV
     &                     ,NCMRST   ,NCMREV1  ,NCMRBLE
      USE YOMCMBDY , ONLY : NCMFLG   ,NCMDSTA  ,NCMDEV1  ,NCMDBLE
      USE YOMLUN   , ONLY : NULOUT
      USE YOMSCC   , ONLY : LSRERUN

      IMPLICIT LOGICAL(L)

#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*          1.0   INFORM

      IF(LSRERUN) THEN
        WRITE(NULOUT,'('' *** RE-INITIALIZE FLAGS AND EVENTS '')')
      ELSE
        GOTO 4
      END IF
!*
!           1.1   POINTERS

      ICURPO = 0
!*
!     ------------------------------------------------------------------

!        2.       LOOP OVER ALL THE REPORTS IN THE OBSERVATION ARRAY (CMA)
!                 --------------------------------------------------------
!*
!           2.0   START LOOP

      REPORT_LOOP: DO JOBS = 1, NOBTOT
!*
!           2.1   REPORT LENGTH

        ICMRLN  = INTREA(ROBSAR(ICURPO+NCMRLN))
!*
!           2.2   RE-INITIALIZE REPORT FLAGS AND EVENTS

        ROBSAR(ICURPO+NCMRST ) = 0.
        ROBSAR(ICURPO+NCMREV1) = 0.
        ROBSAR(ICURPO+NCMRBLE) = 0.
!*
!     ------------------------------------------------------------------

!        3.       LOOP OVER ALL VARIABLES IN THE REPORT
!                 -------------------------------------

!*          3.1   INITIALIZE LOOP PARAMETERS

        INLV = INTREA(ROBSAR(ICURPO+NCMNLV))
        IBLN = INTREA(ROBSAR(ICURPO+NCMBLN))
        IPOS = ICURPO + INTREA(ROBSAR(ICURPO+NCMHLN))

!*          3.2   START LOOP

        DATUM_LOOP: DO JNLV = 1, INLV
          ILEV = IPOS+(JNLV-1)*IBLN

!*          3.3   RE-INITIALIZE DATUM FLAGS AND EVENTS

          ROBSAR(ILEV+NCMFLG ) = 0.
          ROBSAR(ILEV+NCMDSTA) = 0.
          ROBSAR(ILEV+NCMDEV1) = 0.
          ROBSAR(ILEV+NCMDBLE) = 0.

!*          3.4   CLOSE THE LOOP

        ENDDO DATUM_LOOP

!*          3.5   UPDATE POINTER

        ICURPO = ICURPO + ICMRLN

!*          3.6   CLOSE THE LOOP

      ENDDO REPORT_LOOP

!*
!     ------------------------------------------------------------------

!        4.       RETURN
!                 ------

 4    RETURN
      END SUBROUTINE REINI
