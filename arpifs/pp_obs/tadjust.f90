      SUBROUTINE TADJUST(KOBS,KSET,POROG,KSAVE)

!**** TADJUST- MEAN TROPOSPHERIC LAPSE RATE CORRECTION TO THE TEMPERATURE

!     Carla Cardinali        ECMWF           92-15-07

!     PURPOSE
!     -------

!        CORRECTS THE MISMATCH BETWEEN THE HEIGT OF
!        OBSERVED TEMPERATURE VALUE AND THE INTERPOLATED MODEL
!        VALUE AT THE OBSERVATION POINT.

!**   INTERFACE
!     ---------

!        CALL TADJUST(JOBS,KSET,ICOUNTT,IPOST,ZOROG(JOBS))

!              KOBS   : A GIVEN OBSERVATION
!              KSET   : OBS. SET
!              POROG  : MODEL OROGRAPHY
!              KSAVE  : SAVES THE ORIGINAL OBSERVATION FILE (CMA)

!     Modifications:
!     --------------

!     Heikki Jarvinen 95/09/15 - New CMA- file format

!     ------------------------------------------------------------------


      USE YOMCST   , ONLY : RG
      USE YOMCT0   , ONLY : LSIMUL
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMHLN   ,NCMBLN   ,NCMALT
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMVAR
      USE YOMOBSET , ONLY : MABNOB
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMANCS  , ONLY : RMDI

      IMPLICIT LOGICAL(L)
!*
#include "fcobs.h"
!     ------------------------------------------------------------------


!*       1.       CALCULATION OF THE MISMATCH

      IABNOB = MABNOB(KOBS,KSET)
      ICURPO = MOBPNT(IABNOB)
      IRLN   = INTREA(ROBSAR(ICURPO+NCMRLN))
      ICMHLN = INTREA(ROBSAR(ICURPO+NCMHLN))
      IBODLN = INTREA(ROBSAR(ICURPO+NCMBLN))

      ZSTHE  = ROBSAR(ICURPO+NCMALT)
      ZOROG  = POROG / RG
      ZDIF   = ZSTHE-ZOROG
!     if missing, replace station altitude with model orographie.
      IF( LSIMUL )    THEN
        if (zsthe.eq.RMDI) then
          ROBSAR(ICURPO+NCMALT) = zorog
          ZSTHE = ZOROG
        endif
      ENDIF 

!*       1.1      LOOP OVER THE OBS.

      DO J=ICURPO+ICMHLN,ICURPO+IRLN-1,IBODLN
        IVNM = INTREA(ROBSAR(J+NCMVNM))
        IF(IVNM.EQ.NVNUMB(10))   THEN

!*       1.2      CALCULATION OF THE CORRECTION

          ROBSAR(J+NCMVAR)=ROBSAR(J+NCMVAR) +
     &     6.5*1.E-03*ZDIF  * KSAVE
        ENDIF

!*       1.3      CLOSE THE LOOP

      ENDDO

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE TADJUST
