      SUBROUTINE RESCCMA

!**** *RESCCMA* - RE-SHUFFLE COMPRESSED CMA FOR MINIMIZATION

!          HEIKKI JARVINEN      ECMWF       15/MAY/1996

!*    PURPOSE
!     -------

!        RE-SHUFFLE COMPRESSED CMA (CCMA) FOR MINIMIZATION TO ENSURE
!     A REASONABLE LOAD BALANCE.

!*    INTERFACE
!     ---------

!*    *CALL*RESCCMA*

!*    METHOD
!     ------

!     EXTERNALS
!     ---------

!        GERSTA   - GET REPORT STATUS

!     MODIFICATIONS
!     -------------
!*   ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMANA   , ONLY : NANDAT   ,NANTIM
      USE YOMDIMO  , ONLY : NACTIM   ,NOBFNUM
      USE YOMOBA   , ONLY : ROBSAR   ,ROBDD1   ,ROBDD2   ,MOBDD1   ,
     &            MOBDD2   ,COBDD1   ,COBDD2
      USE YOMCMDDR , ONLY : NLENCD1  ,NLEND1I  ,NLEND1R  ,NLEND1C  ,
     &            NCD1AL   ,NLENCD2  ,NLEND2I  ,NLEND2R  ,NLEND2C

      IMPLICIT LOGICAL (L)

!TEMP#include "yomglp.h"

      INTERFACE
#include "wtfunc_obsort.h"
#include "lib_obsort.h"
#include "getinfo_obsort.h"
      END INTERFACE

      INTERFACE SETPARAM_OBSORT
#include "int_setparam_obsort.h"
#include "bool_setparam_obsort.h"
#include "string_setparam_obsort.h"
      END INTERFACE

      INTEGER INFO(8)
      INTEGER I_COLLECT_NODE
      INTEGER I_TIME_DELTA, I_START_TIME, I_START_DATE
      INTEGER I_YYYY, I_MM, I_DAY
      INTEGER I_YYYY_NEW, I_MM_NEW, I_DAY_NEW
      INTEGER I_HOUR, I_MIN, I_SEC
      INTEGER ILMO(12)
      CHARACTER (LEN=80) CLCCMA
      REAL ZALL_DDRS(NLENCD1+NLENCD2)

!     ----------------------------------------------------------------
!*       1.       INITIALIZE
!                 ----------

!           1.0   A TEMPORARY HARDCODING FOR 3DVAR
!                 - THESE ARE NAMELIST VARIABLES IN OBSPROC AND
!                   THEREFORE, AS A TEMPORARY SOLUTION, A DIRTY
!                   SOLUTION IS CODED: PLEASE DIRECT ALL COMPLAINTS
!                   TO HEIKKI JARVINEN

      ntbmar  = -180
      ntfmar  =  180
      no6htsl =  1
      write(nulout,'('' ntbmar & ntfmar & no6htsl '',i6,1x,i6,1x,i6)')
     &                  ntbmar,ntfmar,no6htsl

!*          1.0   START AND CHECK NUMBER OF OBSERVATION FILES

      WRITE(NULOUT,'('' *** RE-SHUFFLE COMPRESSED CMA '')')
      IF(NOBFNUM.NE.1) THEN
        WRITE(NULOUT,'('' ERROR IN RESCCMA '')')
        WRITE(NULOUT,'('' - NUMBER OF OBSERVATION FILES '',I4)') NOBFNUM
        CALL ABOR1('RESCCMA: ERROR 1')
      ENDIF

!*          1.1   MAKE A COPY OF THE CMA DDRS

      CALL ITOR(MOBDD1(1,NOBFNUM),ZALL_DDRS(1)        ,NLEND1I)
      CALL ITOR(MOBDD2(1,NOBFNUM),ZALL_DDRS(1+NLENCD1),NLEND2I)

      DO J=1,NLEND1R
        ZALL_DDRS(NLEND1I+J)=ROBDD1(J,NOBFNUM)
      ENDDO        
      DO J=1,NLEND2R
        ZALL_DDRS(NLENCD1+NLEND2I+J)=ROBDD2(J,NOBFNUM)
      ENDDO        

      CALL CTOR(COBDD1(NOBFNUM)
     &         ,ZALL_DDRS(1+NLEND1I+NLEND1R)        ,NLEND1C)
      CALL CTOR(COBDD2(NOBFNUM)
     &         ,ZALL_DDRS(1+NLENCD1+NLEND2I+NLEND2R),NLEND2C)

!*          1.2   CALCULATE START TIME & DATE TO BE SUPPLIED FOR OBSORT

!--   FUDGE TIME MARGINES AND NO. OF TIME SLOTS
      IOSORTSL = NACTIM
      ITBMAR   = NTBMAR
      ITFMAR   = NTFMAR
      IF(IOSORTSL > 1) THEN
        ITBMAR   = NTBMAR   - 30
        ITFMAR   = NTFMAR   + 30
      ENDIF
      I_HOUR = NANTIM/10000 - ABS(ITBMAR)/60
      I_MIN  = MOD(NANTIM/100,100) - MOD(ABS(ITBMAR),60)
      I_SEC  = MOD(NANTIM,100)

      IF (I_MIN < 0) THEN
        I_MIN = 60 - ABS(I_MIN)
        I_HOUR = I_HOUR - 1
      ENDIF

      I_YYYY = NANDAT/10000
      I_MM   = MOD(NANDAT/100,100)
      I_DAY  = MOD(NANDAT,100)

      IF (I_HOUR < 0) THEN
        I_HOUR = 24 - ABS(I_HOUR)
        I_DAY_INCR = -1
        CALL UPDCAL2(
     &               I_DAY,     I_MM,     I_YYYY,
     &               I_DAY_INCR,
     &               I_DAY_NEW, I_MM_NEW, I_YYYY_NEW)

        I_DAY  = I_DAY_NEW
        I_MM   = I_MM_NEW
        I_YYYY = I_YYYY_NEW
      ENDIF
      I_START_TIME = I_HOUR * 10000 + I_MIN * 100 + I_SEC
      I_START_DATE = I_YYYY * 10000 + I_MM  * 100 + I_DAY
      WRITE(NULOUT,*)' I_START_TIME=',I_START_TIME,
     &               ' I_START_DATE=',I_START_DATE

!*          1.3   SUPPLY SOME PARAMETERS FOR OBSORT

!mh      I_START_DATE = 19800101
      CALL SETPARAM_OBSORT(NULOUT,'TIME_INIT_YYYYMMDD',
     &                     I_START_DATE,IRET)

!mh      I_START_TIME = 000000
      CALL SETPARAM_OBSORT(NULOUT,'TIME_INIT_HHMMSS',
     &                     I_START_TIME,IRET)

      WRITE(NULOUT,*)' IOSORTSL=',IOSORTSL
      CALL SETPARAM_OBSORT(NULOUT,'NUM_TIME_SLOTS',
     &                     IOSORTSL,IRET)

      I_TIME_DELTA = (ITFMAR - ITBMAR)/IOSORTSL
      WRITE(NULOUT,*)' I_TIME_DELTA=',I_TIME_DELTA

      CALL SETPARAM_OBSORT(NULOUT,'TIME_DELTA_4DVAR',
     &                     I_TIME_DELTA,IRET)

      CALL SETPARAM_OBSORT(NULOUT,'TIMERANGE_CHECK',
     &                     .false.,IRET)

      CALL SETPARAM_OBSORT(NULOUT,'WRITE_IFS',
     &                     .TRUE.,IRET)

      CALL SETPARAM_OBSORT(NULOUT,'IFS_FILE',
     &                     'obs_boxes_ccma',IRET)


!*          1.4   INPUT FILES  : NONE
!                 OUTPUT FILES : CCMA-FILE
!                 CALL THE ACTUAL OBSORT LIBRARY INTERFACE. 
!                 IT WILL RE-SHUFFLE THE CMA-DATA TO GET BETTER LOAD
!                 BALANCE IN IFS/MINIMIZATION

!                 ASSUME THE FOLLOWING CONDITIONS:

!                 (1) ONLY CMA-DATA IS INVOLVED, AND THUS THE NAME 'CMASORT'
!                 (2) CMA-DATA FOR INPUT ARE TAKEN FROM A GIVEN ROBSAR
!                     *** NOTE: THERE IS ONE SUCH A ROBSAR PER PROCESSOR
!                 (3) RE-SHUFFLED CMA-DATA IS PLACED INTO THE FILE

!--               EVERYBODY GETS ITS OWN CHUNK OF DATA AFTER THE RE-SHUFFLE ...

      WRITE(CLCCMA,'(A,I2.2,".%p")') 'ccma',NOBFNUM
      I_COLLECT_NODE = -1
      I_ROBSAR_LEN = MOBDD1(NCD1AL,NOBFNUM)
      CALL LIB_OBSORT(
     &                'CMASORT',
     &                NULOUT, I_COLLECT_NODE,
     &                INFO, SIZE(INFO),
     &                IRET,
!--   OPTIONAL PART:
     &                CMA_IN=ROBSAR(1:I_ROBSAR_LEN),
     &                DDR_IN=ZALL_DDRS,
     &                CMAFILE_OUT=CLCCMA)

!*          1.5   RETURN

      RETURN
      END SUBROUTINE RESCCMA
