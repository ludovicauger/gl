      SUBROUTINE SUOBSORT

!**** *SUOBSORT*  -  Setup observation sorting

!     Purpose.
!     --------
!           Setup observation sorting

!**   Interface.
!     ----------
!        *CALL* *SUOBSORT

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

!        SETUP_OBSORT - SETUP OBSERVATION SORTING

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Heikki Jarvinen *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-05-15
!        Modified : 
!     ------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXVAR
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,LMESSP   ,
     &            LSCREEN  ,LCANARI
      USE YOMMP    , ONLY : MYPROC   ,NLAGA    ,NLAGB

      IMPLICIT LOGICAL(L)


      CHARACTER (LEN = 80) CLOUT

      INTERFACE SETPARAM_OBSORT
#include "int_setparam_obsort.h"
#include "bool_setparam_obsort.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    INITIALIZE OBSERVATION SORTING
!              ------------------------------

!           1.0   TEST FOR MESSAGE PASSING VERSION

      IF(.NOT.LMESSP) GOTO 2

!           1.1   INITIALIZE

      IPROCA = NPROCA
      IPROCB = NPROCB
      IMYPROC = MYPROC
      IPROC = NPROC
      ICOMMUNICATOR = 0
      LL_OPEN_LOGFILE = .FALSE.
      LL_USE_LIB_OPTION = .TRUE.
      LL_PARALLEL_PROC = .FALSE.
      IOUT = 6

!           1.2   SETUP IN SCREENING MODE

      IF(LSCREEN.OR.LCANARI) THEN
        IRET = 0
        CALL SETUP_OBSORT(
     &    LL_OPEN_LOGFILE, LL_USE_LIB_OPTION, LL_PARALLEL_PROC,
     &    IOUT, CLOUT,
     &    IPROCA, IPROCB,
     &    IMYPROC, IPROC, ICOMMUNICATOR,
     &    IRET)

!           1.2.1 TEST RETURN CODE

        IF(IRET .NE. 0) THEN
          WRITE(NULERR,'('' CANNOT SETUP OBS_SORT '')')
          CALL ABOR1('SUOBSORT: CANNOT SETUP OBS_SORT')
        ENDIF

!           1.3   SET UP WEIGHT FUNCTIONS

        CALL WTFUNC_OBSORT(NULOUT,'NAMOBSORT_2',IRET)

!           1.3.1 TEST RETURN CODE

        IF(IRET .NE. 0) THEN
          WRITE(NULOUT,'('' CANNOT SETUP OBS_SORT WEIGHT FUNCTION'')')
        ENDIF
      ENDIF

!           1.4   SET OBS.SORT PARAMETERS

      IBYTES = 2000000
      ILAG = MAX(NLAGA,NLAGB)
      CALL SETPARAM_OBSORT(NULOUT,'SORT_DATA',.TRUE.,IRET1)
      CALL SETPARAM_OBSORT(NULOUT,'LBARRIER',.TRUE.,IRET2)
      CALL SETPARAM_OBSORT(NULOUT,'MAX_MSGLEN',IBYTES,IRET3)
      CALL SETPARAM_OBSORT(NULOUT,'MAX_MSGLAG',ILAG,IRET4)

!           1.5   TEST RETURN CODE

      IF(IRET1.NE.0 .OR. IRET2.NE.0 .OR.
     &   IRET3.NE.0 .OR. IRET4.NE.0) THEN
        WRITE(NULOUT,'('' CANNOT SETUP OBS_SORT PARAMETERS '')')
        CALL ABOR1('SUOBSORT: CANNOT SETUP OBS_SORT PARAMETERS')
      ENDIF

!          1.6  RESET NMVAR (TEMPORARY DIRTY FIX)

      NMXVAR = 23

!     ------------------------------------------------------------------

!*       2.    RETURN
!              ------

 2    CONTINUE
      RETURN
      END SUBROUTINE SUOBSORT
