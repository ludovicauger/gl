      SUBROUTINE OBSVAD
!-----------------------------------------------------------------------
!**** *OBSVAD* - VERTICAL PART OF THE OBSERVATION OPERATORS(adjoint).
!**
!**   PURPOSE.
!**   -------
!**   PREPARE THE OBSERVATIONS SETS (CASTOR AND ECSET).
!**   MULTITASKING OF THE COMPUTATION OF THE OBS OPERATORS.
!**   TREATS ALSO HOR. CORREL. OBS. FOR MULTITASKING (SMTOV...)
!**
!**   INTERFACE.
!**   ---------
!**   *CALL* * OBSV(CDOBJOB)*
!**         CDOBJOB = switch to select direct/TL/AD obs computations
!**         THE COMMON YOMOBA IS AN IMPLICIT INPUT OF OBSV BECAUSE
!**         OF THE DIFFERENT POINTERS NEEDED TO FETCH THE OBS NUMBERS.
!**         THE COMMON YOMOBSET (SET UP BY ECSET OR CASTOR) IS THE ONE
!**         CONTAINING THE DESCRIPTION OF THE OBS SETS, FOR OI AND FOR
!**         THE NON-CORREL OBS IN VAR ANALYSIS.

!     AUTHOR: Mats Hamrud (From OBSV adjoint option) 
!     DATE  : 97-02-21

!     MODIFICATIONS
!     -------------
!-----------------------------------------------------------------------


      USE YOMDIMO  , ONLY : NMXSOBT  ,NMXAREA  ,NOBTOT   ,NOBTOV
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMCT0   , ONLY : NCONF    ,NTASKS   ,LMLTSK   ,LMESSP
      USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP
      USE YOMCOSJO1, ONLY : FJO
      USE YOMMUL   , ONLY : NTSKCA   ,MCSET    ,NSTKSZ   ,NSTKINC
      USE YOMECTAB , ONLY : NOOPOT   ,NTSLTOB  ,NTSLTOBOFF,NTSLTOV  ,
     &            NTSLTOVOFF,NTSLOTNO
      USE YOMOBSET , ONLY : NSETOT
      USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,NSIM4DL
      USE YOMOBS   , ONLY : LPRTGOM
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT NONE


      INTERFACE
#include "user_clock.h"
      END INTERFACE

      REAL ZFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA,NTASKS)
      EXTERNAL TASKOBAD
      REAL ZTIME,ZTIME1,ZTIME2
      INTEGER JTASK,JAREA,JVARO,JSOTY,JOBTY
     &       ,IOBTOT,IOBTOV,IOFFTOT,IOFFTOV

!*    ------------------------------------------------------------------

!*    0 . SET UP TO 0. THE LOCAL ARRAY CONTAINING THE COST FUNCTION
!*        FOR EACH SEPARATE TASK AND SOME ADDITONAL POINTERS
!     ------------------------------------------------------------------

      CALL USER_CLOCK(PELAPSED_TIME=ZTIME1)
      ZFJO(1,:,:,:,:,:) = 0.0
      DO JTASK = 1,NTASKS
        DO JAREA = 1,NMXAREA
          DO JVARO = 1,NMXVAR
            DO JSOTY = 1,NMXSOBT
              DO JOBTY = 1,NMXOTP
                ZFJO(2,JOBTY,JSOTY,JVARO,JAREA,JTASK) = 
     &           MIN(0.,FJO(2,JOBTY,JSOTY,JVARO,JAREA))
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO



!*    ------------------------------------------------------------------

!*      1 . MOST OBS TYPES
!       ------------------

!*      1.1. COMPUTATION OF THE OBSERVATION SETS

      IF(LMESSP) THEN
        CALL ECSET(NOBTOT,NOBTOV,0,0)
      ELSE
        IOBTOT = NTSLTOB(NTSLOTNO)
        IOBTOV = NTSLTOV(NTSLOTNO)
        IOFFTOT = NTSLTOBOFF(NTSLOTNO)
        IOFFTOV = NTSLTOVOFF(NTSLOTNO)
        CALL ECSET(IOBTOT,IOBTOV,IOFFTOT,IOFFTOV)
      ENDIF
      WRITE(NULOUT,*) ' Total number of observation sets: ',NSETOT

      IF(LPRTGOM) THEN
        IF(NCONF/100==1 .AND. NDIAG/=0 .AND. NSIM4D==0 ) THEN
          CALL PRTGOM(1,NSETOT)
        ENDIF
      ENDIF

!*    1.2.MULTITASKED PROCESSING OF THE DIFFERENT SETS OF OBSERVATIONS

!     PRESET CURRENT OBS SET NUMBER (NUMERO)
!     THIS IS DONE BACKWARDS, BECAUSE IN THAT WAY TOVS WILL BE DONE FIRST
!     AND THE RELATIVELY INEXPENSIVE SYNOP WILL BE DONE LAST
      MCSET=NSETOT+1

      IF(LMLTSK) THEN
        DO JTASK = 1,NTASKS-1
          NTSKCA(3,JTASK)=JTASK
          NTSKCA(5,JTASK)=NSTKSZ
          NTSKCA(7,JTASK)=NSTKINC
          CALL TSKSTART(NTSKCA(1,JTASK),TASKOBAD
     &                 ,ZFJO(1,1,1,1,1,JTASK+1))
        ENDDO

        CALL TASKOBAD(ZFJO(1,1,1,1,1,1))
!  WAIT FOR ALL TASKS TO COMPLETE
        DO JTASK = 1,NTASKS-1
          CALL TSKWAIT(NTSKCA(1,JTASK))
        ENDDO
      ELSE
        CALL TASKOBAD(ZFJO)
      ENDIF

!*    ------------------------------------------------------------------

!*    3. WRITE OUT THE COST FUNCTION
!        ---------------------------


!*    ------------------------------------------------------------------

!*    4. WE GATHER IN FJO(.....) THE ELEMENTS OF THE COST FUNCTION
!*       COMING FROM THE DIFFERENT PROCESSORS.
!*       THIS IS ONLY FOR DIAGNOSTIC PURPOSES, JO IS KEPT IN FJOS.
!        THE ADJOINT ROUTINES DO NOT CALCULATE THE COST, SO LEAVE
!        FJO UNTOUCHED IF NO FORWARD ROUTINE IS GOING TO BE CALLED.
!        ---------------------------------------------------------


!*    ------------------------------------------------------------------

!*    5. Diagnostic print of the GOM arrays (Useful for debugging).
!*       In the normal incremental 3D-Var this will give three
!*       sets of output:
!*       1) RMS of FG at observation points (model levels)
!*       2) RMS of gradient, first simulation
!*       3) RMS of gradient, last  simulation
!*       NDIAG.NE.0 avoids print during GRTEST
!        ---------------------------------------------------------

      CALL USER_CLOCK(PELAPSED_TIME=ZTIME2)
      ZTIME=ZTIME2-ZTIME1
!!mf  IF(MOD(NSIM4D,10).EQ.0) WRITE(NULERR,*) ' OBSV TIMING: '
!!mf &         ,MYPROC,ZTIME,(NOOPOT(J),J=1,10)

      IF(LPRTGOM) THEN
        IF(NCONF/100.EQ.1 .AND. NDIAG.NE.0 .AND.
     &         (NSIM4D.EQ.0 .OR. NSIM4D.EQ.NSIM4DL) ) THEN
          CALL PRTGOM(1,NSETOT)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE OBSVAD
