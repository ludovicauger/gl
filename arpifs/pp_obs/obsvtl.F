      SUBROUTINE OBSVTL
!-----------------------------------------------------------------------
!**** *OBSVTL* - VERTICAL PART OF THE OBSERVATION OPERATORS(t.l.).
!**
!**   PURPOSE.
!**   -------
!**   PREPARE THE OBSERVATIONS SETS (CASTOR AND ECSET).
!**   MULTITASKING OF THE COMPUTATION OF THE OBS OPERATORS.
!**   TREATS ALSO HOR. CORREL. OBS. FOR MULTITASKING (SMTOV...)
!**
!**   INTERFACE.
!**   ---------
!**   *CALL* * OBSVTL*
!**         THE COMMON YOMOBA IS AN IMPLICIT INPUT OF OBSV BECAUSE
!**         OF THE DIFFERENT POINTERS NEEDED TO FETCH THE OBS NUMBERS.
!**         THE COMMON YOMOBSET (SET UP BY ECSET OR CASTOR) IS THE ONE
!**         CONTAINING THE DESCRIPTION OF THE OBS SETS, FOR OI AND FOR
!**         THE NON-CORREL OBS IN VAR ANALYSIS.

!     AUTHOR: Mats Hamrud (From OBSV, tangent linear option) 
!     DATE  : 97-02-21

!     MODIFICATIONS
!     -------------
!     ERIK ANDERSSON:  97-10-02 Time correlated SYNOP obs errors
!     F. Veerse 97-12-04 : No call to SUOBAREA at low-resolution
!                          for DMN 4D-Var
!-----------------------------------------------------------------------


      USE YOMDIMO  , ONLY : NACTIM   ,NMXSOBT  ,NMXAREA  ,NOBTOT  ,
     &                      NOBTOV
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR2  ,NULERR
      USE YOMCT0   , ONLY : NCONF    ,NTASKS   ,LMLTSK   ,LMESSP  ,NSTOP
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCMA   , ONLY : NMXVAR   ,NMXOTP   ,NDEPLIST
      USE YOMCOSJO , ONLY : LTC      ,LAUSC    ,LATSC
      USE YOMCOSJO1, ONLY : FJO
      USE YOMMUL   , ONLY : NTSKCA   ,MCSET    ,NSTKSZ   ,NSTKINC
      USE YOMECTAB , ONLY : NOOPOT   ,NTSLTOB  ,NTSLTOBOFF,NTSLTOV  ,
     &            NTSLTOVOFF,NTSLOTNO
      USE YOMOBSET , ONLY : NSETOT
      USE YOMVAR   , ONLY : NSIM4D   ,NDIAG    ,NSIM4DL
      USE YOMOBS   , ONLY : LPRTGOM  ,NDEPNO
      USE YOMMP    , ONLY : MYPROC

      IMPLICIT NONE


      INTERFACE
#include "user_clock.h"
      END INTERFACE

      REAL ZFJO(2,NMXOTP,NMXSOBT,NMXVAR,NMXAREA,NTASKS)
      EXTERNAL TASKOBTL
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

      NDEPNO = 0
      IF(NSIM4D.NE.NSIM4DL) THEN
        NDEPNO = SUM(NDEPLIST(0:NSIM4D))
      ENDIF


!*    0.1  SET UP CMA 'AREA' PARAMETER
!*        'AREA' COULD DEPEND ON Ts, SO THIS HAS TO BE DONE AFTER HOR4

      IF(NSIM4D.EQ.0
     &  .AND.(LECMWF.OR.NCONF.NE.131.OR.NSTOP.EQ.0)) THEN
        IF(LMESSP) THEN
          CALL SUOBAREA(NOBTOT,0)
        ELSE
          CALL SUOBAREA(NTSLTOB(NTSLOTNO),NTSLTOBOFF(NTSLOTNO))
        ENDIF
      ENDIF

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
          CALL TSKSTART(NTSKCA(1,JTASK),TASKOBTL
     &                 ,ZFJO(1,1,1,1,1,JTASK+1))
        ENDDO

        CALL TASKOBTL(ZFJO(1,1,1,1,1,1))
!  WAIT FOR ALL TASKS TO COMPLETE
        DO JTASK = 1,NTASKS-1
          CALL TSKWAIT(NTSKCA(1,JTASK))
        ENDDO
      ELSE
        CALL TASKOBTL(ZFJO)
      ENDIF

!*    ------------------------------------------------------------------

!*    2. CORRELATED OBSERVATION ERRORS
!        -----------------------------

!*      2.1. TIME CORRELATED SYNOP/DRIBU
      IF(NTSLOTNO.EQ.NACTIM .AND. NACTIM.GT.1
     &   .AND. NCONF/100.EQ.1) THEN
        IF(LTC) CALL COMTC(ZFJO(1,1,1,1,1,1))
      ENDIF

!*      2.2. SPACE CORRELATED AIREP WIND/TEMPERATURE
      IF(NTSLOTNO.EQ.NACTIM .AND. NCONF/100.EQ.1) THEN
        IF(LAUSC) CALL COMAUSC(ZFJO(1,1,1,1,1,1))
        IF(LATSC) CALL COMATSC(ZFJO(1,1,1,1,1,1))
      ENDIF

!*    ------------------------------------------------------------------

!*    3. WRITE OUT THE COST FUNCTION
!        ---------------------------

      IF(.NOT.LMESSP.AND.NCONF/100.EQ.1 .AND. NDIAG.NE.0 .AND.
     &        (NSIM4D.EQ.0 .OR. NSIM4D.EQ.NSIM4DL) ) THEN
        WRITE(UNIT=NULUSR2) NTSLOTNO,ZFJO
      ENDIF

!*    ------------------------------------------------------------------

!*    4. WE GATHER IN FJO(.....) THE ELEMENTS OF THE COST FUNCTION
!*       COMING FROM THE DIFFERENT PROCESSORS.
!*       THIS IS ONLY FOR DIAGNOSTIC PURPOSES, JO IS KEPT IN FJOS.
!        THE ADJOINT ROUTINES DO NOT CALCULATE THE COST, SO LEAVE
!        FJO UNTOUCHED IF NO FORWARD ROUTINE IS GOING TO BE CALLED.
!        ---------------------------------------------------------

      DO JTASK = 1,NTASKS
        DO JAREA = 1,NMXAREA
          DO JVARO = 1,NMXVAR
            DO JSOTY = 1,NMXSOBT
              DO JOBTY = 1,NMXOTP
                IF(FJO(2,JOBTY,JSOTY,JVARO,JAREA).GE.0.) THEN
                  FJO(1,JOBTY,JSOTY,JVARO,JAREA)=
     &             FJO(1,JOBTY,JSOTY,JVARO,JAREA)
     &             +ZFJO(1,JOBTY,JSOTY,JVARO,JAREA,JTASK)
                  FJO(2,JOBTY,JSOTY,JVARO,JAREA)=
     &             FJO(2,JOBTY,JSOTY,JVARO,JAREA)
     &             +ZFJO(2,JOBTY,JSOTY,JVARO,JAREA,JTASK)
                ENDIF
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO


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
      END SUBROUTINE OBSVTL








