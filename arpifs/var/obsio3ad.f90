      SUBROUTINE OBSIO3AD

!**** *OBSIO3AD*  - CONTROLS 3D VAR. WITH OBS. IO SCHEME

!     PURPOSE.
!     --------
!        CONTROLS 3D VAR. WITH OBS. IO SCHEME

!**   INTERFACE.
!     ----------
!        *CALL* *OBSIO3AD (called from CNT4AD)

!        EXPLICIT ARGUMENTS :
!        --------------------
!        NONE

!        IMPLICIT ARGUMENTS :
!        --------------------
!        NONE

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        DRASKO VASILJEVIC  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL     : 92-05-11
!        J.N. Thepaut : 93-01-25  (OBSIO3D ---> OBSIO3AD)
!        M.HAMRUD     : 95-10-30 Removed CLCONF
!        F. Veerse    : 98-01-21 Remove RSTATI
!     ------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NACTIM
      USE YOMECTAB , ONLY : NTSLOTNO
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LOBS
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : TSTEP

      IMPLICIT LOGICAL(L)

!*       1        VARIATIONAL ANALYSIS (3D WITH OBS. IO SCHEME)
!                 ---------------------------------------------


!*          1.1   LOOP OVER ALL TIME SLOTS

      DO JACTIM=NACTIM,1,-1

!*          1.1.2 PREPARE OBS.

        NTSLOTNO=JACTIM
        WRITE(UNIT=NULOUT,FMT='('' TIME SLOT NO : '',I3
     &   ,'' NSTEP : '',I3
     &   ,'' MODEL TIME (SINCE START) : '',F6.0)')
     &   NTSLOTNO,NSTEP,REAL(NINT(NSTEP*TSTEP))
        IF(LOBS)        THEN
          CALL OBSPREP('V')
        ENDIF

!*          1.1.3 DO OBS. COMPARISON (DIRECT)

        CALL STEPO('BKD00V000')

!*          1.1.5 FINISH OFF OBS. COMPARISON (ADJOINT)

        CALL STEPOAD('0GB00V000')

!*          1.2   CLOSE THE LOOP

      ENDDO

!      -----------------------------------------------------------------

      RETURN
      END SUBROUTINE OBSIO3AD


