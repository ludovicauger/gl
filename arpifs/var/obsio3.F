      SUBROUTINE OBSIO3(CDCONF)

!**** *OBSIO3*  - CONTROLS 3D VAR. WITH OBS. IO SCHEME  (FORECAST MODE)

!     PURPOSE.
!     --------
!        CONTROLS 3D VAR. WITH OBS. IO SCHEME

!**   INTERFACE.
!     ----------
!        *CALL* *OBSIO3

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
!        J.N. Thepaut  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 93-01-25  (inspired from feu OBSIO3D WRITTEN BY DRASKO)
!        J.N. Thepaut : 94-11-25  (cleaning)
!        M.Hamrud     : 95-10-30 (Changed format of CLCONF)
!        F. Veerse    : 98-01-21 (Remove RSTATI)
!     ---------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NACTIM
      USE YOMECTAB , ONLY : NTSLOTNO
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : LOBS
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDYN   , ONLY : TSTEP

      IMPLICIT LOGICAL(L)
      CHARACTER*9 CLCONF
      CHARACTER*1 CDCONF

!*       1.       POST-PROCESSING AS SUCH.
!                 ------------------------

      IF(CDCONF.EQ.'C') THEN
        CALL STEPO('C00000000')
      ENDIF

!*       2.       VARIATIONAL ANALYSIS (3D WITH OBS. IO SCHEME)
!                 ---------------------------------------------


!*          2.1   LOOP OVER ALL TIME SLOTS

      DO JACTIM=1,NACTIM

!*          2.1.1 SET CLCONF

        CLCONF(1:1)='0'
        IF(JACTIM.EQ.1.AND.CDCONF.EQ.'T') THEN
          CLCONF(1:1)=CDCONF
        ENDIF
        CLCONF(2:2)='A'
        CLCONF(3:3)='A'
        CLCONF(4:4)='0'
        CLCONF(5:5)='0'
        CLCONF(6:6)='V'
        CLCONF(7:7)='0'
        CLCONF(8:8)='0'
        CLCONF(9:9)='0'

!*          2.1.2 PREPARE OBS.

        NTSLOTNO=JACTIM
        WRITE(UNIT=NULOUT,FMT='('' TIME SLOT NO : '',I3
     &   ,'' NSTEP : '',I3
     &   ,'' MODEL TIME (SINCE START) : '',F6.0)')
     &   NTSLOTNO,NSTEP,REAL(NINT(NSTEP*TSTEP))
        CLCONF(6:6)='V'
        IF(LOBS)        THEN
          CALL OBSPREP(CLCONF(6:6))
        ENDIF

!*          2.1.3 DO OBS. COMPARISON (DIRECT)

        CALL STEPO(CLCONF)

!*          2.2   CLOSE THE LOOP

      ENDDO

!      -----------------------------------------------------------------

      RETURN
      END SUBROUTINE OBSIO3
