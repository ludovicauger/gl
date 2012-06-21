      SUBROUTINE SUSTDO

!**** SUBROUTINE SUSTDO - MODIFY THE OBSERVATION ERRORS VARIANCES


!          P. MOLL        MF-CNRM/GMAP      25/3/1994

!*    METHOD
!     ------

!        NEW OBS. ERROR VARIANCES ARE PUT IN GLOBAL OBS. (CMA) ARRAY
!     DEPENDING ON THE VALUE OF NSUSDO

!*    EXTERNALS
!     ---------

!        SUSTDO IS CALLED BY SUBROUTINE SUOBS

!**   EXTERNALS
!     ---------

!        OBATABS  - SET NEEDED TABLES
!        CABIYO   - INITIALISE OBS ERROR DATA OF CANARI
!        SUSTAO   - INITIALISE OBS ERROR DATA (FREE VALUES)
!        CALICO   - PUT THEM IN OBS ARRAY

!**   MODIFICATIONS
!     -------------

!        Heikki Jarvinen 95-09-20 : New CMA- file format

!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NDGL
      USE YOMECTAB , ONLY : NTSLPT   ,NTSLOTNO
      USE YOMLUN   , ONLY : NULOUT
      USE YOMOBS   , ONLY : NSUSDO

      IMPLICIT LOGICAL(L)

      INTEGER ITBLEN  (NDGL+1)

!        1.       FILL OBS ERROR TABLES
!                 ---------------------
      WRITE(NULOUT,'('' *** OBSERVATION ERROR MODIFICATION'')')
      WRITE(NULOUT,'(''     ------------------------------'')')

!*          1.1   SET NEEDED TABLES

      IADDR = NTSLPT (NTSLOTNO)
      CALL OBATABS(IADDR)

!*          1.2   READ OBS ERROR OF CANARI

      IF ( NSUSDO .EQ. 1 ) THEN
        CALL CABIYO

!*          1.3   READ FREE OBS ERRORS

      ELSEIF ( NSUSDO .EQ. 2 ) THEN
        CALL SUSTAO

!*          1.4   WRONG VALUE OF NSUSDO

      ELSE
        WRITE(NULOUT,'('' *** PB : WRONG VALUE OF NSUSDO'')')
        CALL ABOR1('SUSTDO: ABOR1 CALLED')
      ENDIF

!*          1.5   RE-SET CERTAIN PARAMETERS/SWITCHES

      CALL CALICO
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------
      RETURN
      END SUBROUTINE SUSTDO
