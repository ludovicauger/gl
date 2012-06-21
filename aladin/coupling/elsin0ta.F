      SUBROUTINE ELSIN0TA

!**** *ELSIN0TA* - Initialize the coupling gridpoint buffer to 0

!     Purpose : In the cases where the coupling routines are formally
!     -------   needed, but where the coupling information itself is
!               devoted to be lost, this routine nullifies the GT3BUF array
!               The routine is called at control level 4 as a substitute to
!               the "true" routine ELSRW (TL and AD models, eg.)

!**   Interface :
!     ----------
!              *CALL* *ELSIN0TA
!     Explicit arguments :
!     -------------------
!                none
!     Implicit arguments :  Not that much ...
!     -------------------
!     Method.
!     ------
!     Externals.
!     ---------
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        C. Fischer   *Meteo-France / CNRM / GMAP*
!     Modifications.
!     -------------
!        Original : 98-11-20
!----------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMLUN   , ONLY : NULOUT
      USE YEMGT3B  , ONLY : GT3BUF
      USE YEMCT0   , ONLY : NECOAD,   NECOTL   ,LE0COTA

      IMPLICIT LOGICAL(L)

      IF (.NOT.ALLOCATED(GT3BUF)) THEN
        WRITE(NULOUT,*) 'THE ATTEMPT WAS MADE TO NULLIFY ARRAY GT3BUF ',
     &   'WHICH IS NOT YET ALLOCATED'
        CALL ABOR1('ELSIN0TA: GT3BUF NOT ALLOCATED')
      ENDIF

      IF ((NECOAD.GE.1).OR.(NECOTL.GE.1)) THEN
        WRITE(NULOUT,*) ' --- WARNING IN ELSIN0TA --- '
        WRITE(NULOUT,*) 'THE CHOICE FOR THE COUPLING IN TL/AD MODELS ',
     &   'MIGHT NOT BE CONSISTENT WITH LE0COTA=',LE0COTA
      ENDIF

      LLCONF=(NCONF.EQ.401).OR.(NCONF.EQ.501).OR.(NCONF.EQ.601).OR.
     &       (NCONF.EQ.801).OR.(NCONF/100.EQ.1)

      IF (.NOT.LLCONF) THEN
        WRITE(NULOUT,*) 'THE CONFIGURATION ',NCONF,' SHOULD NOT USE ',
     &   'THE ROUTINE ELSIN0TA'
        CALL ABOR1('ELSIN0TA: BAD CONFIGURATION')
      ENDIF

      GT3BUF(:) = 0.

      WRITE(NULOUT,*) ' NSTEP = ',NSTEP,' --- GT3BUF PUT TO ZERO'

      RETURN
      END SUBROUTINE ELSIN0TA
