      SUBROUTINE CHAVARINAD

!**** *CHAVARINAD*    - Change of Variable

!     PURPOSE.
!     --------

!        Change variable :
!              NCNTVAR = 1 : identity
!              NCNTVAR = 2 : X ==> V((X-Xg)/SIGMAg)

!**   INTERFACE.
!     ----------

!        *CALL* *CHAVARINAD*

!        INPUT: SPA3,SPA2 of YOMSP

!        OUTPUT: SPA3 and SPA2 of YOMSP

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!           CVAR2INAD

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        J.N.THEPAUT and P.COURTIER   *ECMWF*

!     MODIFICATIONS.
!     --------------

!        Bill Heckley 22:09:92 Additional choice of control variable
!        M.Hamrud     15:12:95 Remove NCNTVAR=3
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCNTVAR

      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*    1.    CHANGE VARIABLE.
!           ----------------

      IF      (NCNTVAR.EQ.1)THEN
!       DO NOTHING      
      ELSEIF (NCNTVAR.EQ.2)THEN
        CALL CVAR2INAD
      ELSE
        CALL ABOR1(' BAD LUCK, ERROR NCNTVAR IN CHAVARINAD')
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE CHAVARINAD
