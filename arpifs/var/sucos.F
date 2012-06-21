      SUBROUTINE SUCOS

!**** *SUCOS*   - Routine to initialize cost functions

!     Purpose.
!     --------
!           Initialize cost functions (jc, jg, jo and ref. j)
!**   Interface.
!     ----------
!        *CALL* *SUCOS

!     Externals.
!     ----------
!        SUJC - INITIALISE JC
!        SUJG - INITIALISE JG
!        SUJO - INITIALISE JO
!        SUJR - INITIALISE JR
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!        Modified by D. Vasiljevic : 90-11-15
!        Modified by W. Heckley    : 91-09-17
!        Modified by L. Labbe      : 93-04-15 - Jref for S.W.
!        Modified by L. Isaksen    : 96-04-04 - SUCOSJG --> SUCOSJB
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NCONF    ,LSIMOB
      USE YOMJG    , ONLY : LBEQLTL
      USE YOMVRTL  , ONLY : LTLINT

      IMPLICIT LOGICAL(L)
!      -----------------------------------------------------------

!*       1.    SETUP OF JC
      IF(NCONF/100.EQ.1) CALL SUJC
!*       2.    SETUP OF JB
      IF(NCONF/100.NE.7 .AND.
     &   .NOT.LSIMOB .AND. .NOT.(LBEQLTL.AND.LTLINT)) CALL SUCOSJB
!*       3.    SETUP OF JO
      IF(.NOT.LSIMOB)    CALL SUJO
!*       4.    SETUP OF SPECTRAL OBS J
      IF(LSIMOB)THEN
        IF(NCONF.EQ.821)THEN
          CALL SUJR2
        ELSE
          CALL SUJR
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUCOS
