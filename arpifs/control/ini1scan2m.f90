      SUBROUTINE INI1SCAN2M(CDCONF,KCONF,
     &                      LDDERR,LD2D,LDVFP,LDHFP,LDJGNR)
!****-------------------------------------------------------------------
!**** *INI1SCAN2M* - Identify what to do in the present call to SCAN2M*
!****-------------------------------------------------------------------
!     Purpose.   
!     --------
!**   Interface.
!     ----------
!        *CALL* *INI1SCAN2M (..)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KCONF  - model configuration
!                              LDDERR -
!                              LD2D -
!                              LDVFP -
!                              LDHFP -
!                              LDJGNR -

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen  *ECMWF*

!     Modifications.
!     --------------
!        Original - 97-05-05

      IMPLICIT LOGICAL(L)

      CHARACTER*9 CDCONF
!     ------------------------------------------------------------------

!*       1.1 INITIAL SETUP



      LDDERR = CDCONF(3:3).NE.'B' .AND. CDCONF(3:3).NE.'D' .AND.
     &         CDCONF(3:3).NE.'P' .AND. CDCONF(3:3).NE.'1'

      LD2D = KCONF/100.EQ.2  .OR. KCONF/10.EQ.12.OR.
     &       KCONF/10 .EQ.32 .OR. KCONF/10.EQ.42.OR.
     &       KCONF/10 .EQ.52 .OR. KCONF/10.EQ.62.OR.
     &       KCONF/10 .EQ.82

      LDVFP =  (CDCONF(5:5).EQ.'B').OR.(CDCONF(5:5).EQ.'H')
     &     .OR.(CDCONF(5:5).EQ.'V').OR.(CDCONF(5:5).EQ.'T')
     &     .OR.(CDCONF(5:5).EQ.'S').OR.(CDCONF(5:5).EQ.'M')
     &     .OR.(CDCONF(5:5).EQ.'Y').OR.(CDCONF(5:5).EQ.'L')

      LDHFP =  (CDCONF(5:5).EQ.'A').OR.(CDCONF(5:5).EQ.'Z')
     &     .OR.(CDCONF(5:5).EQ.'P').OR.(CDCONF(5:5).EQ.'C')
     &     .OR.(CDCONF(5:5).EQ.'X').OR.(CDCONF(5:5).EQ.'E')

      LDJGNR = CDCONF(6:6).EQ.'A' .OR. CDCONF(6:6).EQ.'B' .OR.
     &         CDCONF(6:6).EQ.'G' .OR. CDCONF(6:6).EQ.'W' .OR.
     &         CDCONF(6:6).EQ.'X' .OR. CDCONF(6:6).EQ.'Y' .OR.
     &         CDCONF(6:6).EQ.'Z'
      
      RETURN
      END SUBROUTINE INI1SCAN2M


