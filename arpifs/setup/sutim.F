      SUBROUTINE SUTIM(KULOUT)

!**** *SUTIM * - Initialize the common containing real time

!     Purpose.
!     --------
!        Initialisation of the common YOMTIM

!**   Interface.
!     ----------
!        *CALL* *SUTIM(KULOUT)*

!        Explicit arguments :
!        --------------------

!           KULOUT : logical unit for the output

!        Implicit arguments :
!        --------------------
!           common YOMTIM

!     Method.
!     -------
!        Use of the facilities of the CRAY timing functions

!     Externals.
!     ----------
!        CLOCK,DATE,JDATE,SECOND,TIMEF,TREMAIN of the CRAY libraries

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-15
!     ------------------------------------------------------------------

      USE YOMTIM   , ONLY : RSTART   ,RTIMEF

      INTEGER IVALUES(8)
      CHARACTER*10 CLDAT(3)

!     ------------------------------------------------------------------

!*       1. INITIALIZE CLOCKS.
!           ------------------


      RSTART=SECOND()
      RTIMEF=TIMEF()
      RTIMEF=RTIMEF/1000.
      CALL DATE_AND_TIME(CLDAT(1),CLDAT(2),CLDAT(3),IVALUES)

      WRITE(UNIT=KULOUT,FMT='('' ***   Real world time    ***'')')
      WRITE(UNIT=KULOUT,
     & FMT='('' Date : '',I4.4,''-'',I2.2,''-'',I2.2,'' Time : ''
     &      ,I2.2,'':'',I2.2,'':'',I2.2)')
     &      (IVALUES(J),J=1,3),(IVALUES(J),J=5,7)
      WRITE(KULOUT,'(1X,F17.10,'' s since start of run'')')RSTART
      WRITE(KULOUT,'(1X,F17.10,'' s from last call  '')')RTIMEF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUTIM
