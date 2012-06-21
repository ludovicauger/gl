      subroutine sumpi


      USE YOMMPI   , ONLY : MINTET   ,MREALT   ,MLOGIT   ,MCHART

#ifdef DOC

!**** *SUMPI* - Set up constant used during message passing communication

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *sumpi

!        Explicit arguments :  NONE
!        --------------------

!        Implicit arguments :  NONE
!        --------------------
!     Method.
!     -------

!     Externals.
!     ----------
!         NONE

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Lars Isaksen *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-03-15
      ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL (L)

!     ------------------------------------------------------------------

!*       1.    Define MPI type identifiers
!              ----------------------------------------

      mintet = 1
      mrealt = 2
      mlogit = 3
      mchart = 4

      end
