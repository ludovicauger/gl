SUBROUTINE CNT01S
USE PARKIND1  ,ONLY : JPIM     ,JPRB

#ifdef DOC

!**** *CNT01S*  - Routine which controls the job at level 0.

!     Purpose.
!     --------
!          Controls the job at level 0, the lowest level.

!***  Interface.
!     ----------
!        *CALL* *CNT01S

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        *SU0YOM1S
!        *CNT21S

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the 1D surface model

!     Author.
!     -------
!        Pedro Viterbo and Jean-Francois Mahfouf  *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-03-01
!        Bart vd Hurk (KNMI): Writing of restart file
!        P. Viterbo   26-04-2005 Inclusion in surf library

#endif

!*       1.    Initialize values in modules.

!CALL SU0YOM1S


!*       2.    Proceed with the work.

!CALL CNT31S

!*       3.    Close datafiles.

!CALL CNTEND

END SUBROUTINE CNT01S
