SUBROUTINE SUJBWRIT

#ifdef DOC
!**** *SUJBWRIT* - Write out files defining the background constraint Jb

!     Purpose. Speed up the error covariance model setup.
!     --------

!     Interface. CALL SUJBWRIT
!     ----------

!     Implicit arguments : common YOMJG and related files.
!     --------------------

!     Method.
!     -------

!     Externals: see below.
!     ----------

!     Author : Francois Bouttier *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     96-02-07 F.Bouttier : write original
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

IMPLICIT NONE

!     -----------------------------------------------------------------

RETURN
END SUBROUTINE SUJBWRIT
