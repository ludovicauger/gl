SUBROUTINE SUJBSTAT

#ifdef DOC
!**** *SUJBSTAT* - Recompute statistics defining the background constraint Jb

!     Purpose. Update the the error covariance model.
!     --------

!     Interface. CALL SUJBSTAT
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
END SUBROUTINE SUJBSTAT
