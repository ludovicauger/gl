      SUBROUTINE SUTRAJ

!**** *SUTRAJ*  - Compute the trajectory for the Kalman Filter

!     Purpose.
!     --------
!           Define the EKF dynamics

!**   Interface.
!     ----------
!        *CALL* *SUTRAJ

!     Explicit arguments :
!     --------------------
!        None

!     Implicit arguments :
!     --------------------
!        YOMCT0,1,2,YOMDYN...
!        initial state in VBZG (YOMCVA)

!     Method.
!     -------
!        call CNT3 with forced trajectory write-up

!     Externals.
!     ----------
!        CAIN,CNT3,CAININ

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-09-10 Francois Bouttier
!     ------------------------------------------------------------------

      USE YOMCT1   , ONLY : N1HIS
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCVA   , ONLY : NVADIM   ,VBZG
      USE YOMCAIN  , ONLY : CAIN     ,CAININ

      IMPLICIT LOGICAL(L)

!*    1. Initializations.
!        ----------------

      WRITE(NULOUT,*) 'COMPUTING THE TRAJECTORY FOR THE EKF...'
!      force history write-up switch to 1 (YOMCT1)
      N1HIS=1
      CALL SU2YOM
      CALL CAIN (VBZG)

!*    2. Build trajectory
!        ----------------

      CALL CNT3

!*    3. Save forecast in VBZG
!        ---------------------

      WRITE(NULOUT,*) 'FORECAST OF THE TRAJECTORY OK.'
      CALL CAININ (VBZG)
!       force history write-up switch to 0 (YOMCT1)
      N1HIS=0

      RETURN
      END SUBROUTINE SUTRAJ
