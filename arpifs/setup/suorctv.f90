      SUBROUTINE SUORCTV

!**** *SUORCTV* - Initialization of orography as control variable

!     Purpose.
!     --------
!          Set up GCS/OROG,OROGL,OROGM arrays in order to use orography
!          as a control variable in TL model

!**   Interface
!     ---------
!     *CALL* *SUORCTV

!       Explicit arguments :
!       --------------------
!            None

!       Implicit arguments :
!       --------------------
!               YOMGC : GCS/OROG,OROGL,OROGM
!               YOMSP : SPA2/SPOR

!     Method
!     ------
!       Uses SUOROG(..)

!     Externals
!     ---------

!       SUOROG: INIT GP OROG

!     Reference
!     ---------

!     Author
!     ------
!       Laurent Labbe *DMN/CNRM/GMAP*

!     Modifications
!     -------------
!       Original : 92-12-17



      USE YOMSP    , ONLY : SPOR

      IMPLICIT LOGICAL(L)

!*      1. Initialization of grid point orography


      CALL SUOROG(SPOR,.FALSE.)

      RETURN
      END SUBROUTINE SUORCTV
