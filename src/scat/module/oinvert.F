
      MODULE OINVERT

!       Module parameters passed between main program and invert50

c       main program interface

!       PARAMETERS :
!       NWVCR
!       NBEAM
!       NSBEA
!       NWSOL
        INTEGER, PARAMETER :: nwvcR=36
        INTEGER, PARAMETER :: nbeam=4
        INTEGER, PARAMETER :: nsbea=1
        INTEGER, PARAMETER :: nwsol=4

!       VARIABLES PASSED TO/FROM THE INVERSION ROUTINE:
!       s0
!       Theta
!       Azimuth
!       ka,kb,kc
!       WSpd
!       WDir
!       WDist
!       WDist_ex
!       Waz
!       wfg
!       inclination
!       nWsolval
!       s0_usable
!       s0_mp_bias
!       WVC_Row_50km

      REAL, DIMENSION(NSBEA,NBEAM,NWVCR) :: s0,Theta,Azimuth,ka,kb,kc
      REAL, DIMENSION(NWSOL,NWVCR) :: WSpd, WDir, WDist, WDist_ex
      REAL, DIMENSION(NWVCR) :: Waz,wfg
      INTEGER, DIMENSION(NWVCR) :: nWsolval
      INTEGER, DIMENSION(NSBEA,NBEAM,NWVCR) :: s0_usable
      REAL   , DIMENSION(NSBEA,NBEAM,NWVCR) :: s0_mp_bias
      INTEGER :: WVC_Row_50km

      INTEGER :: KBEGI,KDONE,KSTAT
      REAL    :: DB(NBEAM,NWVCR)=0.0
      LOGICAL :: LS0BIAS=.FALSE.

      END MODULE OINVERT
