SUBROUTINE SUENSDIM

  !**** *SUENSDIM*

  !     Purpose. Set up the ensemble size and covariance model
  !     --------

  !     Interface. CALL SUENSDIM
  !     ----------
  !  
  !     Author.
  !      -------
  !      Yann Michel, METEO-FRANCE/CNRM/GMAP, 12th June 2018
  !
  !   Modifications.
  !   --------------
  !     ------------------------------------------------------------------
  USE PARKIND1  ,ONLY : JPIM     ,JPRB
  USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
  USE YOMLUN   , ONLY : NULOUT, NULNAM
  USE YOMENSCOV
  !     ------------------------------------------------------------------
  IMPLICIT NONE
  !     ------------------------------------------------------------------
  CHARACTER(LEN=100) :: CLFILE
  REAL(KIND=JPRB) :: ZHOOK_HANDLE  
  !-----------------------------------------------------------------------
#include "posnam.intfb.h"
#include "namenscov.nam.h"
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('SUENSDIM',0,ZHOOK_HANDLE)
  !     ------------------------------------------------------------------
  !* [1] Parameters and namelist
  !     ------------------------------------------------------------------
  WRITE(NULOUT,*)' SUENSDIM::  Parameters and namelist'
  !* Set up debug flags
  LAPPLY_LOC_VERT=.TRUE.
  LAPPLY_LOC_HORZ=.TRUE.
  LENSPERT2ONE=.FALSE.
  !* Set up loc flags
  LGPLOC=.FALSE.
  LSPLOC=.TRUE.
  LUVLOC=.TRUE.
  !* Setup length-scales
  HORZ_LOC=100.0_JPRB
  VERT_LOC=0.25_JPRB
  !* Setup weights
  ENS_WEIGHT=0.0_JPRB
  STC_WEIGHT=1.0_JPRB
  !* Setup lagged
  NENS=1
  NLAGGED=1
  !* Namelist
  CALL POSNAM(NULNAM,'NAMENSCOV')
  READ(NULNAM,NAMENSCOV)
  !     ------------------------------------------------------------------
  IF (LHOOK) CALL DR_HOOK('SUENSDIM',1,ZHOOK_HANDLE)
  !     ------------------------------------------------------------------
END SUBROUTINE SUENSDIM
