SUBROUTINE THINN

!**** SUBROUTINE THINN - CONTROL OF THINNING OF SATELLITE DATA

!          HEIKKI JARVINEN   ECMWF          15/AUG/1995

!*    PURPOSE
!     -------

!        REDUCE THE NUMBER OF SATELLITE REPORTS (TOVS/SATEM-SSMI/SATOB)
!     TO AN AFFORDABLE LEVEL. ADVAR QUALITY CONTROL HAS ALREADY BEEN
!     PERFORMED AT THIS STAGE.

!**   INTERFACE
!     ---------

!     ***CALL*THINN

!        THINN IS CALLED BY SUBROUTINE DECIS

!*    METHOD
!     ------

!*    EXTERNALS
!     ---------

!**   MODIFICATIONS
!     -------------
!     E.Gerard 99-01-15 SSM/I PWC and WSP have their own thinning parameter

!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMSCC   , ONLY : RMIND_TOV,   RFIND_TOV,&
                      &RMIND_SSMI,  RFIND_SSMI_PWC, RFIND_SSMI_WSP,&
                      &RMIND_SATOB, RFIND_SATOB,&
                      &RMIND_SATAM, RFIND_SATAM,&
                      &RMIND_GEO


IMPLICIT NONE


CHARACTER CC*3

!     LOCAL REAL SCALARS
REAL_B :: ZZ


!*
!     ------------------------------------------------------------------

!        1.       INITIALIZE
!                 ----------

!*
!     ------------------------------------------------------------------

!        2.       THINNING OF ACTIVE TOVS DATA
!                 ----------------------------

!*          2.0   INFORM

WRITE(NULOUT,'('' *** THINNING OF TOVS DATA '')')
!*
!           2.1   ENSURE A MINIMUM DISTANCE BETWEEN ANY TOVS (70KM)

ZZ = RMIND_TOV
CALL THITOV(ZZ)
!*
!           2.2   GO DOWN TO THE FINAL 250KM RESOLUTION

ZZ = RFIND_TOV
CALL THITOV(ZZ)
!*
!     ------------------------------------------------------------------

!        3.       THINNING OF ACTIVE GEOS DATA
!                 ----------------------------

!*          3.0   INFORM

WRITE(NULOUT,'('' *** THINNING OF GEOS DATA '')')
!*
!           3.1   ENSURE A MINIMUM DISTANCE BETWEEN ANY GEOS (50KM)

ZZ = RMIND_GEO
CALL THIGEOS(ZZ)
!*
!*
!     ------------------------------------------------------------------

!        4.       THINNING OF ACTIVE SSMI DATA
!                 ----------------------------

!*          4.0   INFORM

WRITE(NULOUT,'('' *** THINNING OF SSMI DATA '')')
!*
!           4.1   ENSURE A MINIMUM DISTANCE BETWEEN ANY SSMI (50KM)
!                 THINNING PERFORMED ON THE REPORT

ZZ = RMIND_SSMI
CC = 'ALL'
CALL THISSM(ZZ,CC)
!*
!           4.2   GO DOWN TO THE FINAL RFIND_SSMI_WSP RESOLUTION FOR WSP
!                 THINNING PERFORMED ON THE DATUM

ZZ = RFIND_SSMI_WSP
CC = 'WSP'
CALL THISSM(ZZ,CC)

!           4.3   GO DOWN TO THE FINAL RFIND_SSMI_PWC RESOLUTION FOR PWC
!                 THINNING PERFORMED ON THE DATUM

ZZ = RFIND_SSMI_PWC
CC = 'PWC'
CALL THISSM(ZZ,CC)

!*
!     ------------------------------------------------------------------

!        5.       THINNING OF ACTIVE SATOB DATA
!                 -----------------------------

!*          5.0   INFORM

WRITE(NULOUT,'('' *** THINNING OF SATOB DATA '')')
!*
!           5.1   ENSURE A MINIMUM DISTANCE BETWEEN ANY SATOB (50KM)

ZZ = RMIND_SATOB
CALL THISAT(ZZ)
!*
!           5.2   GO DOWN TO THE FINAL 250KM RESOLUTION

ZZ = RFIND_SATOB
CALL THISAT(ZZ)

!     ------------------------------------------------------------------

!        6.       THINNING OF ACTIVE SATAM DATA
!                 -----------------------------

!*          6.0   INFORM

WRITE(NULOUT,'('' *** THINNING OF SATAM DATA '')')
!*
!           6.1   ENSURE A MINIMUM DISTANCE BETWEEN ANY SATAM (50KM)

ZZ = RMIND_SATAM
CALL THISAM(ZZ)
!*
!           6.2   GO DOWN TO THE FINAL 125KM RESOLUTION

ZZ = RFIND_SATAM
CALL THISAM(ZZ)

!     ------------------------------------------------------------------

!        7.       RETURN
!                 ------
RETURN
END SUBROUTINE THINN
