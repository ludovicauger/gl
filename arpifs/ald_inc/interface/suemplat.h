SUBROUTINE SUEMPLAT(KMEDIAP,KRESTM,KDGSA,KDGL,KPROCA,KMYSETA,&
                  &KFRSTLAT,KLSTLAT,KFRSTLOFF,&
                  &KPTRFRSTLAT,KPTRLSTLAT,KPTRFLOFF,&
                  &KULTPP,KPROCL,KPTRLS,LDSPLIT,LDSPLITLAT)

!**** *SUEMPLAT * - Routine to initialize parallel environment

!     Purpose.
!     --------


!**   Interface.
!     ----------
!        *CALL* *SUEMPLAT *

!     Explicit arguments - input :
!     --------------------
!                          KDGSA      -first latitude (grid-space)
!                          KDGL       -last  latitude
!                          KPROCA     -number of processors in A direction
!                          KMYSETA    -process number in A direction
!                          LDSPLIT    -true for latitudes shared between sets

!     Explicit arguments - output:
!     --------------------
!                          KMEDIAP    -mean number of grid points per PE
!                          KRESTM     -number of PEs with one extra point
!                          KFRSTLAT   -first latitude row on processor
!                          KLSTLAT    -last  latitude row on processor
!                          KFRSTLOFF  -offset for first latitude in set
!                          KPTRFRSTLAT-pointer to first latitude
!                          KPTRLSTLAT -pointer to last  latitude
!                          KPTRFLOFF  -offset for pointer to first latitude
!                          KULTPP     -number of latitudes in process
!                                      (in Fourier space)
!                          KPROCL     -process responsible for latitude
!                                      (in Fourier space)
!                          KPTRLS     -pointer to first global latitude
!                                      of process (in Fourier space)
!                          LDSPLITLAT -true for latitudes which are split

!        Implicit arguments :
!        --------------------


!     Method.
!     -------
!        See documentation

!     Externals.   NONE.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!        David Dent:97-06-02 parameters KFRSTLAT etc added
!        JF. Estrade:97-11-13 Adaptation to ALADIN case
!        J.Boutahar: 98-07-06  phasing with CY19
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPRINTLEV,LOUTPUT  ,LELAM
USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGSAG   ,NDGUXG
USE YOMGEM   , ONLY : NLOENG
USE YOMLUN   , ONLY : NULOUT   ,NULNAM


IMPLICIT NONE

#include "nempar.h"

INTEGER_M         :: KMEDIAP
INTEGER_M         :: KRESTM
INTEGER_M         :: KDGSA
INTEGER_M         :: KDGL
INTEGER_M         :: KPROCA
INTEGER_M         :: KMYSETA
INTEGER_M         :: KFRSTLAT(:)
INTEGER_M         :: KLSTLAT(:)
INTEGER_M         :: KFRSTLOFF
INTEGER_M         :: KPTRFRSTLAT(:)
INTEGER_M         :: KPTRLSTLAT(:)
INTEGER_M         :: KPTRFLOFF
INTEGER_M         :: KULTPP(:)
INTEGER_M         :: KPROCL(NDGSA:)
INTEGER_M         :: KPTRLS(:)
LOGICAL         :: LDSPLIT
LOGICAL         :: LDSPLITLAT(:)
END SUBROUTINE SUEMPLAT
