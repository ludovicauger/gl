SUBROUTINE SUFPWIDE(YDGEOMETRY)

!**** *SUFPWIDE*  Initialize control of scan2 
!                 related to horizontal post-processing

!     Purpose.
!     -------
!           Initialize. part of the common that controls the
!           multi - tasking and buffer usage in the grid - point
!           calculations under SCAN2MSM/DM.

!     Interface.
!     ---------
!        *CALL*  *SUFPWIDE*

!        Explicit arguments : None
!        ------------------
!        Implicit arguments :
!        ------------------
!        see above "USE MODULE"

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Several multitasking routines (LOCK... and EV... routines).
!        SUSIZBUF,SLCSET

!     Author.
!     ------
!      Ryad EL KHATIB      * METEO-FRANCE *
!      Original  : 99-08-06 from SUSC2

!     Modifications.
!     -------------
!      G.Mozdzynski: 01-12-18 support radiation grid
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib    20-May-2005 NFPWIDE moved to YOMWFPDS
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TCSGLEG
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMMP0   , ONLY : NPRINTLEV, MY_REGION_NS, MY_REGION_EW, LOUTPUT
USE YOMCT0   , ONLY : LALLOPR  
USE YOMLEG   , ONLY : YRCSGLEG
USE EINT_MOD , ONLY : YRFP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IU

LOGICAL :: LLP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "slcset.intfb.h"

!    -------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPWIDE',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGENFPH=>YDDIM%NDGENFPH, NDGENG=>YDDIM%NDGENG, NDGENH=>YDDIM%NDGENH, &
 & NDGENL=>YDDIM%NDGENL, NDGLG=>YDDIM%NDGLG, NDGSAFPH=>YDDIM%NDGSAFPH, &
 & NDGSAG=>YDDIM%NDGSAG, NDGSAH=>YDDIM%NDGSAH, NDGSAL=>YDDIM%NDGSAL, &
 & NDGSUR=>YDDIM%NDGSUR, NDGUNG=>YDDIM%NDGUNG, NDGUXG=>YDDIM%NDGUXG, &
 & NDGUXL=>YDDIM%NDGUXL, NDLON=>YDDIM%NDLON, NDLSUR=>YDDIM%NDLSUR, &
 & NDLUNG=>YDDIM%NDLUNG, NDLUXG=>YDDIM%NDLUXG, NDSUR1=>YDDIM%NDSUR1, &
 & NGPBLKS=>YDDIM%NGPBLKS, NPROMA=>YDDIM%NPROMA, &
 & NGPTOT=>YDGEM%NGPTOT, NLOENG=>YDGEM%NLOENG, &
 & MYFRSTACTLAT=>YDMP%MYFRSTACTLAT, MYLSTACTLAT=>YDMP%MYLSTACTLAT, &
 & NFRSTLAT=>YDMP%NFRSTLAT, NFRSTLOFF=>YDMP%NFRSTLOFF, NLSTLAT=>YDMP%NLSTLAT, &
 & NONL=>YDMP%NONL, NPTRFLOFF=>YDMP%NPTRFLOFF, NPTRFRSTLAT=>YDMP%NPTRFRSTLAT, &
 & NSTA=>YDMP%NSTA)

!     ------------------------------------------------------------------

!*     3. INITIALIZE CONTROL ARRAYS FOR HORIZONTAL INTERPOLATIONS
!         -------------------------------------------------------

!*        3.0   PREPARATIONS  

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

!*        3.1   ALLOCATIONS AND COMPUTATIONS

!     -- Allocate arrays based on YRFP%NSLWIDE and initialised in SLCSET,
!        call SLCSET.
YRFP%CVER='FP'
! YRFP%NSLWIDE is initialised in SUFPWFDS
CALL SLCSET(YDGEOMETRY,YRFP,MY_REGION_NS,MY_REGION_EW,&
 & NDGLG,NDLON,NDGSAG,NDGENG,NDGSAL,NDGENL,NDGSAH,NDGENH,&
 & NDGUXL,NDLUNG,NDLUXG,NDGUNG,NDGUXG,&
 & NDSUR1,NDLSUR,NDGSUR,NGPTOT,&
 & NPTRFLOFF,NFRSTLOFF,MYFRSTACTLAT,MYLSTACTLAT,&
 & NSTA,NONL,NLOENG,NPTRFRSTLAT,NFRSTLAT,NLSTLAT,&
 & YRCSGLEG%RMU,YRCSGLEG%RSQM2)
IF (YRFP%NSLWIDE == 0 .AND. YRFP%NASLB1 /= NPROMA*NGPBLKS) THEN
  YRFP%NASLB1=NPROMA*NGPBLKS
  WRITE(NULOUT,*) '*** YRFP%NASLB1 RESET TO NPROMA*NGPBLKS=',YRFP%NASLB1
ENDIF

NDGSAFPH = MAX(NDGSAG,NDGSAL+NFRSTLOFF-YRFP%NSLWIDE)-NFRSTLOFF
NDGENFPH = MIN(NDGENG,NDGENL+NFRSTLOFF+YRFP%NSLWIDE)-NFRSTLOFF


!*        3.2   PRINTS ON OUTPUT

IF (LOUTPUT) THEN
  IF (NPRINTLEV >= 1) THEN
    WRITE(NULOUT,'('' SUFPWIDE PRINTS OUT'')')
    WRITE(NULOUT,'('' YRFP%NSLWIDE ='',I4)')&
     & YRFP%NSLWIDE  
    WRITE(NULOUT,'(1X,A,I4,A,I4)')&
     & ' NDGSAFPH = ',NDGSAFPH,' NDGENFPH = ',NDGENFPH
  ENDIF
ENDIF

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
! ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUFPWIDE',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPWIDE
