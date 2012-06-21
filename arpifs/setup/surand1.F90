SUBROUTINE SURAND1

#ifdef DOC

!**** *SURAND1*  - Initialize stochastic physics parameters - part 1

!     Purpose.
!     --------
!           Initialize stochastic physics

!**   Interface.
!     ----------
!        *CALL* *SURAND1

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        COMMON YOMSTOPH

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        R Buizza and L Isaksen - ECMWF - 

!     Modifications.
!     --------------
!        Original : 98-01-01
!        M. Fisher: 99-04-16 Use SETRAN to set the random number seeds
!        J. Barkmeijer:00-11-06 Use LFORCENL to use perturbed tendencies
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

!     ------------------------------------------------------------------
#endif
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LALLOPR, NPRINTLEV
USE YOMGEM   , ONLY : NGPTOT
USE YOMGRB   , ONLY : NENSFNB
USE YOMLUN   , ONLY : NULOUT, NULNAM
USE YOMCST   , ONLY : RDAY
USE YOMSTOPH , ONLY : LSTOPH, NSTOCPHY, NFRSTOPH, AMAGSTOPH,&
 & ADLATSTOPH, ADLONSTOPH, RSTOPHU, RSTOPHV, RSTOPHT,&
 & RSTOPHQ,  LFORCENL, NFORCESTART, NFORCEEND  
USE RANDOM_STREAMS, ONLY : YD_RANDOM_STREAM_STOCHPHYS

IMPLICIT NONE

#include "namstoph.h"

#include "fcttim.h"

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IU

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "posnam.intfb.h"
#include "setran.intfb.h"
#include "surand2.intfb.h"

!*    1. Set default values.
!     ----------------------

!     1.1 Set implicit default values

!     LSTOPH     : logical, if .T. physical tendencies are perturbed
!     NSTOCPHY   : =1 if LSTOPH, otherwise =0
!     NFRSTOPH   : frequency (number of time steps) between two random 
!                  number generation calls
!     AMAGSTOPH  : magnitute of stochastic perturbation: denoting by
!                  p the tendency and by dp the tendency perturbation, then
!                  (1-AMAGSTOPH)<dp/p<(1+AMAGSTOPH)
!     ADLATSTOPH : latitudinal size of the box of grid points with the
!                  same random number (in degrees)
!     ADLONSTOPH : longitudinal size of the box of grid points with the
!                  same random number (in degrees)

IF (LHOOK) CALL DR_HOOK('SURAND1',0,ZHOOK_HANDLE)
LSTOPH=.FALSE.
NSTOCPHY=0
NFRSTOPH=6
AMAGSTOPH=0.5_JPRB
ADLATSTOPH=10._JPRB
ADLONSTOPH=10._JPRB
LFORCENL=.FALSE.
NFORCESTART=0
NFORCEEND=240
!     -----------------------------------------------------------------

IU = NULOUT

!*    2. Read Namelist
!     ----------------

CALL POSNAM(NULNAM,'NAMSTOPH')
READ(NULNAM,NAMSTOPH)

WRITE(NULOUT,'('' >> Sub SURAND1 ,,'')')
WRITE(NULOUT,'(&
 & '' Logical to control stochastic physics, LSTOPH='',L1)') LSTOPH  

!     Check that ADLONSTOPH>0 and ADLATSTOPH>0

IF((ADLONSTOPH <= 0.0_JPRB).OR.(ADLATSTOPH <= 0.0_JPRB)) THEN
  CALL ABOR1('SURAND1: ADLONSTOPH or ADLATSTOPH le 0')
ENDIF

!     2.1  If LSTOPH=.T. then allocate and seed

LLP = NPRINTLEV >= 1.OR. LALLOPR

IF (LSTOPH) THEN

  NSTOCPHY=1

  WRITE(NULOUT,'('' >> Setup for stochastic physics '')')
  WRITE(NULOUT,'('' Variables in common YOMSTOPH'')')
  WRITE(NULOUT,'('' Frequency of random generation NFRSTOPH ='',&
   & I10)')  NFRSTOPH  
  WRITE(NULOUT,'(&
   & '' Magnitude of stochastic pertubation AMAGSTOPH ='',E12.5)')&
   & AMAGSTOPH  
  WRITE(NULOUT,'('' Box size in lat (deg) ADLATSTOPH ='',E12.5)') ADLATSTOPH
  WRITE(NULOUT,'('' Box size in long (deg) ADLONSTOPH='',E12.5)') ADLONSTOPH

!*    2.1.1  Allocate 
!     ---------------

  ALLOCATE(RSTOPHU(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHU  ',SIZE(RSTOPHU  ),SHAPE(RSTOPHU  )
  ALLOCATE(RSTOPHV(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHV  ',SIZE(RSTOPHV  ),SHAPE(RSTOPHV  )
  ALLOCATE(RSTOPHT(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHT  ',SIZE(RSTOPHT  ),SHAPE(RSTOPHT  )
  ALLOCATE(RSTOPHQ(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHQ  ',SIZE(RSTOPHQ  ),SHAPE(RSTOPHQ  )

!*    2.1.2  Seed for random number generation
!       Generate a unique number from the date and the ensemble member
!       number (NENSFNB from yomgrb.h)
!     ----------------------------------------

  CALL SETRAN (NENSFNB,YD_RANDOM_STREAM_STOCHPHYS)

!       Generate first set of random numbers

  CALL SURAND2
ELSE
  ALLOCATE(RSTOPHU(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHU  ',SIZE(RSTOPHU  ),SHAPE(RSTOPHU  )
  ALLOCATE(RSTOPHV(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHV  ',SIZE(RSTOPHV  ),SHAPE(RSTOPHV  )
  ALLOCATE(RSTOPHT(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHT  ',SIZE(RSTOPHT  ),SHAPE(RSTOPHT  )
  ALLOCATE(RSTOPHQ(NGPTOT))
  IF(LLP)WRITE(IU,9) 'RSTOPHQ  ',SIZE(RSTOPHQ  ),SHAPE(RSTOPHQ  )
ENDIF

IF (LFORCENL) WRITE(NULOUT,'('' >> add perturbation to model tendencies '')')

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SURAND1',1,ZHOOK_HANDLE)
END SUBROUTINE SURAND1
