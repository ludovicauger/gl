SUBROUTINE SUALSCRE

!**** *SUALSCRE* - Allocate the OBS. RELATED arrays

!     Purpose.
!     -------
!           Allocation of the tables for observation screening

!**   Interface.
!**   ---------
!**         SUALSCRE is called from routine SCREEN

!     Author: HEIKKI JARVINEN
!     Date  : 95-10-18

!     Modifications
!     -------------
!     M.Hamrud 98-06-04 Suppress prints
!     E.Holm 2000-10-09 Use maximum variable number NVNUMAX for
!                       dimensioning NDOBVA, NDEPEX, and NDEPNE

!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPRINTLEV,LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE YOMSCREE , ONLY : NRDBRR   ,NRDBRD   ,NREVTOT  ,NDEVTOT  ,&
            &NDOBVA   ,NDEPEX   ,NDEPNE
USE YOMLEVSE , ONLY : NSTDPL   ,NLLNVA   ,NLLNDA   ,NVCOUN   ,&
            &NVPOIN   ,RSTDPL   ,GVDIST
USE YOMVNMB  , ONLY : NVNUMAX


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IU

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLP



!     ------------------------------------------------------------------

!*          1.   LEVEL SELECTION TABLES AND COUNTERS
!                -----------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

IF(LLP)WRITE(IU,'('' SUALSCRE PRINTOUTS '')')

ALLOCATE(NVCOUN(NSTDPL,NLLNVA))
IF(LLP)WRITE(IU,9990) 'NVCOUN   ',SIZE(NVCOUN   ),SHAPE(NVCOUN   )

ALLOCATE(NVPOIN(NSTDPL,NLLNVA,NLLNDA,4))
IF(LLP)WRITE(IU,9990) 'NVPOIN   ',SIZE(NVPOIN   ),SHAPE(NVPOIN   )

ALLOCATE(GVDIST(NSTDPL,NLLNVA,NLLNDA))
IF(LLP)WRITE(IU,9990) 'GVDIST   ',SIZE(GVDIST   ),SHAPE(GVDIST   )

ALLOCATE(RSTDPL(NSTDPL))
IF(LLP)WRITE(IU,9990) 'RSTDPL   ',SIZE(RSTDPL   ),SHAPE(RSTDPL   )

!     ------------------------------------------------------------------

!*          2.   TABLES FOR SCREENING STATISTICS
!                -------------------------------

ALLOCATE(NRDBRR(10,5))
IF(LLP)WRITE(IU,9990) 'NRDBRR   ',SIZE(NRDBRR   ),SHAPE(NRDBRR   )

ALLOCATE(NRDBRD(10,5))
IF(LLP)WRITE(IU,9990) 'NRDBRD   ',SIZE(NRDBRD   ),SHAPE(NRDBRD   )

ALLOCATE(NREVTOT(10,32))
IF(LLP)WRITE(IU,9990) 'NREVTOT  ',SIZE(NREVTOT  ),SHAPE(NREVTOT  )

ALLOCATE(NDEVTOT(10,32))
IF(LLP)WRITE(IU,9990) 'NDEVTOT  ',SIZE(NDEVTOT  ),SHAPE(NDEVTOT  )

ALLOCATE(NDOBVA(10,NVNUMAX))
IF(LLP)WRITE(IU,9990) 'NDOBVA   ',SIZE(NDOBVA   ),SHAPE(NDOBVA   )

ALLOCATE(NDEPEX(10,NVNUMAX))
IF(LLP)WRITE(IU,9990) 'NDEPEX   ',SIZE(NDEPEX   ),SHAPE(NDEPEX   )

ALLOCATE(NDEPNE(10,NVNUMAX))
IF(LLP)WRITE(IU,9990) 'NDEPNE   ',SIZE(NDEPNE   ),SHAPE(NDEPNE   )

!     ------------------------------------------------------------------

!*          3.   RETURN
!                ------

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
RETURN
END SUBROUTINE SUALSCRE
