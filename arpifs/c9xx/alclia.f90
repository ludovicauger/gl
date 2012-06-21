SUBROUTINE ALCLIA

!     PURPOSE.
!     --------

!       This routine allocates space for *INCLIA*

!**   INTERFACE.
!     ----------

!     CALL ALCLIA

!     METHOD.
!     -------

!       The working space is shared and pointers are calculated.

!     EXTERNALS.
!     ----------


!     AUTHORS.
!     --------

!        M. DEQUE  1 FEB 91.
!     Modified by R. EL Khatib : 94-03-08 comdeck PTRSPOR
!     Modified : 95-12-22 M.Hamrud    Change of XREV,XPDS layout
!     Modified : 99-06-22 P.Marguinaud,Y.Moudden modified envelope 
!     Modified : 99-07-21 D. Giard  Add diagnostic array 

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NPRINTLEV,LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NSEFRE   ,NSMAX
USE YOMGEM   , ONLY : NBDYSZ
USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV     ,XPDS     ,&
           &XENM     ,XPDE     ,XDIA


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IU

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLP


!     ------------------------------------------------------------------
!*
!     1. PROCESSING.
!        -----------

LLP = NPRINTLEV >= 1 .OR. LALLOPR
IU = NULOUT

ALLOCATE(XRNM(NSEFRE))
ALLOCATE(XSNM(NSEFRE))
ALLOCATE(XREV(NBDYSZ))
ALLOCATE(XPDS(NBDYSZ))
ALLOCATE(XENM(NSEFRE))
ALLOCATE(XPDE(NSEFRE))
ALLOCATE(XDIA(0:NSMAX))

IF(LLP) WRITE(IU,9) 'XRNM      ',SIZE(XRNM     ),SHAPE(XRNM     )
IF(LLP) WRITE(IU,9) 'XSNM      ',SIZE(XSNM     ),SHAPE(XSNM     )
IF(LLP) WRITE(IU,9) 'XREV      ',SIZE(XREV     ),SHAPE(XREV     )
IF(LLP) WRITE(IU,9) 'XPDS      ',SIZE(XPDS     ),SHAPE(XPDS     )
IF(LLP) WRITE(IU,9) 'XENM      ',SIZE(XENM     ),SHAPE(XENM     )
IF(LLP) WRITE(IU,9) 'XPDE      ',SIZE(XPDE     ),SHAPE(XPDE     )
IF(LLP) WRITE(IU,9) 'XDIA      ',SIZE(XDIA     ),SHAPE(XDIA     )

9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE ALCLIA
