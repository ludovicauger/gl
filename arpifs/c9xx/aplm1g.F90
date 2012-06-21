SUBROUTINE APLM1G(PF,PRXMIN,PDF1,KMODE,KNITER,KRZ)

!**** *APLM1G*

!     PURPOSE.
!     --------

!       Interface to the minimisation routine *M1QN3*.

!**   INTERFACE.
!     ----------

!     *CALL* *APLM1G(PF,PRXMIN,PDF1,KMODE,KNITER,KRZ)*

!         *PF*     - Value of the function at the minimum
!         *PRXMIN* - Minimum step (input)
!         *PDF1*   - Magnitude of the first step (input)
!         *KMODE*  - Diagnostic of the minimisation
!         *KNITER* - Maximum number of iterations (input)
!         *KRZ*    - Size of the working array

!     METHOD.
!     -------

!       Initializes additional parameters and calls *M1QN3*.

!     EXTERNALS.
!     ----------

!           M1QN3

!     AUTHOR.
!     -------

!         Y. BOUTELOUP and M. DEQUE   1 FEB 91.
!     Modifications.
!     --------------
!        MODIFIED BY J.N THEPAUT : 93-04-07 (change of algorithm : M1QN3)
!        Modified by R. EL Khatib : 94-03-08 comdeck PTRSPOR
!        Modified by P. Le Moigne : 98-09-29 minimization parallelized.
!        Modified by D. Giard     : 01-11-22 printing unit + misc.


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSEFRE
USE PTRSPOR  , ONLY : XRNM     ,XSNM
USE YOMLUN   , ONLY : NULOUT
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KMODE
INTEGER_M :: KNITER
INTEGER_M :: KRZ

!     DUMMY REAL SCALARS
REAL_B :: PDF1
REAL_B :: PF
REAL_B :: PRXMIN

REAL_B :: ZRZ(KRZ)
INTEGER_M :: IZ(5)

EXTERNAL SIMREL,PRSPL2
EXTERNAL CTONB,CTCAB

TYPE (DISTRIBUTED_VECTOR) :: ZXRNM,ZXSNM
TYPE (DISTRIBUTED_VECTOR) :: ZYBAR,ZSBAR
TYPE (DISTRIBUTED_VECTOR) :: ZDIAG

!     LOCAL INTEGER SCALARS
INTEGER_M :: IMPR, IOUT, ISIM

!     LOCAL REAL SCALARS
REAL_B :: ZEPSR, ZEPSS


!     ------------------------------------------------------------------

IOUT = NULOUT
IMPR = 4
ZEPSR = 1.E-6_JPRB
ZEPSS = 1.E-12_JPRB
ISIM = 2*KNITER
KMODE = 1

CALL ALLOCATE_VECTOR(ZXRNM,NSEFRE)
CALL ALLOCATE_VECTOR(ZXSNM,NSEFRE)
ZXRNM=XRNM
ZXSNM=XSNM

CALL GRTEST(SIMREL,PRSPL2,NSEFRE,ZXRNM,PF,ZXSNM,ZEPSS,10,NULOUT)

CALL ALLOCATE_VECTOR(ZDIAG,NSEFRE)
CALL ALLOCATE_VECTOR(ZYBAR,NSEFRE)
CALL ALLOCATE_VECTOR(ZSBAR,NSEFRE)

CALL M1QN3(SIMREL,PRSPL2,CTONB,CTCAB,NSEFRE,ZXRNM,PF,ZXSNM,PRXMIN &
          &,PDF1,ZEPSR,IMPR,IOUT,KMODE &
          &,KNITER,ISIM,IZ,1,1,ZDIAG,ZYBAR,ZSBAR)

XRNM=ZXRNM
XSNM=ZXSNM

CALL DEALLOCATE_VECTOR(ZDIAG)
CALL DEALLOCATE_VECTOR(ZYBAR)
CALL DEALLOCATE_VECTOR(ZSBAR)
CALL DEALLOCATE_VECTOR(ZXRNM)
CALL DEALLOCATE_VECTOR(ZXSNM)

RETURN
END SUBROUTINE APLM1G
