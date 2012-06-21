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
!        Modified by Y. Tremollet : 02-??-?? control_vectors used (CF)
!        Modified by C. Fischer   : 03-04-02 added ks1d as optional arg


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSEFRE
USE PTRSPOR  , ONLY : XRNM     ,XSNM
USE YOMLUN   , ONLY : NULOUT
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS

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

TYPE(control_vector) :: ZXRNM,ZXSNM
TYPE(control_vector) :: ZYBAR,ZSBAR
TYPE(control_vector) :: ZDIAG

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

CALL ALLOCATE_CTLVEC(ZXRNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
CALL ALLOCATE_CTLVEC(ZXSNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
ZXRNM=XRNM
ZXSNM=XSNM

CALL GRTEST(SIMREL,PRSPL2,ZXRNM,ZEPSS,10,NULOUT)

CALL ALLOCATE_CTLVEC(ZDIAG, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
CALL ALLOCATE_CTLVEC(ZYBAR, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
CALL ALLOCATE_CTLVEC(ZSBAR, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)

CALL M1QN3(SIMREL,PRSPL2,CTONB,CTCAB,NSEFRE,ZXRNM,PF,ZXSNM,PRXMIN &
          &,PDF1,ZEPSR,IMPR,IOUT,KMODE &
          &,KNITER,ISIM,IZ,1,1,ZDIAG,ZYBAR,ZSBAR)

CALL ALLGATHER_CTLVEC(ZXRNM, XRNM)
CALL ALLGATHER_CTLVEC(ZXSNM, XSNM)

CALL DEALLOCATE_CTLVEC(ZDIAG)
CALL DEALLOCATE_CTLVEC(ZYBAR)
CALL DEALLOCATE_CTLVEC(ZSBAR)
CALL DEALLOCATE_CTLVEC(ZXRNM)
CALL DEALLOCATE_CTLVEC(ZXSNM)

RETURN
END SUBROUTINE APLM1G
