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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NSEFRE
USE PTRSPOR  , ONLY : XRNM     ,XSNM
USE YOMLUN   , ONLY : NULOUT
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS

IMPLICIT NONE

REAL(KIND=JPRB)                  :: PF ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PRXMIN ! UNDETERMINED INTENT
REAL(KIND=JPRB)                  :: PDF1 ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KMODE ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KNITER ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KRZ ! Argument NOT used
INTEGER(KIND=JPIM) :: IZ(5)

EXTERNAL SIMREL,PRSPL2
EXTERNAL CTONB,CTCAB

TYPE(control_vector) :: YL_ZXRNM,YL_ZXSNM
TYPE(control_vector) :: YL_ZYBAR,YL_ZSBAR
TYPE(control_vector) :: YL_ZDIAG

INTEGER(KIND=JPIM) :: IMPR, IOUT, ISIM

REAL(KIND=JPRB) :: ZEPSR, ZEPSS
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "grtest.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('APLM1G',0,ZHOOK_HANDLE)
IOUT = NULOUT
IMPR = 4
ZEPSR = 1.E-6_JPRB
ZEPSS = 1.E-12_JPRB
ISIM = 2*KNITER
KMODE = 1

CALL ALLOCATE_CTLVEC(YL_ZXRNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
CALL ALLOCATE_CTLVEC(YL_ZXSNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
YL_ZXRNM=XRNM
YL_ZXSNM=XSNM

CALL GRTEST(SIMREL,PRSPL2,YL_ZXRNM,ZEPSS,10,NULOUT)

CALL ALLOCATE_CTLVEC(YL_ZDIAG, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
CALL ALLOCATE_CTLVEC(YL_ZYBAR, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
CALL ALLOCATE_CTLVEC(YL_ZSBAR, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)

CALL M1QN3(SIMREL,PRSPL2,CTONB,CTCAB,NSEFRE,YL_ZXRNM,PF,YL_ZXSNM,PRXMIN,&
 & PDF1,ZEPSR,IMPR,IOUT,KMODE,&
 & KNITER,ISIM,IZ,1,1,YL_ZDIAG,YL_ZYBAR,YL_ZSBAR)  

CALL ALLGATHER_CTLVEC(YL_ZXRNM, XRNM)
CALL ALLGATHER_CTLVEC(YL_ZXSNM, XSNM)

CALL DEALLOCATE_CTLVEC(YL_ZDIAG)
CALL DEALLOCATE_CTLVEC(YL_ZYBAR)
CALL DEALLOCATE_CTLVEC(YL_ZSBAR)
CALL DEALLOCATE_CTLVEC(YL_ZXRNM)
CALL DEALLOCATE_CTLVEC(YL_ZXSNM)

IF (LHOOK) CALL DR_HOOK('APLM1G',1,ZHOOK_HANDLE)
END SUBROUTINE APLM1G
