SUBROUTINE RELSPE(KPDG,POCE,PREL,PSPCM)

!**** *RELSPE*

!     PURPOSE.
!     --------

!       This routine calculates a spectral orography from an orography on a
!     gaussian grid.
!       The new orography minimizes a cost function which is not uniform over
!     the globe.

!**   INTERFACE.
!     ----------

!    *CALL* *RELSPE*(KPDG,POCE,PREL,PSPCM)

!       *KPDG*        - Number of grid points
!       *PREL*        - Orography (Input/Output)
!       *POCE*        - Fraction of ocean
!       *PSPCM*       - Threshold used to define ocean on the gaussian grid

!     METHOD.
!     -------

!       A distribution of weights is calculated which takes into account the
!     rotation and stretching over the globe.
!       The function to minimize is the weighted average of the square differenc
!     between the actual (grid point) and the spectrally expanded orography.
!       This routine calls the minimization subroutine *M1GC2* which uses the
!     gradient of the function with respect to the spectral coefficients.

!     EXTERNALS.
!     ----------

!           INIPZ
!           REESPE
!           SIMREL
!           APLM1G
!           SPEREE
!           CHKREL

!     AUTHOR.
!     -------

!         Y. BOUTELOUP and M. DEQUE   1 FEB 91.
!         Modified by R. EL Khatib : 94-03-08 comdeck PTRSPOR
!         Modified by L. Isaksen   : 95-06-06  Reordering of spectral arrays
!         Modified : 95-12-22 M.Hamrud    Change of XREV,XPDS layout
!         98-03-17: R. EL KHATIB : SPREORD
!         Modified by P. Le Moigne : 98-09-29 , minimization parallelized.
!         Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of one dummy argument in 'CALL SPEREESM'.
!         Modified 99-07-21 by D. Giard : diagnostics for modified envelope
!         Modified 99-09-27 by V. Ivanovici : two way diagnostics for modified envelope
!         Modified 99-11-17 by D. Giard : new spectral transforms
!         Modified 00-09-15 by D. Giard : message passing
!         03-04-07: C. Fischer - use control_vector type (phasing for CY26)

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NDGLG    ,NSEFRE   ,NSPEC2
USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV
USE YOMGEM   , ONLY : NLOENG   ,NSTAGP
USE YOMLAP   , ONLY : NSPINDX
USE YOMCLA   , ONLY : LNEWORO3 ,NDIAOR 
USE CONTROL_VECTORS_COMM
USE CONTROL_VECTORS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPDG

!     DUMMY REAL SCALARS
REAL_B :: PSPCM

!     DUMMY ARRAYS
REAL_B :: POCE(KPDG),PREL(KPDG)


!     LOCAL ARRAYS
REAL_B :: ZRNM(NSPEC2)
TYPE(control_vector) :: ZXRNM,ZXSNM

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADR, IBID, ID, IMODE, INDC, INDK, IRZ, ITERMAX, &
            &JI, JK, JSP

!     LOCAL REAL SCALARS
REAL_B :: ZDF1, ZRXMIN, ZSJ, ZF


ID= 1

!     ------------------------------------------------------------------

!*    1. DEFINING THE ACTUAL OROGRAPHY.
!        ------------------------------

INDK=0
DO JK=1,NDGLG
  DO JI=1,NLOENG(JK)
    INDC=INDK+JI
    IADR=JI+NSTAGP(JK)-ID
    XREV(IADR)=PREL(INDC)
  ENDDO
  INDK=INDK+NLOENG(JK)
ENDDO

!     ------------------------------------------------------------------

!*    2. DEFINING THE WEIGHTS
!        --------------------

CALL INIPZ(POCE,PSPCM,KPDG)

!     ------------------------------------------------------------------

!*    3. OPTIMIZING THE SPECTRAL OROGRAPHY
!        ---------------------------------


!     Spectral coefficients

CALL REESPE(1,1,ZRNM,XREV)

!     Reorder from model state form to control variable form
!cf: this is now useless since in control_vector type, the coeff are ordered
! the same way in the state and control vector spaces (zrnm could be cleaned).
! Anyhow, this copy is nothing else than a call cain under camouflage.

!DO JSP=1,NSEFRE
!  XRNM(JSP)=ZRNM(NSPINDX(JSP))
!ENDDO
XRNM(:)=ZRNM(:)

!     Renew grid-point orography
INDK=0
DO JK=1,NDGLG
  DO JI=1,NLOENG(JK)
    INDC=INDK+JI
    IADR=JI+NSTAGP(JK)-ID
    XREV(IADR)=PREL(INDC)
  ENDDO
  INDK=INDK+NLOENG(JK)
ENDDO

!     Compute the usual envelope orography if required

IF (LNEWORO3 .AND. NDIAOR == 2) THEN
  LNEWORO3=.FALSE.

!*    Calculation of the function for the initial argument

  ZF  = _ZERO_
  IBID= 0
  CALL ALLOCATE_CTLVEC(ZXRNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
  CALL ALLOCATE_CTLVEC(ZXSNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
  ZXRNM=XRNM
  ZXSNM=XSNM
  
  CALL SIMREL(IBID,NSEFRE,ZXRNM,ZF,ZXSNM,0)
  
!cf: the simple assignment should be enough, since 923 is monoprocessor,
! but there is a call abort in assign_cv_ar for the (global) case ...
! Anyhow, I keep the simple way, hoping that SIZE(xrnm)==zxrnm%nsizel here.
! The alternative way (via allgather_ctlvec) can be found in aplm1g.
  XRNM=ZXRNM
  XSNM=ZXSNM
  CALL DEALLOCATE_CTLVEC(ZXRNM)
  CALL DEALLOCATE_CTLVEC(ZXSNM)
  
  WRITE(NULOUT,9002 ) ZF
  
!*    Minimisation

  ZRXMIN = 3.E-5_JPRB
  ZDF1   = ZF
  IMODE  = 0
  ITERMAX= 600
  IRZ= 4*NSEFRE + NSEFRE*(NSEFRE+1)/2 + 1000
  IF (IRZ > 1000000 ) IRZ= 6*NSEFRE + 1000
  
  CALL APLM1G(ZF,ZRXMIN,ZDF1,IMODE,ITERMAX,IRZ)
  
!*    Distance between mean and (fitted) initial orographies

  CALL CHKREL(1)

!*    Reorder from model state form to control variable form
!cf: useless with control_vector type

!  DO JSP=1,NSEFRE
!    XRNM(JSP)=ZRNM(NSPINDX(JSP))
!  ENDDO
  XRNM(:)=ZRNM(:)

!*    Renew grid-point orography
  INDK=0
  DO JK=1,NDGLG
    DO JI=1,NLOENG(JK)
      INDC=INDK+JI
      IADR=JI+NSTAGP(JK)-ID
      XREV(IADR)=PREL(INDC)
    ENDDO
    INDK=INDK+NLOENG(JK)
  ENDDO

  LNEWORO3=.TRUE.
ENDIF 

!     Distance between mean and (raw) initial orographies

IF (NDIAOR == 1) CALL CHKREL(1) 

!     Calculation of the function for the initial argument

ZSJ=_ZERO_
IBID=_ZERO_
CALL ALLOCATE_CTLVEC(ZXRNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
CALL ALLOCATE_CTLVEC(ZXSNM, KS3D=0, KS2D=1, KS1D=0, LDMERR=.false., LDTOVS=.false.)
ZXRNM=XRNM
ZXSNM=XSNM
CALL SIMREL(IBID,NSEFRE,ZXRNM,ZSJ,ZXSNM,0)
!cf: see my comment above concerning the ctl_vec to array assignment
XRNM=ZXRNM
XSNM=ZXSNM
CALL DEALLOCATE_CTLVEC(ZXRNM)
CALL DEALLOCATE_CTLVEC(ZXSNM)
WRITE(NULOUT,9001)ZSJ

!     Minimisation

ZRXMIN = 3.E-5_JPRB
ZDF1 = ZSJ
ITERMAX = 600
IRZ=4*NSEFRE+NSEFRE*(NSEFRE+1)/2+1000
IF (IRZ > 1000000) IRZ=6*NSEFRE+1000
IMODE=0
CALL APLM1G(ZSJ,ZRXMIN,ZDF1,IMODE,ITERMAX,IRZ)

!     Return to grid point
!     First reorder from control variable form to model state form
!cf: useless with control_vector type

!CALL SPREORD(1,XRNM,ZRNM,.TRUE.)
ZRNM(:)=XRNM(:)

CALL SPEREE(1,1,ZRNM,XREV)
INDK=0
DO JK=1,NDGLG
  DO JI=1,NLOENG(JK)
    INDC=INDK+JI
    IADR=JI+NSTAGP(JK)-ID
    PREL(INDC)=XREV(IADR)
  ENDDO
  INDK=INDK+NLOENG(JK)
ENDDO

!     Distance between mean and final orographies

IF (NDIAOR >= 1) CALL CHKREL(2)

9001 FORMAT(' INITIAL VALUE ',E12.5)
9002 FORMAT(' INITIAL VALUE FOR STD ENVELOPE ',E12.5)

RETURN
END SUBROUTINE RELSPE
