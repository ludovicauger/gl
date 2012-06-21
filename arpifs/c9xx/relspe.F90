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

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LMESSP
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NDGL     ,NSEFRE   ,NSPEC2
USE PTRSPOR  , ONLY : XRNM     ,XSNM     ,XREV
USE YOMGEM   , ONLY : NLOEN    ,NSTAGP
USE YOMLAP   , ONLY : NSPINDX
USE YOMCLA   , ONLY : LNEWORO3 ,NDIAOR 
USE YOM_DISTRIBUTED_VECTORS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KPDG

!     DUMMY REAL SCALARS
REAL_B :: PSPCM

!     DUMMY ARRAYS
REAL_B :: POCE(KPDG),PREL(KPDG)


!     LOCAL ARRAYS
REAL_B :: ZRNM(NSPEC2)
TYPE (DISTRIBUTED_VECTOR) :: ZXRNM,ZXSNM

!     LOCAL INTEGER SCALARS
INTEGER_M :: IADR, IBID, ID, IMODE, INDC, INDK, IRZ, ITERMAX, &
            &JI, JK, JSP

!     LOCAL REAL SCALARS
REAL_B :: ZDF1, ZRXMIN, ZSJ, ZF


IF (LMESSP) THEN
  ID= 1
ELSE
  ID= 0
ENDIF

!     ------------------------------------------------------------------

!*    1. DEFINING THE ACTUAL OROGRAPHY.
!        ------------------------------

INDK=0
DO JK=1,NDGL
  DO JI=1,NLOEN(JK)
    INDC=INDK+JI
    IADR=JI+NSTAGP(JK)-ID
    XREV(IADR)=PREL(INDC)
  ENDDO
  INDK=INDK+NLOEN(JK)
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

DO JSP=1,NSEFRE
  XRNM(JSP)=ZRNM(NSPINDX(JSP))
ENDDO

!     Renew grid-point orography
INDK=0
DO JK=1,NDGL
  DO JI=1,NLOEN(JK)
    INDC=INDK+JI
    IADR=JI+NSTAGP(JK)-ID
    XREV(IADR)=PREL(INDC)
  ENDDO
  INDK=INDK+NLOEN(JK)
ENDDO

!     Compute the usual envelope orography if required

IF (LNEWORO3 .AND. NDIAOR == 2) THEN
  LNEWORO3=.FALSE.

!*    Calculation of the function for the initial argument

  ZF  = _ZERO_
  IBID= 0
  CALL ALLOCATE_VECTOR(ZXRNM,NSEFRE)
  CALL ALLOCATE_VECTOR(ZXSNM,NSEFRE)
  ZXRNM%LOCAL(:)=XRNM(ZXRNM%LOCAL_START:ZXRNM%LOCAL_END)
  ZXSNM%LOCAL(:)=XSNM(ZXSNM%LOCAL_START:ZXSNM%LOCAL_END)
  
  CALL SIMREL(IBID,NSEFRE,ZXRNM,ZF,ZXSNM,0)
  
  XRNM(:)=ZXRNM
  XSNM(:)=ZXSNM
  CALL DEALLOCATE_VECTOR(ZXRNM)
  CALL DEALLOCATE_VECTOR(ZXSNM)
  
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

  DO JSP=1,NSEFRE
    XRNM(JSP)=ZRNM(NSPINDX(JSP))
  ENDDO

!*    Renew grid-point orography
  INDK=0
  DO JK=1,NDGL
    DO JI=1,NLOEN(JK)
      INDC=INDK+JI
      IADR=JI+NSTAGP(JK)-ID
      XREV(IADR)=PREL(INDC)
    ENDDO
    INDK=INDK+NLOEN(JK)
  ENDDO

  LNEWORO3=.TRUE.
ENDIF 

!     Distance between mean and (raw) initial orographies

IF (NDIAOR == 1) CALL CHKREL(1) 

!     Calculation of the function for the initial argument

ZSJ=_ZERO_
IBID=_ZERO_
CALL ALLOCATE_VECTOR(ZXRNM,NSEFRE)
CALL ALLOCATE_VECTOR(ZXSNM,NSEFRE)
ZXRNM%LOCAL(:)=XRNM(ZXRNM%LOCAL_START:ZXRNM%LOCAL_END)
ZXSNM%LOCAL(:)=XSNM(ZXSNM%LOCAL_START:ZXSNM%LOCAL_END)
CALL SIMREL(IBID,NSEFRE,ZXRNM,ZSJ,ZXSNM,0)
XRNM(:)=ZXRNM
XSNM(:)=ZXSNM
CALL DEALLOCATE_VECTOR(ZXRNM)
CALL DEALLOCATE_VECTOR(ZXSNM)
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

CALL SPREORD(1,XRNM,ZRNM,.TRUE.)

CALL SPEREE(1,1,ZRNM,XREV)
INDK=0
DO JK=1,NDGL
  DO JI=1,NLOEN(JK)
    INDC=INDK+JI
    IADR=JI+NSTAGP(JK)-ID
    PREL(INDC)=XREV(IADR)
  ENDDO
  INDK=INDK+NLOEN(JK)
ENDDO

!     Distance between mean and final orographies

IF (NDIAOR >= 1) CALL CHKREL(2)

9001 FORMAT(' INITIAL VALUE ',E12.5)
9002 FORMAT(' INITIAL VALUE FOR STD ENVELOPE ',E12.5)

RETURN
END SUBROUTINE RELSPE
