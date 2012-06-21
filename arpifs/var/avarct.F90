SUBROUTINE AVARCT(KEVENT)

!**** *AVARCT*  - reads in the inputs for AVARCT job , computes the
! the departure between the trajectory and reference correction of the avarc event.

!     Purpose.
!     --------
!     variational assimilation of corrections 

!**   Interface.
!     ----------
!        *CALL* *AVARCT(KEVENT)
!                KEVENT : the number of the correction event/slot


!        Implicit arguments :      The state variables of the model
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Symposium II Project

!     Author.
!     -------
!        Radmila Brozkova  *RC LACE*

!     Modifications.
!     --------------
!        Original : 01-11-29
!        C. Fischer:03-09-30 introduce GFL in call to suspec
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT3   , ONLY : NSTEP
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NSPEC2   ,NFLSUR   ,NFD2D   ,NS3D , NFLEVL,&
                      NUMP     ,NSMAX    ,NFPASS  ,NS2D
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT     ,SPQ  ,SPSP
USE YOMMP    , ONLY : MYSETB   ,NBSETSP  ,NPSP
USE YOMJR    , ONLY : ATRASP   ,ATRAVOR  ,ATRADIV ,ATRAT, ATRAQ 
USE YOM_YGFL , ONLY : YGFL     ,YQ


IMPLICIT NONE

INTEGER_M :: KEVENT                                 

! arrays to read the reference file
REAL_B :: ZCPOR(NSPEC2)       , ZCSP (NSPEC2)
REAL_B :: ZCVOR(NFLSUR,NSPEC2), ZCDIV(NFLSUR,NSPEC2)
REAL_B :: ZCT  (NFLSUR,NSPEC2)
REAL_B :: ZCVDAUX(NFLSUR,NSPEC2)
REAL_B :: ZCSPD(NFLSUR,NSPEC2), ZCSVD(NFLSUR,NSPEC2)
REAL_B :: ZCUB (NFLSUR), ZCVB(NFLSUR)
REAL_B :: ZCGFL(NFLSUR,NSPEC2,YGFL%NUMSPFLDS)


!     LOCAL LOGICAL SCALARS
LOGICAL :: LLFIRST, LLINOR, LLSPOR

!     LOCAL INTEGER SCALARS
INTEGER_M ::    J, JK

INTERFACE
#include "suspec.h"
END INTERFACE

!     ------------------------------------------------------------------

WRITE(NULOUT,*) 'spectral norm of the trajectory arrays'
CALL SPNORM(0)

!*       1.    READ the correction file
!              ------------------------

LLFIRST=.TRUE.
LLSPOR=.FALSE.
LLINOR=.FALSE.
CALL SUSPEC(LLFIRST,11,ZCVOR,ZCDIV,ZCT,ZCGFL,&
 &ZCSPD,ZCSVD,ZCVDAUX,ZCSP,ZCPOR,ZCUB,ZCVB,&
 &LLINOR,LLSPOR)

!     ------------------------------------------------------------------

!*       2.    EVALUATE  difference trajectory - reference file
!              ----------------------------------------------------

IF(NPSP == 1) THEN
  IF (MYSETB  ==  NBSETSP) THEN
! result = trajectory - reference
    DO J=1,NSPEC2
      ATRASP(J,KEVENT)= SPSP(J) - ZCSP(J)
    ENDDO
  ENDIF
ENDIF

DO J=1,NSPEC2
  DO JK=1,NFLEVL
    ATRAVOR(JK,J,KEVENT) = SPVOR(JK,J) - ZCVOR(JK,J)
    ATRADIV(JK,J,KEVENT) = SPDIV(JK,J) - ZCDIV(JK,J)
    ATRAT  (JK,J,KEVENT) = SPT(JK,J) - ZCT  (JK,J)
    IF (YQ%LSP) THEN
      ATRAQ  (JK,J,KEVENT) = SPQ(JK,J) - ZCGFL(JK,J,YQ%MPSP)
    ENDIF
  ENDDO
ENDDO

RETURN
END SUBROUTINE AVARCT
