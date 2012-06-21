SUBROUTINE SUVEG

!     ------------------------------------------------------------------

!**   *SUVEG* IS THE SET-UP ROUTINE FOR COMMON BLOCK *YOEVEG*

!     A.C.M. BELJAARS         E.C.M.W.F.       2/11/89

!     PURPOSE
!     -------

!          THIS ROUTINE INITIALIZES THE CONSTANTS IN COMMON BLOCK
!     *YOEVEG*

!     INTERFACE.
!     ----------

!          CALL *SUVEG* FROM *SUPHEC*

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     NONE.

!     REFERENCE.
!     ----------

!     MODIFICATIONS
!     -------------
!     J.-J. MORCRETTE         E.C.M.W.F.      91/07/14
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOEVEG   , ONLY : RCVA     ,RCVB     ,RCVC     ,RCVBC    ,&
            &RVLT     ,RVXPKLT  ,RVXMKLT  ,RVKC     ,RVABC    ,&
            &RVRAD    ,RVINTER  ,RVZ0SN   ,RCEPSW   ,REPSR    ,&
            &REPEVAP  ,RVROOTSA

IMPLICIT NONE

!     LOCAL REAL SCALARS
REAL_B :: RCVKLT, ZVK


!     ------------------------------------------------------------------

!*         1.     SET FIRST SET OF CONSTANTS
!                 --------------------------

RVROOTSA(1)=0.33_JPRB
RVROOTSA(2)=0.33_JPRB
RVROOTSA(3)=0.33_JPRB
RVROOTSA(4)=0._JPRB

RVRAD  =0.5_JPRB
RVINTER=0.5_JPRB

RCVA    =5000._JPRB
RCVB    =10._JPRB
RCVC    =240._JPRB
ZVK    =0.9_JPRB
RVLT   =4._JPRB

RCVBC   =RCVB*RCVC
RCVKLT  =ZVK*RVLT
RVXPKLT=EXP(RCVKLT)
RVXMKLT=EXP(-RCVKLT)
RVKC   =ZVK*RCVC
RVABC  =(RCVA+RCVBC)/RCVC

RVZ0SN = 1._JPRB
!     ------------------------------------------------------------------

!*         2.     SET OTHER CONSTANTS
!                 -------------------

RCEPSW  =1.E-3_JPRB
REPSR  =1.E-10_JPRB
REPEVAP=1.E-10_JPRB

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUVEG
