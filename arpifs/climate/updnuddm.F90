SUBROUTINE UPDNUDDM(KGP)

!**** *UPDNUDDM*

!     PURPOSE.
!     --------

!     Updates the reference fields for nudging - distributed version

!**   INTERFACE.
!     ----------

!     CALL UPDNUDDM(KGP)
!              KGP = number of grid-point fields for nudging 

!     METHOD.
!     -------

!     Reads the analyses for 7 6h-ranges and fills the spectral and gridpoint
!      arrays

!     EXTERNALS.
!     ----------

!     UPDCAL
!     CHIEN
!     FAITOU
!     FADIES
!     FACILE
!     FAIRME
!     SC2RDG
!     SC2WRG
!     SPREORD

!     AUTHORS.
!     --------

!         M. DEQUE  JUL 96 .

!     MODIFICATIONS.
!     --------------
!     L.Isaksen  96-12-12 : Distributed memory version of spectral fields
!     M.Deque    98-03-04 : No more test on the hour of the ARPEGE files 
!     M.Hamrud   00-08-03 : Remove most of code as it does not work 
!                           with message passing 
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY :    NDGSAG   ,NDLON    ,NDGLG    ,&
 & NDGENG   ,NDLSM    ,NPROMA   ,NSEFRE   ,NSPEC2G    
USE YOMCST   , ONLY : RDAY
USE YOMDPHY  , ONLY : NGP
IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KGP ! Argument NOT used
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fcttim.h"

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

#include "abor1.intfb.h"

IF (LHOOK) CALL DR_HOOK('UPDNUDDM',0,ZHOOK_HANDLE)
CALL ABOR1('UPDNUDDM: NOT YET DISTRIBUTED ')

IF (LHOOK) CALL DR_HOOK('UPDNUDDM',1,ZHOOK_HANDLE)
END SUBROUTINE UPDNUDDM
