SUBROUTINE SUDEALLDFI(KULOUT)

!**** *SUDEALLDFI*  - Dellocate arrays used as accumulators by the digital
!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *SUDEALLDFI

!        Explicit arguments :
!        --------------------
!        KULOUT:  logical unit used for output

!        Implicit arguments :  Common YOMJCDFI
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        P. Gauthier   *CNRM/GMAP*

!     Modifications.
!     --------------
!        Original : 98-10-21
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMJCDFI  , ONLY: RACCSPA3, RACCSPA2, RACCSPA1 &
 & , RSTOSPA3, RSTOSPA2, RSTOSPA1  
USE YOMCT0  , ONLY: NPRINTLEV

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KULOUT 
LOGICAL :: LLALLOC,LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUDEALLDFI',0,ZHOOK_HANDLE)
LLP = NPRINTLEV >= 1

LLALLOC = ALLOCATED(RACCSPA3 )
IF(LLALLOC) THEN
  IF(LLP) WRITE(KULOUT,*)'  SUDEALLDFI-  deallocating RACCSPA3'
  DEALLOCATE(RACCSPA3)
ENDIF

LLALLOC = ALLOCATED(RACCSPA2 )
IF(LLALLOC) THEN
  IF(LLP) WRITE(KULOUT,*)'  SUDEALLDFI-  deallocating RACCSPA2'
  DEALLOCATE(RACCSPA2)
ENDIF

LLALLOC = ALLOCATED(RACCSPA1 )
IF(LLALLOC) THEN
  IF(LLP) WRITE(KULOUT,*)'  SUDEALLDFI-  deallocating RACCSPA1'
  DEALLOCATE(RACCSPA1)
ENDIF

LLALLOC = ALLOCATED(RSTOSPA3 )
IF(LLALLOC) THEN
  IF(LLP) WRITE(KULOUT,*)'  SUDEALLDFI-  deallocating RSTOSPA3'
  DEALLOCATE(RSTOSPA3)
ENDIF

LLALLOC =    ALLOCATED(RSTOSPA2 )
IF(LLALLOC) THEN
  IF(LLP) WRITE(KULOUT,*)'  SUDEALLDFI-  deallocating RSTOSPA2'
  DEALLOCATE(RSTOSPA2)
ENDIF

LLALLOC = ALLOCATED(RSTOSPA1 )
IF(LLALLOC) THEN
  IF(LLP) WRITE(KULOUT,*)'  SUDEALLDFI-  deallocating RSTOSPA1'
  DEALLOCATE(RSTOSPA1)
ENDIF

IF (LHOOK) CALL DR_HOOK('SUDEALLDFI',1,ZHOOK_HANDLE)
END SUBROUTINE SUDEALLDFI
