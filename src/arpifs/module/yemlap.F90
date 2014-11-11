MODULE YEMLAP

USE PARKIND1  ,ONLY : JPIM     ,JPRB

IMPLICIT NONE

SAVE

!     ------------------------------------------------------------------
!*    Constants related to the Laplace space

!  NCPL2M :  number of complex Laplace coefficient for m given (local)
!  NCPL4M :  number of real    Laplace coefficient for m given (local)
!  NCPLM  :  number of complex real/imag. Laplace coefficient for m given
!            (half of NCPL2M)
!  NCPL2N :  number of complex Laplace coefficient for n given
!  NCPL4N :  number of real    Laplace coefficient for n given
!  NCPLN  :  number of complex real/imag. coefficient for n given
!            (half of NCPL2N)

!  RLEPDIN:  eigen-values of the Laplace operator
!  RLEPINN:  eigen-values of its inverse
!  RLEPDIM:  eigen-values of the Laplace operator
!  RLEPINM:  eigen-values of its inverse

!  NESM0 : address (local) in a spectral array of (n, m=0)
!  NESM0G: address (global) in a spectral array of (n, m=0)
!  NESPZERO: global adresses in the (global-dimensioned) spectral arrays
!            of those coefficients which are always zero, id est:
!            m = 0 - coefficients 3 and 4 for every quadruplet (1,2,3,4)
!            n = 0 - coefficients 2 and 4 for every quadruplet (1,2,3,4)

!  NPME  : address for the Laplace operator and its inverse
!  NPNE  : address for the Laplace operator and its inverse
!  MVALUE: wavenumber M for the given spectral coefficient

TYPE :: TYPE_LEP
  INTEGER(KIND=JPIM),POINTER:: NCPL2M(:) => NULL()
  INTEGER(KIND=JPIM),POINTER:: NCPL4M(:) => NULL()
  INTEGER(KIND=JPIM),POINTER:: NCPLM(:)  => NULL()
  INTEGER(KIND=JPIM),POINTER:: NCPL2N(:) => NULL()
  INTEGER(KIND=JPIM),POINTER:: NCPL4N(:) => NULL()
  INTEGER(KIND=JPIM),POINTER:: NCPLN(:)  => NULL()

  REAL(KIND=JPRB),POINTER:: RLEPDIN(:) => NULL()
  REAL(KIND=JPRB),POINTER:: RLEPINN(:) => NULL()
  REAL(KIND=JPRB),POINTER:: RLEPDIM(:) => NULL()
  REAL(KIND=JPRB),POINTER:: RLEPINM(:) => NULL()

  INTEGER(KIND=JPIM),POINTER:: NESM0(:)    => NULL()
  INTEGER(KIND=JPIM),POINTER:: NESPZERO(:) => NULL()
  INTEGER(KIND=JPIM),POINTER:: NESM0G(:)   => NULL()

  INTEGER(KIND=JPIM),POINTER:: NPME(:)   => NULL()
  INTEGER(KIND=JPIM),POINTER:: NPNE(:)   => NULL()
  INTEGER(KIND=JPIM),POINTER:: MVALUE(:) => NULL()
END TYPE TYPE_LEP

TYPE(TYPE_LEP) :: YRLEP

CONTAINS
!     ------------------------------------------------------------------
SUBROUTINE DEELLO_LEP(YDLEP)
USE DEALLOCATE_IF_ASSOCIATED_MOD, ONLY : DEALLOCATE_IF_ASSOCIATED
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

TYPE(TYPE_LEP), INTENT(INOUT) :: YDLEP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
IF (LHOOK) CALL DR_HOOK('YEMLAP:DEELLO_LEP',0,ZHOOK_HANDLE)

CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%NCPL2M)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%NCPL4M)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%NCPLM)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%NCPL2N)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%NCPL4N)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%NCPLN)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%RLEPDIN)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%RLEPINN)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%RLEPDIM)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%RLEPINM)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%NESM0)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%NESPZERO)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%NESM0G)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%NPME)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%NPNE)
CALL DEALLOCATE_IF_ASSOCIATED(YDLEP%MVALUE)

IF (LHOOK) CALL DR_HOOK('YEMLAP:DEELLO_LEP',1,ZHOOK_HANDLE)
END SUBROUTINE DEELLO_LEP
!     ------------------------------------------------------------------
END MODULE YEMLAP
