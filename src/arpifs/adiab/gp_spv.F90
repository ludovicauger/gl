SUBROUTINE GP_SPV( &
 ! - INPUT --------------------------------------------------------------
 & LDLADNMI,LDTL,KST,KEND,&
 & PSPT0,PSPT0L,PSPT0M,PSPT9,PSPT9L,PSPT9M,&
 ! - OUTPUT -------------------------------------------------------------
 & PRE0,PRE0L,PRE0M,PRE9,PRE9L,PRE9M,&
 ! - INPUT-TEST ---------------------------------------------------------
 & CDLOCK)  

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LTWOTL   ,LPC_FULL  ,LNHDYN
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMSIMPHL, ONLY : LSIMPH

!     ------------------------------------------------------------------
!**** *GP_SPV* - 

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *GP_SPV(...)*

!        Explicit arguments :
!        --------------------

!        abbreviation "prehyds" means "hydrostatic surface pressure".

!        INPUT:
!        ------
!        LDLADNMI           : .T.: adiabatic NMI
!        LDTL               : true if gp_spv is called from TL/AD models
!        KST                : start of work
!        KEND               : depth of work
!        PSPT0,PSPT0L,PSPT0M: log(prehyds) and derivatives at t.
!        PSPT9,PSPT9L,PSPT9M: log(prehyds) and derivatives at t-dt.

!        OUTPUT:
!        -------
!        PRE0,PRE0L,PRE0M   : prehyds and derivatives at t.
!        PRE9,PRE9L,PRE9M   : prehyds and derivatives at t-dt.

!        INPUT-TEST:
!        -----------
!        CDLOCK             : contains the name of the current subroutine;
!                             is used to check the number of dummy arguments.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
       
!     Author.
!     -------

! Modifications
! -------------
!   07-Aug-2001 R. El Khatib  Pruning options
!      Mar-2002 J. Vivoda     PC schemes for NH dynamics (LPC_XXXX keys)
!   27-Jun-2002 C. Fischer    cdlock & ldtl
!   01-Oct-2003 M. Hamrud     CY28 Cleaning
!      Dec-2003 K. Yessad     multiplication by GM has moved in GPMPFC_GMVS.
!   09-Jun-2004 J. Masek      NH cleaning (LFULLIMP)
!   01-Jul-2004 K. Yessad     Make clearer the tests for PC scheme.
! End Modifications
!------------------------------------------------------------------------------

IMPLICIT NONE

LOGICAL           ,INTENT(IN)    :: LDLADNMI 
LOGICAL           ,INTENT(IN)    :: LDTL 
INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEND 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE0(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE0L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE0M(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE9(NPROMA,0:NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE9L(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PRE9M(NPROMA) 
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF
LOGICAL :: LLPRE9
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('GP_SPV',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GP_SPV') CALL ABOR1('GP_SPV: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

IF (.NOT.((((LSIMPH.AND..NOT.LDLADNMI).OR.LNHDYN).AND.LDTL).OR..NOT.LDTL)) THEN
  LLPRE9=.FALSE.
ELSE
  IF (LTWOTL) THEN
    LLPRE9=(NCURRENT_ITER > 0 .AND. LPC_FULL)
  ELSE
    LLPRE9=(NCURRENT_ITER == 0).OR.(NCURRENT_ITER > 0 .AND. LPC_FULL)
  ENDIF
ENDIF

DO JROF=KST,KEND
  PRE0 (JROF,NFLEVG)=EXP(PSPT0(JROF))
  PRE0L(JROF       )=PSPT0L(JROF)*PRE0(JROF,NFLEVG)
  PRE0M(JROF       )=PSPT0M(JROF)*PRE0(JROF,NFLEVG)
ENDDO
IF (LLPRE9) THEN
  DO JROF=KST,KEND
    PRE9 (JROF,NFLEVG)=EXP(PSPT9(JROF))
    PRE9L(JROF       )=PSPT9L(JROF)*PRE9(JROF,NFLEVG)
    PRE9M(JROF       )=PSPT9M(JROF)*PRE9(JROF,NFLEVG)
  ENDDO
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GP_SPV',1,ZHOOK_HANDLE)
END SUBROUTINE GP_SPV
