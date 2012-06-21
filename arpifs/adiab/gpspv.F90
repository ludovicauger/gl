SUBROUTINE GPSPV( &
 ! - INPUT --------------------------------------------------------------
 & CDCONF,LDNHSITER,LDLADNMI,LDTL,KST,KEND,&
 & PSPT0,PSPT0L,PSPT0M,PSPT9,PSPT9L,PSPT9M,&
 ! - OUTPUT -------------------------------------------------------------
 & PRE0,PRE0L,PRE0M,PRE9,PRE9L,PRE9M,&
 ! - INPUT-TEST ---------------------------------------------------------
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA
USE YOMCT0   , ONLY : LTWOTL   ,LPC_FULL  ,LFULLIMP ,LNHDYN
USE YOMSIMPHL, ONLY : LSIMPH

#ifdef DOC
!     ------------------------------------------------------------------
!**** *GPSPV* - 

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *GPSPV(...)*

!        Explicit arguments :
!        --------------------

!        abbreviation "prehyds" means "hydrostatic surface pressure".

!        INPUT:
!        ------
!        CDCONF             : configuration of work.
!        LDNHSITER          : .T.: iterative step in NH
!        LDLADNMI           : .T.: adiabatic NMI
!        LDTL               : true if gpspv is called from TL/AD models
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

!     Modifications.
!     --------------
!        R. El Khatib 01-08-07 : Pruning options
!        J.Vivoda 03-2002      : PC schemes for NH dynamics (LPC_XXXX keys)
!        C. Fischer 02-06-27   : cdlock & ldtl
!        M.Hamrud   01-Oct-2003: CY28 Cleaning
!        K. Yessad (Dec 2003)  : multiplication by GM has moved in GPMPFC_GMVS.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
LOGICAL           ,INTENT(IN)    :: LDNHSITER 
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
CHARACTER(LEN=5)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JROF
LOGICAL :: LLCT,LL9,LLPRE9
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF (LHOOK) CALL DR_HOOK('GPSPV',0,ZHOOK_HANDLE)
IF(CDLOCK /= 'GPSPV') CALL ABOR1('GPSPV: BAD NUMBER OF ARGUMENTS!')

!     ------------------------------------------------------------------

LLCT=(LFULLIMP.AND.CDCONF == 'T').OR.(LPC_FULL.AND.CDCONF == 'S')
LL9=(.NOT.LTWOTL.AND..NOT.LDNHSITER).OR.LLCT
LLPRE9=LL9.AND.((((LSIMPH.AND..NOT.LDLADNMI).OR.LNHDYN).AND.LDTL).OR..NOT.LDTL)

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

IF (LHOOK) CALL DR_HOOK('GPSPV',1,ZHOOK_HANDLE)
END SUBROUTINE GPSPV
