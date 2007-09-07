SUBROUTINE ONEDVAR_RAINTB_SET(PRAIN_2DCHAN, KST, KEND, KSTJ, KENDJ, KHLPRDY)

!****-------------------------------------------------------------------
!**** *ONEDVAR_RAINTB_SET* - ONEDVAR LOAD BALANCING
!****-------------------------------------------------------------------
!     Purpose.   Set Observation distribution to Helpers
!     --------

!**   Interface.
!     ----------

!        Explicit arguments :  PRAIN_2DCHAN, KST, KEND, KSTJ, KENDJ, KHLPRDY
!        --------------------

!     Method.
!     -------

!     Externals.
!     ----------
!       Called from EC_PHYS

!     Author.
!     -------
!        John Hague   *ECMWF*

!     Modifications.
!     --------------
!        J. Hague      22-Nov-2005  Load balancing for 1D-Var
!        A. Geer        1-Apr-2006  Ensure correct failure code generated for each obs
!     --------------------------------------------------------------------------------

USE PARKIND1  ,   ONLY : JPIM, JPRB
USE YOMHOOK   ,   ONLY : LHOOK    ,DR_HOOK
USE YOMDIM   ,    ONLY : NPROMA
USE YOM_PTR_SSMI, ONLY : MFLDS_2DCHAN, M_TB_OB, M_SSMI_CHAN
USE YOMRAIN_LB,   ONLY : JPHLP

IMPLICIT NONE

REAL(KIND=JPRB)    , INTENT(IN)   :: PRAIN_2DCHAN(NPROMA,M_SSMI_CHAN,MFLDS_2DCHAN)
INTEGER(KIND=JPIM) , INTENT(IN)   :: KST, KEND
INTEGER(KIND=JPIM) , INTENT(INOUT):: KSTJ(JPHLP+1), KENDJ(JPHLP+1)
INTEGER(KIND=JPIM) , INTENT(IN)   :: KHLPRDY(JPHLP+1)

INTEGER(KIND=JPIM) :: ILEN(JPHLP+1)
INTEGER(KIND=JPIM) :: ICNTX(NPROMA)
INTEGER(KIND=JPIM) :: ICNT, JJJ, JJ, IFIN, IREMAIN
LOGICAL            :: LL_PROF3(NPROMA), LL_PROF4(NPROMA)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "onedvar_fstscrn.intfb.h"

IF (LHOOK) CALL DR_HOOK('ONEDVAR_RAINTB_SET',0,ZHOOK_HANDLE)

CALL ONEDVAR_FSTSCRN(KST,KEND,NPROMA,PRAIN_2DCHAN(1,1,M_TB_OB),LL_PROF3,LL_PROF4)

! Count up observations that are likely to require full 
! (i.e. time consuming) 1D-var processing
ICNT=0
ICNTX(:)=0
JJJ=1
DO JJ=KST,KEND
  IF(PRAIN_2DCHAN(JJ,1,M_TB_OB)  > 0.0D0 ) THEN
    IF(LL_PROF3(JJ) .OR. LL_PROF4(JJ)) THEN
      ICNT = ICNT+1
      ICNTX(JJJ)=JJ
      JJJ=JJJ+1
    ENDIF
  ENDIF
ENDDO

! Find the number of these observations to be given to each 
! available helper process
ILEN(:)=0
IREMAIN = ICNT
DO WHILE( IREMAIN > 0) 
  DO JJ=1,KHLPRDY(1)+1
    ILEN(JJ)=ILEN(JJ)+1
    IREMAIN=IREMAIN-1
    IF(IREMAIN == 0) EXIT
  ENDDO
ENDDO

! Allocate start and end indices covering all obs, not
! just those likely to require full 1D-Var processing.
IFIN=0
KSTJ(:)=0
KENDJ(:)=0
KSTJ(1)=KST
DO JJ=1,KHLPRDY(1)+1
  IFIN=IFIN+ILEN(JJ)
  IF (IFIN < ICNT) THEN
    KENDJ(JJ)=ICNTX(IFIN)
    KSTJ(JJ+1)=KENDJ(JJ) + 1
  ELSE
    KENDJ(JJ)=KEND
    EXIT
  ENDIF     
ENDDO 

IF (LHOOK) CALL DR_HOOK('ONEDVAR_RAINTB_SET',1,ZHOOK_HANDLE)

END SUBROUTINE ONEDVAR_RAINTB_SET
