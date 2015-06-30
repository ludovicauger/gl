SUBROUTINE SVVARBC(PCVPARAM,KNPARAM)
!-----------------------------------------------------------------------
!   SVVARBC - Save results of variational bias parameter estimation

!   Purpose.
!   --------
!   Update and save variational bias parameters after minimization

!   Interface.
!   ----------
!   CALL svvarbc(pcvparam,knparam)

!   Input arguments:
!      pcvparam  - parameter section of the control vector
!      knparam   - length of pcvparam

!   Implicit input:
!      YVARBC

!   Author.
!   -------
!   Dick Dee (ECMWF)

!   Modifications.
!   --------------
!   Original    2004/03/19
!        P.Burton :  29-09-04 LVARBC cleanup
!        V.Guidard:  10-03-08 Add arg to call WRVARBC
!-----------------------------------------------------------------------

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK , ONLY : LHOOK, DR_HOOK
USE VARBC_TABLE, ONLY : YVARBC
USE VARBC_SETUP, ONLY : NOBGROUP, NOBPARAM, JPMXNPARAM, &
                      & VARBC_SAVE, VARBC_PRINT
USE YOMVAR,   ONLY : LINITCV, LTOVSCV
USE YOMANCS , ONLY : RMDI

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KNPARAM 
REAL(KIND=JPRB)   ,INTENT(IN) :: PCVPARAM(KNPARAM) 

INTEGER(KIND=JPIM) :: JG, IBEG, IEND, JP, INP
REAL(KIND=JPRB)    :: ZP(JPMXNPARAM)
REAL(KIND=JPRB)    :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "cvarbcin.intfb.h"

IF (LHOOK) CALL DR_HOOK('SVVARBC',0,ZHOOK_HANDLE)

IF (KNPARAM/=NOBPARAM) CALL ABOR1('SVVARBC: knparam/=NOBPARAM')

! Put cv parameters into table
! ----------------------------
IBEG = 1
DO JG = 1, NOBGROUP
  IEND = IBEG + YVARBC(JG)%NPARAM - 1
  YVARBC(JG)%APARAMS = PCVPARAM(IBEG:IEND)
  IBEG = IEND + 1
ENDDO

! Transform to physical space
! ---------------------------
CALL CVARBCIN

! Update the estimates
! --------------------
DO JG = 1, NOBGROUP
  IF (YVARBC(JG)%NCOUNT>0) THEN
      WHERE (YVARBC(JG)%APARAM5 /= RMDI) &
    & YVARBC(JG)%APARAMS = YVARBC(JG)%APARAM5 + YVARBC(JG)%APARAMS
  ELSE
      YVARBC(JG)%APARAMS = YVARBC(JG)%APARAM5
  ENDIF
  IF ((.NOT.LINITCV).AND.(.NOT.LTOVSCV)) THEN
    YVARBC(JG)%APARAM0 = YVARBC(JG)%APARAMS
    YVARBC(JG)%APARAM5 = YVARBC(JG)%APARAMS
  ENDIF
ENDDO

! Write to file
! -------------
!CALL wrvarbc('VARBC.cycle',YVARBC,NOBGROUP,NOBPARAM,MPREDXHST(1:NOBGROUP,:))
CALL VARBC_SAVE

! Transform gradient values to parameter space, for printing
! ----------------------------------------------------------
DO JG = 1, NOBGROUP
  INP = YVARBC(JG)%NPARAM
  DO JP = 1, INP
    ZP(JP) = SUM(YVARBC(JG)%ACVARIN(JP,:) * YVARBC(JG)%AGRAD(1:INP))
  ENDDO
  YVARBC(JG)%AGRAD = ZP(1:INP)  
  DO JP = 1, INP
    ZP(JP) = SUM(YVARBC(JG)%ACVARIN(JP,:) * YVARBC(JG)%AGRAD0(1:INP))
  ENDDO
  YVARBC(JG)%AGRAD0 = ZP(1:INP)  
ENDDO

! Print the table
! ---------------
CALL VARBC_PRINT(1)  ! Final parameter values
CALL VARBC_PRINT(3)  ! Final gradient values
CALL VARBC_PRINT(4)  ! Final gradient reductions

IF (LHOOK) CALL DR_HOOK('SVVARBC',1,ZHOOK_HANDLE)

END SUBROUTINE SVVARBC
