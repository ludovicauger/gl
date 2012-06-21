SUBROUTINE SETQCCMA(KDIM1,KDIM2,KDIM3 &
                   &,LDVARQC,KOBS,KCOUNT,KBODY &
                   &,POM1DEPQC,PQCW)

!**** SETQCCMA - SET QC-RELATED WORDS IN CMA

!     ERIK ANDERSSON         ECMWF           95-12-12

!     PURPOSE
!     -------

!        SETS QC-WORDS IN CMA

!**   INTERFACE
!     ---------

!        CALL SETQCCMA(KDIM1,KDIM2,KDIM3
!                     ,KOBS,KCOUNT,KBODY
!                     ,POM1DEPQC,PQCW)

!        WHERE KDIM1  : FIRST DIMENSION
!              KDIM2  : SECOND DIMENSION
!              KDIM3  : THIRD DIMENSION
!              LDVARQC: VARQC SWITCH
!              KOBS   : A GIVEN OBSERVATION
!              KCOUNT : NO. OF A PARTICULAR OBS. PARAMETER
!              POM1DEPQC:WORK ARRAY TO BE USED IN ADJOINT
!              PQCW   : PROBABILITY OF GROSS ERROR (AFTER QC)

!**   METHOD
!     ------
!        JUST PUT IT IN

!*    EXTERNALS
!     ---------

!        FLGDSE - SET DATUM FLAG
!        CHDSTA - CHANGE DATUM STATUS
!        CHDEVE - CHANGE (ADD) DATUM EVENT

!**   MODIFICATIONS
!     -------------
!     E.Andersson : 96/06/03 - Set new datum event: VARQC done
!     E.Andersson : 96/11/21 - Pass dimensions as arguments
!     E.Andersson : 96/12/04 - VarQC for 4D-Var

!-----------------------------------------------------------------


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,LOBSREF  ,LOBSC1
USE YOMVAR   , ONLY : NSIM4D   ,NSIM4DL  ,NUPTRA
USE YOMCMA   , ONLY : NRESUPD
USE YOMANCS  , ONLY : RMDI
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMCOSJO , ONLY : LVARQCG  ,LQVARQC
USE YOMDB

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KDIM3
INTEGER_M :: KOBS



REAL_B,    DIMENSION(KDIM3)       :: PQCW,POM1DEPQC
INTEGER_M, DIMENSION(KDIM1,KDIM2) :: KBODY
INTEGER_M, DIMENSION(KDIM1)       :: KCOUNT
LOGICAL LDVARQC

INTEGER_M :: IFL, IFLAG, IBODY, JBODY

REAL_B :: ZPGE
LOGICAL LLUPDVQC

#include "fcobs.h"

#include "openmp_obs.h"

!*
!     ------------------------------------------------------------------

!        1.       Set PQCW IN MDBFGC1 and POM1DEPQC in MDBIOM0

IF(NCONF/100 /= 1.OR. LOBSREF) RETURN

!        1.1      POM1DEPQC is communicated in CMA, for use in adjoint
!                 We therefore avoid re-doing the QC in the adjoint!

DO JBODY=1,KCOUNT(KOBS)
  IBODY=KBODY(KOBS,JBODY)
  ROBODY(IBODY,MDBIOM0(NUPTRA+1))=POM1DEPQC(JBODY)
ENDDO

!        1.2      Record result of QC in CMA, if final simulation,
!                 final update.

IF(LQVARQC) THEN
! Final trajectory - if quadratic VarQC
  LLUPDVQC=LOBSC1 .AND. LVARQCG .AND. NUPTRA == NRESUPD
ELSE
! Final simulation of the last minimisation
  LLUPDVQC=NSIM4D == NSIM4DL .AND. LVARQCG.AND. NUPTRA == NRESUPD-1
ENDIF

IF(LLUPDVQC) THEN
  DO JBODY=1,KCOUNT(KOBS)
    IBODY=KBODY(KOBS,JBODY)

!        1.2.1    Probability of Gross Error
    IF(.NOT.LDVARQC) THEN
      ROBODY(IBODY,MDBFGC1)=RMDI
    ELSE
      ZPGE=_ONE_-PQCW(JBODY)
      ROBODY(IBODY,MDBFGC1)=ZPGE

!        1.2.2    Set VARQC flag in CMA. Reject if > 75% wrong.
      IFL = INT(ZPGE/0.25_JPRB)
      IFLAG = MAX(MIN(IFL,3),0)
      CALL NFLGDSE(MOBODY(IBODY,MDBFLG),'VARQC',IFLAG)
      IF(IFLAG == 3) THEN
        MOBODY(IBODY,MDBDSTA) = ICHSTAT_REJECT( MOBODY(IBODY,MDBDSTA))
      ENDIF

!        1.2.3    Set event to record that VARQC has been performed
      MOBODY(IBODY,MDBDEV1) = ICHEV1( MOBODY(IBODY,MDBDEV1),ND1EVENT(27))
    ENDIF
  ENDDO
ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE SETQCCMA
