SUBROUTINE SETQCCMA(KDIM1,KDIM2,KDIM3 &
                   &,LDVARQC,KOBS,KCURPO,KCOUNT,KPOS &
                   &,POM1DEPQC,PQCW)

!**** SETQCCMA - SET QC-RELATED WORDS IN CMA

!     ERIK ANDERSSON         ECMWF           95-12-12

!     PURPOSE
!     -------

!        SETS QC-WORDS IN CMA

!**   INTERFACE
!     ---------

!        CALL SETQCCMA(KDIM1,KDIM2,KDIM3
!                     ,KOBS,KCURPO,KCOUNT,KPOS
!                     ,POM1DEPQC,PQCW)

!        WHERE KDIM1  : FIRST DIMENSION
!              KDIM2  : SECOND DIMENSION
!              KDIM3  : THIRD DIMENSION
!              LDVARQC: VARQC SWITCH
!              KOBS   : A GIVEN OBSERVATION
!              KCURPO : OBS. POINTER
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

USE YOMCT0   , ONLY : NCONF    ,LOBSREF
USE YOMVAR   , ONLY : NSIM4D   ,NSIM4DL  ,NUPTRA
USE YOMCMA   , ONLY : NRESUPD
USE YOMANCS  , ONLY : RMDI
USE YOMOBA   , ONLY : ROBSAR
USE YOMCMHDR , ONLY : NCMRLN   ,NCMBFL   ,NCMBRIL
USE YOMCMBDY , ONLY : NCMESQN  ,NCMFGC1  ,NCMIOM0
USE YOMNMEV  , ONLY : ND1EVENT
USE YOMCOSJO , ONLY : LVARQCG


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KCURPO
INTEGER_M :: KDIM1
INTEGER_M :: KDIM2
INTEGER_M :: KDIM3
INTEGER_M :: KOBS



REAL_B,    DIMENSION(KDIM3)       :: PQCW,POM1DEPQC
INTEGER_M, DIMENSION(KDIM1,KDIM2) :: KPOS
INTEGER_M, DIMENSION(KDIM1)       :: KCOUNT
LOGICAL LDVARQC

!     LOCAL INTEGER SCALARS
INTEGER_M :: ICMBFL, ICMBRIL, ICURPO, IFL, IFLAG, IPOS,&
             &IPOSRD, IRLN, ISQN, JNOB

!     LOCAL REAL SCALARS
REAL_B :: ZPGE


#include "fcobs.h"
!*
!     ------------------------------------------------------------------

!        1.       Set PQCW IN NCMFGC1 and POM1DEPQC in NCMIOM0

IF(NCONF/100 /= 1.OR. LOBSREF) RETURN

ICURPO  = KCURPO
ICMBFL  = INTREA(ROBSAR(ICURPO+NCMBFL))
ICMBRIL = INTREA(ROBSAR(ICURPO+NCMBRIL))
IRLN    = INTREA(ROBSAR(ICURPO+NCMRLN))

!        1.1      POM1DEPQC is communicated in CMA, for use in adjoint
!                 We therefore avoid re-doing the QC in the adjoint!

DO JNOB=1,KCOUNT(KOBS)
  IPOS=KPOS(KOBS,JNOB)
  IPOSRD=IPOS+ICMBFL+ICMBRIL
  ROBSAR(IPOSRD+NCMIOM0(NUPTRA+1))=POM1DEPQC(JNOB)
ENDDO

!        1.2      Record result of QC in CMA, if final simulation,
!                 final update.

IF(NSIM4D == NSIM4DL.AND. LVARQCG.AND. NUPTRA == NRESUPD-1) THEN
  DO JNOB=1,KCOUNT(KOBS)
    IPOS=KPOS(KOBS,JNOB)
    ISQN=INTREA(ROBSAR(IPOS+NCMESQN))

!        1.2.1    Probability of Gross Error
    IF(.NOT.LDVARQC) THEN
      ROBSAR(IPOS+NCMFGC1)=RMDI
    ELSE
      ZPGE=_ONE_-PQCW(JNOB)
      ROBSAR(IPOS+NCMFGC1)=ZPGE

!        1.2.2    Set VARQC flag in CMA. Reject if > 75% wrong.
      IFL = INT(ZPGE/0.25_JPRB)
      IFLAG = MAX(MIN(IFL,3),0)
      CALL FLGDSE(ROBSAR(ICURPO+1),IRLN,ISQN,'VARQC',IFLAG)
      IF(IFLAG == 3) THEN
        CALL CHDSTA(ROBSAR(ICURPO+1),IRLN,ISQN,'  REJECT')
      ENDIF

!        1.2.3    Set event to record that VARQC has been performed
      CALL CHDEVE(ROBSAR(ICURPO+1),IRLN,ISQN,ND1EVENT(27))
    ENDIF
  ENDDO
ENDIF
!*
!     ------------------------------------------------------------------

!        2.       RETURN
!                 ------

RETURN
END SUBROUTINE SETQCCMA
