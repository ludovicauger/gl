SUBROUTINE SUALCOS

!**** *SUALCOS* - Allocate the arrays for the cost function computation.

!     Purpose.
!     -------
!           Allocation of the arrays needed to store the cost function
 
!**   Interface.
!**   ---------
!**   *CALL* * SUALCOS*
!**         The common YOMCOSJO,YOMCOSJB....are implicit outputs of SUALCOS
!**         SUALCOS is called from routine SUALLO

!     Author: Jean Pailleux
!     Date  : 89-11-27

!     Modifications
!     -------------
!                  Jean Pailleux: 90-06-05
!                  Jean Pailleux: 90-08-12
!                  D. Vasiljevic: 90-11-21
!    F. Rabier and J.N. Thepaut : 91-01-15
!             J. N. Thepaut: 91-02-15 (allocate space for Jc)
!             J. N. Thepaut: 92-11-26 (allocate space in case of NCONF=1)
!             L.Labbe : 93-04-15 (allocate space in case of NCONF=8xx Jr)
!             L.Labbe : 94-03-10 (allocate space in case of NCONF=8xx Jb)
!     E.Andersson     : 94-03-28 (Make Jo reproducible)
!     L.Isaksen       : 96-04-04 (Adapted for Message Passing)
!     L. Dragulanescu : 97-05-24 3DVAR ALADIN
!     E.Andersson     : 94-03-28 Introduce new Jo-table JOT
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NF3D     ,NFD2D    ,NFC2D    ,NUMP
USE YOMLUN   , ONLY : NULOUT
USE YOMCMA   , ONLY : NMXOTP
USE YOMDIMO  , ONLY : NOBTOT
USE YOMCT0   , ONLY : NCONF    ,NPRINTLEV,LGUESS   ,LOBSC1   ,&
            &LSIMOB   ,LALLOPR  ,LELAM   ,LOBS
USE YOMCOSJB , ONLY : FJBCOST
USE YOMCOSJO , ONLY : JOT      ,NJOTTSZ  ,FJOS
USE YOMCOSJC , ONLY : FJCCOST  ,RINCLJC
USE YOMCOSJR , ONLY : FALTSEL  ,FSURSEL  ,FSPALT   ,FSPSUR
USE YEMCOSJR , ONLY : FUVB
USE YOMMP    , ONLY : NPSP
USE YOMVAR   , ONLY : LJC
USE YOMCVA   , ONLY : NVATOVV
USE YOMCOCTP , ONLY : CCMOOTP  ,CCMOCTP  ,MNOCTP   ,&
                   &  NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,NTEMP   ,&
                   &  NPILOT   ,NSATEM   ,NPAOB    ,NSCATT   ,NRARAD

IMPLICIT NONE

LOGICAL LLP
INTEGER_M :: IU,ILEN,ICDTYP,IOBTYP,INOCTP
INTEGER_M :: JOTP,JCTP

!     ------------------------------------------------------------------

!*       1.       ALLOCATION OF THE COST FUNCTION
!                 -------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT

!*          1.1   ALLOCATION OF OBS. COST FUNCTION

IF (LLP) WRITE(NULOUT,'('' SUALCOS PRINTOUTS '')')
IF((.NOT.LSIMOB.AND.NCONF/100 == 1).OR.NCONF/100 == 7 &
    &.OR.LOBSC1)                                        THEN

  ALLOCATE(FJOS(NOBTOT))
  IF(LLP)WRITE(IU,9) 'FJOS     ',SIZE(FJOS     ),SHAPE(FJOS     )
  FJOS(:)=_ZERO_

!*          1.1.1 Allocation for code types, for each observation type.
  NJOTTSZ = 0
  JOT(:)%size=0

  IF(LOBS) THEN
    DO JOTP=1,NMXOTP
      CALL CMOCTMAP('SQTOCODE',NULOUT,IOBTYP,ICDTYP,JOTP,1)
      JOT(IOBTYP)%name=CCMOOTP(IOBTYP)
      IF(IOBTYP == NSATEM .OR. IOBTYP == NSATOB) CYCLE

      INOCTP=MNOCTP(IOBTYP)
      ALLOCATE(JOT(IOBTYP)%jost(INOCTP))
      JOT(IOBTYP)%size=INOCTP
      NJOTTSZ = NJOTTSZ + JOT(IOBTYP)%size * &
              & (SIZE(JOT(IOBTYP)%jost(1)%cost(:)) + &
              &  SIZE(JOT(IOBTYP)%jost(1)%count(:))+ &
              &  SIZE(JOT(IOBTYP)%jost(1)%obserr(:)))

      DO JCTP=1,INOCTP
        CALL CMOCTMAP('SQTOCODE',NULOUT,IOBTYP,ICDTYP,JOTP,JCTP)
        JOT(IOBTYP)%jost(JCTP)%sname    = CCMOCTP(ICDTYP)
        JOT(IOBTYP)%jost(JCTP)%cost(:)  = _ZERO_
        JOT(IOBTYP)%jost(JCTP)%obserr(:)= _ZERO_
        JOT(IOBTYP)%jost(JCTP)%count(:) = 0
        JOT(IOBTYP)%jost(JCTP)%codetype = ICDTYP
      ENDDO
    ENDDO
  ENDIF

ENDIF

!*          1.2   ALLOCATION OF GUESS COST FUNCTION

IF(LJC.OR.(.NOT.LSIMOB.AND.NCONF/100 == 1).OR.&
   &(LSIMOB.AND.LGUESS.AND.NCONF == 821))THEN
  ILEN=NF3D+NFD2D+NVATOVV
  ALLOCATE(FJBCOST(ILEN,NUMP))
  IF(LLP)WRITE(IU,9) 'FJBCOST  ',SIZE(FJBCOST  ),SHAPE(FJBCOST  )
ENDIF

!*          1.3   ALLOCATION OF COST FUNCTION FOR SIMULATED DATA


!   --- COST FUNCTION IN GRID-POINT SPACE -----------------------

IF(LSIMOB.AND.NCONF/100 == 1.OR.NCONF/100 == 8) THEN
  ALLOCATE(FALTSEL(NFLEVG,NF3D))
  IF(LLP)WRITE(IU,9) 'FALTSEL  ',SIZE(FALTSEL  ),SHAPE(FALTSEL )
  IF (NPSP == 1) THEN
    ALLOCATE(FSURSEL(NFD2D))
    IF(LLP)WRITE(IU,9) 'FSURSEL  ',SIZE(FSURSEL  ),SHAPE(FSURSEL)
  ENDIF
ENDIF

!   --- COST FUNCTION IN SPECTRAL SPACE -----------------------

IF(LSIMOB.AND.NCONF/100 == 1.OR.NCONF/100 == 8) THEN
  IF (LELAM) THEN
    ALLOCATE(FUVB(2,NFLEVG,2))
    WRITE(IU,9) 'FUVB    ',SIZE(FUVB   ),SHAPE(FUVB   )
  ENDIF
  ALLOCATE(FSPALT(NFLEVL,NF3D,NUMP))
  IF(LLP)WRITE(IU,9) 'FSPALT   ',SIZE(FSPALT   ),SHAPE(FSPALT )
  IF (NPSP == 1) THEN
    ALLOCATE(FSPSUR(NFD2D,NUMP))
    IF(LLP)WRITE(IU,9) 'FSPSUR   ',SIZE(FSPSUR   ),SHAPE(FSPSUR )
  ENDIF
ENDIF

!*          1.4   ALLOCATION OF CONSTRAINT COST FUNCTION

IF(NCONF/100 == 1)      THEN
  ALLOCATE(FJCCOST(NF3D+NFD2D+NVATOVV,NUMP))
  IF(LLP)WRITE(IU,9) 'FJCCOST  ',SIZE(FJCCOST  ),SHAPE(FJCCOST)
  ALLOCATE(RINCLJC(NF3D+NFD2D+NVATOVV))
  IF(LLP)WRITE(IU,9) 'RINCLJC  ',SIZE(RINCLJC  ),SHAPE(RINCLJC)
ENDIF

IF (LLP) WRITE(NULOUT,'('' END SUALCOS PRINTOUTS '')')
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
RETURN
END SUBROUTINE SUALCOS
