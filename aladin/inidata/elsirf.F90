SUBROUTINE ELSIRF(KFIC,LDFIRST)

!**** *ELSIRF* - Read data.
!     Purpose : Read initial and lateral boundary data from compacted files.
!     -------

!** Interface :
!   ----------
!              *CALL* *ELSIRF(KFIC,LDFIRST)*
!   Explicit arguments :
!   -------------------
!              KFIC    : the number of file for lateral boundary data
!              LDFIRST : logical equal to .TRUE. if initial data must be read.

!   Implicit arguments :
!   -------------------
!             none
!   Method.
!   ------

!   Externals.
!   ---------
!              SUSPEC - for initialize the spectral fields

!   Reference.
!   ---------
!     Documentation of ARPEGE/ALADIN

!   Author.
!   ------
!        V. Ivanovici

!   Modifications.
!   -------------
!        Original : 92-06-30
!        Modified : V. Ducrocq 92-07-16 (some little bugs)
!        Modified : R. Bubnova 95-02-14 (if LBC, do not read surface
!                                       variables: they are not coupled)
!        Checked  : 95-06-04  F90-LD
!        Modified : R. ElKhatib 95-09-12 (read fluxes if needed)
!        Modified : R. ElKhatib 96-01-08 (dirty tempo trick LFPART2)
!ms      Modified : M. Siroka 97-05-?? (incremental DFI => special LBC)
!        Modified : P. LeMoigne 98-04-16 (call to sugridf with KFIC)
!        Modified : R. ElKhatib 98-04-01 (Remove useless communications)
!        Modified : P. Neytchev 98-06-26 (add Ozone in call to SUSPEC)
!        Modified : R. ElKhatib 98-12-16 (emulate SUGRIDU)
!        Modified : anonymous   99-02-11 (for canari, do not read 3D fields)
!        Modified : R. ElKhatib 99-07-29 IFILE for SUSPEC etc
!        Modified : P. Smolikova 02-09-30 (interface to SUSPEC for d4 in NH)
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YEMOP    , ONLY : CEFNLSH
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ      ,&
            &SPO3     ,&
            &SPW      ,SPS      ,SPSPD    ,SPSVD    ,SPSV     ,&
            &SPSP     ,SPOR
USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOMPHY   , ONLY : LREASUR
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,LFPART2  ,LSPRT    ,LFBDAP
USE YOMCFU   , ONLY : LCUMFU   ,LREACFU
USE YOMXFU   , ONLY : LXFU     ,LREAXFU
USE YOMDIM   , ONLY : LGPUA
USE YOMDPHY  , ONLY : NGP
USE YOMAUX   , ONLY : SPVDAUX

IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: ISHELL



!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIC

!     DUMMY LOGICAL SCALARS
LOGICAL LDFIRST





!     PROVISIONAL SPECTRAL STATE VARIABLE
CHARACTER*3 CLE
LOGICAL LLEXIST

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEFLS, IFILE, IT

!     LOCAL LOGICAL SCALARS
LOGICAL :: LDINOR, LDSPOR, LLINOR, LLSPOR


INTERFACE
#include "suspec.h"
#include "sugridf.h"
END INTERFACE

!----------------------------------------------------------------------

INQUIRE(FILE="atcp.alad",EXIST=LLEXIST)
IF (LLEXIST) THEN
  IT=ISHELL("./atcp.alad")
ENDIF

!*    1. Read the spectral fields :
!        ------------------------

IF (LFPART2) THEN
  IFILE=5
ELSE
  IF (LDFIRST) THEN
    IFILE=0
  ELSE
    IFILE=9
  ENDIF
ENDIF

IF (.NOT.(LDFIRST)) THEN
  IEFLS=KFIC-1
!ms
!ms  special LBC file for incremental DFI (-6h)
!ms
  IF ( IEFLS == -1 ) IEFLS=999
!ms
  WRITE(CLE,'(I3.3)') IEFLS
  CEFNLSH=CEFNLSH(1:13)//CLE
ENDIF

IF (KFIC /= 8.OR.NCONF /= 701) THEN
  IF (LFPART2) THEN
      CALL SPECFITADM
  ENDIF
  LLINOR=.TRUE.
  CALL SUSPEC(LDFIRST,IFILE,SPVOR,SPDIV,SPT,SPQ,SPO3,SPW,SPS,&
   &SPSPD,SPSVD,SPVDAUX,SPSV,SPSP,SPOR,SPUB,SPVB,&
   &LLINOR,LLSPOR)
ENDIF

!*    2. Read gridpoint fields :
!        ---------------------

IF (LREASUR.AND.LDFIRST.AND.NGP>0) THEN
  CALL SUGRIDF(LDFIRST,KFIC,SPOR,LDINOR,LDSPOR)
ENDIF
IF (LREACFU.AND.LCUMFU.AND.LDFIRST) THEN
  IF (LFPART2) THEN
    CALL SUGRCFU(IFILE)
  ELSE
    IF(LFBDAP) THEN
      CALL SUGRCFU(0)
    ELSE
      CALL SUGRCFU(6)
    ENDIF
  ENDIF
ENDIF
IF (LREAXFU.AND.LXFU.AND.LDFIRST) THEN
  IF (LFPART2) THEN
    CALL SUGRXFU(IFILE)
  ELSE
    IF (LFBDAP) THEN
      CALL SUGRXFU(0)
    ELSE
      CALL SUGRXFU(7)
    ENDIF
  ENDIF
ENDIF

!*    3. Read gridpoint upper air fields
!        -------------------------------

IF (LGPUA) THEN
  CALL SUGRIDU(IFILE)
ENDIF

!*    4. Compute spectral coefficients of 'TV'
!        -------------------------------------

IF (LSPRT) THEN
  call abor1('ELSIRF: LSPRT not yet implemented')
  CALL ESPECRT(0)
ENDIF

RETURN
END SUBROUTINE ELSIRF
