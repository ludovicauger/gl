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
!        R. El Khatib : 02-02-19 SPECFITADM rewritten
!        Modified : G. Hello 03-09-19 call to gnhpdvdconv with LNHDYN
!        Modified : G. Radnoti 03-10-02 LGPUA replaced by YGFL%NUMGPFLDS>0 
!-----------------------------------------------------------------------

#include "tsmbkind.h"

USE YEMOP    , ONLY : CEFNLSH
USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPGFL      ,&
            &SPSPD    ,SPSVD    ,&
            &SPSP     ,SPOR     ,SPUB     ,SPVB
USE YOMPHY   , ONLY : LREASUR
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NCONF    ,LFPART2  ,LSPRT    ,LFBDAP,&
             &LNHDYN
USE YOMCFU   , ONLY : LCUMFU   ,LREACFU
USE YOMXFU   , ONLY : LXFU     ,LREAXFU
USE YOMDPHY  , ONLY : NGP
USE YOMAUX   , ONLY : SPVDAUX
USE YOM_YGFL , ONLY : YGFL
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

IF (LDFIRST) THEN
  IFILE=0
ELSE
  IFILE=9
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
    RETURN
  ENDIF
  LLINOR=.TRUE.
  CALL SUSPEC(LDFIRST,IFILE,SPVOR,SPDIV,SPT,SPGFL,&
   &SPSPD,SPSVD,SPVDAUX,SPSP,SPOR,SPUB,SPVB,&
   &LLINOR,LLSPOR)
ENDIF

!*    2. Read gridpoint fields :
!        ---------------------

IF (LREASUR.AND.LDFIRST.AND.NGP>0) THEN
  CALL SUGRIDF(LDFIRST,KFIC,SPOR,LDINOR,LDSPOR)
ENDIF
IF (LREACFU.AND.LCUMFU.AND.LDFIRST) THEN
  IF(LFBDAP) THEN
    CALL SUGRCFU(0)
  ELSE
    CALL SUGRCFU(6)
  ENDIF
ENDIF
IF (LREAXFU.AND.LXFU.AND.LDFIRST) THEN
  IF (LFBDAP) THEN
    CALL SUGRXFU(0)
  ELSE
    CALL SUGRXFU(7)
  ENDIF
ENDIF

!*    3. Read gridpoint upper air fields
!        -------------------------------

IF ( YGFL%NUMGPFLDS>0 ) THEN
  CALL SUGRIDU(IFILE)
ENDIF
!*    4. Convert PD,VD for NH runs
!        -------------------------
IF (LNHDYN) THEN
         IF (.NOT.LFPART2) THEN
!     Inside the post-processing the variables are not scaled
!     in order to remain independent from the model SI scheme.
         CALL GNHPDVDCONV(.FALSE.)
         ENDIF
ENDIF
!*    5. Compute spectral coefficients of 'TV'
!        -------------------------------------

IF (LSPRT) THEN
  CALL ESPECRT(0)
ENDIF

RETURN
END SUBROUTINE ELSIRF
