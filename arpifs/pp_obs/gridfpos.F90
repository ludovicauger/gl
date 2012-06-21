SUBROUTINE GRIDFPOS(LDCFU,LDPHYX,LDRQCFU,LDRQPHYX,LDLAG)

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LFPART2  ,NSTOP    ,LARPEGEF ,LALLOPR
USE YOMFPDIM , ONLY : NFPPHYB  ,NFPXFUB  ,NFPCFUB  ,NFPFBUF
USE YOMDPHY  , ONLY : NCSS
USE YOMFPC   , ONLY : WSXI     ,WDXI     ,WSXO     ,WDXO
USE YOMPFPB  , ONLY : NLENPFPBL,GPFPBUF,NSTAPFPB
USE YOMPHY   , ONLY : LMPHYS
USE PTRGP0   , ONLY : MSOILB0  ,MQLINU0  ,MWRENU0
USE YOMFPG   , ONLY : LFPOSHOR, LFPEZO
USE YOMFPEZO , ONLY : NFPROMEL ,NFPEBLKS ,NSTAFPAUX,GFPAUXBUF,NSTAEFPB ,&
           &NSTAEPFPB,EZOBUF ,NLENAUXFPBL,NLENEPFPBL
USE PTRFPB2  , ONLY : NFPVT0
USE YOMCT3   , ONLY : NSTEP
USE YOMFPSC2 , ONLY : NFPROMAL ,NFPTBSRL
USE TRAJECTORY, ONLY: LTRAJSAVE, LTRAJSAVE_CST, LTRAJSAVE_SLAG, LTRAJSAVE_PHYS

#ifdef DOC

!**** *GRIDFPOS*  - Full Post-Processing on grid point fields

!     PURPOSE.
!     --------
!        Performs horizontal post-processing on physical fields and
!        fluxes

!**   INTERFACE.
!     ----------
!       *CALL* *GRIDFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!           LDCFU   : Post-processing on cumulated fluxes
!           LDPHYX  : Post-processing on physical fields or instantaneous fluxes
!           LDLAG   : Post-processing physics fields if called in lagged mode
!           LDRQCFU : cumulated fluxes activated
!           LDRQPHYX: Physics or instantaneous fluxes activated

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified : 95-07-24 by R. El Khatib (off-line reproductibility)
!        Modified : 95-10-30 by M.Hamrud (Changed CLCONF format)
!        Modified : 95-11-21 by R. El Khatib (buffers for off-line reproductibility)
!        Modified : 96-07-19 by R. El Khatib (clean up call to maxgpfv)
!        Modified : 96-08-06 by R. El Khatib (preprocessing of precipitation fields)
!        Modified : K. YESSAD (MARCH 1997): parallelisation of FULL-POS.
!        Modified : 97-08-15 by N. Wedi (LDLAG)
!        Modified : 98-01-28 by R. El Khatib (Modularity : PREGPFPOS)
!        Modified : 98-09-11 by R. El Khatib (modify fluxes only if LFPOSHOR)
!        Modified : 98-09-16 by G. Radnoti   ezone computations
!        Modified : 99-02-19 by R. El Khatib (EZOBUF allocated/released here) ; 
!                                             FPEZO2H called with CLIOCONF
!    R. El Khatib : 00-07-27 Compute and save aux. buffer anytime ; special conf 'G'
!    R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

LOGICAL, INTENT(IN) :: LDCFU, LDLAG, LDPHYX, LDRQCFU, LDRQPHYX

CHARACTER*9 CLCONF
CHARACTER*1 CLIOCONF

INTEGER_M :: IFLDS

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCFU, LLXFU           ! To find which part of pp. should be activated
LOGICAL :: LLPHY, LLAUX           ! To find which part of pp. should be activated
LOGICAL :: LLBEFORE               ! =.T. before in-line post-processing
LOGICAL :: LLLXFU, LLLPHY         ! To save model data before post-processing
LOGICAL :: LLTRAJSAVE, LLTRAJSAVE_CST, LLTRAJSAVE_SLAG, LLTRAJSAVE_PHYS

!-----------------------------------------------------------------------------

LLTRAJSAVE=LTRAJSAVE
LLTRAJSAVE_CST =LTRAJSAVE_CST
LLTRAJSAVE_SLAG=LTRAJSAVE_SLAG
LLTRAJSAVE_PHYS=LTRAJSAVE_PHYS
LTRAJSAVE=.false.
LTRAJSAVE_CST =.false.
LTRAJSAVE_SLAG=.false.
LTRAJSAVE_PHYS=.false.

LLPHY=(NFPPHYB > 0).AND.LDPHYX
LLXFU=(NFPXFUB > 0).AND.LDRQPHYX.AND.LDPHYX
LLCFU=(NFPCFUB > 0).AND.LDRQCFU.AND.LDCFU
LLAUX=NFPVT0 > 0

! Auxilary buffer can contain physical surface fields or instantaneous fluxes : 
LLLPHY=LLPHY.OR.LLAUX
LLLXFU=LLXFU.OR.LLAUX

IF (LLPHY.OR.LLXFU.OR.LLCFU.OR.LLAUX) THEN


!*       1. SAVE MODEL GRID-POINT DATA AND PACK CURRENT DATA 
!           ------------------------------------------------

  IF (NSTOP > 0.AND..NOT.LFPART2) THEN
    LLBEFORE=.TRUE.
    CALL PREGPFPOS(LLBEFORE,LLLPHY,LLLXFU,LLCFU)
  ENDIF


!*       2. MODIFY PRECIPITATIONS FIELDS
!           ----------------------------

  IF (LFPOSHOR) THEN
    IF (LLCFU) THEN
      CALL FPMODCFU
    ENDIF
    IF (LLXFU) THEN
      CALL FPMODXFU
    ENDIF
  ENDIF


!*       3. COMPUTE MAX. VALUES RELATED TO SOIL MOISTURE
!           --------------------------------------------

!*       3.1 COMPUTE INPUT MAX. VALUES RELATED TO SOIL MOISTURE

  WSXI=_ONE_
  WDXI=_ONE_
  IF (LMPHYS) THEN
    CALL MAXGPFV(MWRENU0,WSXI)
    CALL MAXGPFV(MQLINU0,WDXI)
  ENDIF
  WSXO=WSXI
  WDXO=WDXI

!*       4. PERFORM POST-PROCESSING ON AUXILARY FIELDS
!           ------------------------------------------

  IF (LLAUX) THEN

!*       4.1 Allocate buffer

    IF (.NOT.ALLOCATED(GFPAUXBUF)) THEN
      ALLOCATE(NSTAFPAUX(NFPTBSRL))
      CALL SUFPSC2B(NFPVT0,NSTAFPAUX,NLENAUXFPBL,NFPROMAL,NFPTBSRL)
      ALLOCATE(GFPAUXBUF(NLENAUXFPBL))
      IF (LALLOPR) THEN
        WRITE(NULOUT,9990) 'NSTAFPAUX ',SIZE(NSTAFPAUX),SHAPE(NSTAFPAUX)
        WRITE(NULOUT,9990) 'GFPAUXBUF ',SIZE(GFPAUXBUF),SHAPE(GFPAUXBUF)
      ENDIF
    ENDIF

!*       4.2 Compute

    CLCONF(1:9)='0000G0000'
    WRITE(NULOUT,'('' NSTEP ='',I6,'' SCAN2H  '',A5)') NSTEP,CLCONF(3:7)
    CALL SCAN2H(CLCONF)

  ENDIF


!*       5. PERFORM POST-PROCESSING ON MAIN FIELDS
!           --------------------------------------

  IF (LLPHY.OR.LLXFU.OR.LLCFU) THEN

!*       5.1 Allocate buffers

    IFLDS=NFPFBUF
    ALLOCATE(NSTAPFPB(NFPTBSRL))
    CALL SUFPSC2B(IFLDS,NSTAPFPB,NLENPFPBL,NFPROMAL,NFPTBSRL)
    ALLOCATE(GPFPBUF(NLENPFPBL))
    IF (LALLOPR) THEN
      WRITE(NULOUT,9990) 'NSTAPFPB ',SIZE(NSTAPFPB),SHAPE(NSTAPFPB)
      WRITE(NULOUT,9990) 'GPFPBUF  ',SIZE(GPFPBUF),SHAPE(GPFPBUF)
    ENDIF
    IF (LFPEZO) THEN
      ALLOCATE(NSTAEPFPB(NFPEBLKS))
      CALL SUFPSC2B(IFLDS,NSTAEPFPB,NLENEPFPBL,NFPROMEL,NFPEBLKS)
      ALLOCATE(EZOBUF(NLENEPFPBL))
      IF (LALLOPR) THEN
        WRITE(NULOUT,9990) 'NSTAEPFPB ',SIZE(NSTAEPFPB),SHAPE(NSTAEPFPB)
        WRITE(NULOUT,9990) 'EZOBUF    ',SIZE(EZOBUF),SHAPE(EZOBUF)
      ENDIF
    ENDIF
  
!*       5.2 Compute

    CLCONF(1:9)='0000P0000'
    WRITE(NULOUT,'('' NSTEP ='',I6,'' SCAN2H  '',A5)') NSTEP,CLCONF(3:7)
    CALL SCAN2H(CLCONF)
    CLIOCONF='I'
    IF (LFPEZO) THEN
      WRITE(NULOUT,'('' NSTEP ='',I6,'' FPEZO2H '',A1)') NSTEP,CLIOCONF
      CALL FPEZO2H(CLIOCONF)
    ENDIF

!*       5.3 Compute & write out to file

    IF (LARPEGEF) THEN
      CALL WRHFP(CLIOCONF)
    ELSE
      IF( LDLAG ) THEN
        CALL WRMLFPL(CLIOCONF)
      ELSE
        CALL WRMLFP(CLIOCONF)
      ENDIF
    ENDIF

!*       5.4 Release buffers

    DEALLOCATE(GPFPBUF,NSTAPFPB)
    IF (LALLOPR) THEN
      WRITE(NULOUT,9991) 'GPFPBUF  '
      WRITE(NULOUT,9991) 'NSTAPFPB '
    ENDIF
    IF (LFPEZO) THEN
      DEALLOCATE(EZOBUF,NSTAEPFPB)
      IF (LALLOPR) THEN
        WRITE(NULOUT,9991) 'EZOBUF   '
        WRITE(NULOUT,9991) 'NSTAEPFPB'
      ENDIF
    ENDIF

  ENDIF

!*       7. RECOVER MODEL GRID-POINT DATA
!           -----------------------------

  IF (NSTOP > 0.AND..NOT.LFPART2) THEN
    LLBEFORE=.FALSE.
    CALL PREGPFPOS(LLBEFORE,LLLPHY,LLLXFU,LLCFU)
  ENDIF

ENDIF

LTRAJSAVE=LLTRAJSAVE
LTRAJSAVE_CST =LLTRAJSAVE_CST
LTRAJSAVE_SLAG=LLTRAJSAVE_SLAG
LTRAJSAVE_PHYS=LLTRAJSAVE_PHYS

! ---------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)
9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')

RETURN
END SUBROUTINE GRIDFPOS
