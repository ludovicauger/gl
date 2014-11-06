#ifdef VPP
!OCL SCALAR
#endif
SUBROUTINE SUALLO

!**** *SUALLO * - Routine to allocate space for global variables

!     Purpose.
!     --------
!           Allocate space for the global fields.

!**   Interface.
!     ----------
!        *CALL* *SUALLO*

!     Explicit arguments :  None
!     --------------------
!        Called by SU0YOMA.

!     Implicit arguments :
!     --------------------
!        Pointers of comdecks

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-26

!     Modifications.
!     --------------
!      C.Fischer, L. Gaytandjieva 01-04-02 remove allocation of tendchk
!      Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!       semi-lag advection of vertical divergence in the NH model.
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      Modified 02-08-14 by Y.Tremolet: moved SUALCTV to SU0YOMB
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified 04-09-15 by F.Bouyssel: allocation of STPREH
!      M.Hamrud      01-Jul-2006 Revised surface fields
!      K. Yessad 15-May-2006: memory optimisations for stretched geometry
!      M. Bellus 28-Sep-2006: ALARO-0 phasing (Smith RH for Lopez scheme)
!      N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!      30-Jun-2008 J. Masek   Auxiliary quantities for SLHD interpolators.
!      K. Yessad (Sep 2008): LREGETA -> LREGETA + LVFE_REGETA.
!      A. Fouilloux (sep 2009) : remove call to sualobs
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived types TVAB, TVETA, TVSLETA, TCSGLEG
!      R. El Khatib 10-Aug-2011 NIOLEVG management
!      K. Yessad (Apr 2012): allocation of NVAUTF and NVAUTH moved in SUVERT.
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LECMWF, NPRINTLEV, LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDPHY  , ONLY : YRDPHY
USE YOMTOPH  , ONLY : YRTOPH
USE YOMPHY   , ONLY : YRPHY
USE YOEAERD  , ONLY : CVDAES, CVDAEL, CVDAEU, CVDAED
USE YOMAERD15, ONLY : CVDAES15, CVDAEL15, CVDAEU15, CVDAED15, CVDAEF15
USE YOEOVLP  , ONLY : RA1OVLP
USE YOECLD   , ONLY : CETA
USE YOEPHY   , ONLY : LAGPHY
USE YOMOZO   , ONLY : YROZO
USE OML_MOD  , ONLY : OML_INIT_LOCK
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IU

LOGICAL ::  LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "sualdyn.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUALLO',0,ZHOOK_HANDLE)
ASSOCIATE(NDGENG=>YRDIM%NDGENG, NDGSAG=>YRDIM%NDGSAG, &
 & NVCLIS=>YRDPHY%NVCLIS, NTOZ2D=>YRDPHY%NTOZ2D, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & LRRMES=>YRPHY%LRRMES)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

!*       1.1   GRID POINT FIELDS.

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
IF (LLP) WRITE(NULOUT,'('' SUALLO PRINTOUTS '')')


!*       1.9   DYNAMICS

CALL SUALDYN

!*       1.16  PHYSICS

IF (LRRMES.AND..NOT.LAGPHY) THEN
  ALLOCATE(YRTOPH%RMESOU(NFLEVG))
  IF(LLP)WRITE(IU,9) 'RMESOU   ',SIZE(YRTOPH%RMESOU),SHAPE(YRTOPH%RMESOU)
  ALLOCATE(YRTOPH%RMESOT(NFLEVG))
  IF(LLP)WRITE(IU,9) 'RMESOT   ',SIZE(YRTOPH%RMESOT),SHAPE(YRTOPH%RMESOT)
  ALLOCATE(YRTOPH%RMESOQ(NFLEVG))
  IF(LLP)WRITE(IU,9) 'RMESOQ   ',SIZE(YRTOPH%RMESOQ),SHAPE(YRTOPH%RMESOQ)
ENDIF


!*       1.18  EC PHYSICS CONSTANTS.

ALLOCATE(CETA(NFLEVG))
IF(LLP)WRITE(IU,9) 'CETA     ',SIZE(CETA),SHAPE(CETA)
ALLOCATE(CVDAES(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAES   ',SIZE(CVDAES),SHAPE(CVDAES)
ALLOCATE(CVDAEL(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEL   ',SIZE(CVDAEL),SHAPE(CVDAEL)
ALLOCATE(CVDAEU(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEU   ',SIZE(CVDAEU),SHAPE(CVDAEU)
ALLOCATE(CVDAED(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAED   ',SIZE(CVDAED),SHAPE(CVDAED)
ALLOCATE(CVDAES15(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAES15 ',SIZE(CVDAES15),SHAPE(CVDAES15)
ALLOCATE(CVDAEL15(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEL15 ',SIZE(CVDAEL15),SHAPE(CVDAEL15)
ALLOCATE(CVDAEU15(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEU15 ',SIZE(CVDAEU15),SHAPE(CVDAEU15)
ALLOCATE(CVDAED15(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAED15 ',SIZE(CVDAED15),SHAPE(CVDAED15)
ALLOCATE(CVDAEF15(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEF15 ',SIZE(CVDAEF15),SHAPE(CVDAEF15)
ALLOCATE(RA1OVLP(NFLEVG))
IF(LLP)WRITE(IU,9) 'RA1OVLP  ',SIZE(RA1OVLP),SHAPE(RA1OVLP)

!*       1.20  CLIMATOLOGICAL PHYSICS FIELDS

IF (LECMWF) THEN
  IF(NVCLIS*NTOZ2D > 0) THEN
    ALLOCATE(YROZO%TOZ2DG(NFLEVG*NVCLIS*NTOZ2D,NDGSAG:NDGENG))
    IF(LLP)WRITE(IU,9) 'TOZ2DG   ',SIZE(YROZO%TOZ2DG),SHAPE(YROZO%TOZ2DG)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       2.    ALLOCATE SPACE FOR ANALYSIS JOBS: CONT. VAR., COST FUNCTION,
!              ------------------------------------------------------------
!              OBSERVATIONS,GUESS.
!              -------------------


! Initialise lock of OpenMP
CALL OML_INIT_LOCK()

!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALLO',1,ZHOOK_HANDLE)
END SUBROUTINE SUALLO
