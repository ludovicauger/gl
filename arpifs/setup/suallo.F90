#ifdef VPP
!OCL SCALAR
#endif
SUBROUTINE SUALLO(YDGEOMETRY)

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
!      K. Yessad (July): call to SUALDYN moved in SUDYN.
!      JJMorcrette 20130805 MACC-derived aerosol climatology
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LECMWF, LALLOPR
USE YOMLUN   , ONLY : NULOUT
USE YOMDPHY  , ONLY : YRDPHY
USE YOMTOPH  , ONLY : YRTOPH
USE YOMPHY   , ONLY : YRPHY
USE YOEAERD  , ONLY : YREAERD
USE YOERAD   , ONLY : YRERAD
USE YOMAERD15, ONLY : YRAERD15
USE YOEOVLP  , ONLY : YREOVLP
USE YOECLD   , ONLY : YRECLD
USE YOEPHY   , ONLY : YREPHY
USE YOMOZO   , ONLY : YROZO
USE OML_MOD  , ONLY : OML_INIT_LOCK

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
INTEGER(KIND=JPIM) :: IU

LOGICAL ::  LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUALLO',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NDGENG=>YDDIM%NDGENG, NDGSAG=>YDDIM%NDGSAG, &
 & NVCLIS=>YRDPHY%NVCLIS, NTOZ2D=>YRDPHY%NTOZ2D, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & LRRMES=>YRPHY%LRRMES, LAGPHY=>YREPHY%LAGPHY)

!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

!*       1.1   GRID POINT FIELDS.

LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
IF (LLP) WRITE(NULOUT,'('' SUALLO PRINTOUTS '')')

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

ALLOCATE(YRECLD%CETA(NFLEVG))
IF(LLP)WRITE(IU,9) 'CETA     ',SIZE(YRECLD%CETA),SHAPE(YRECLD%CETA)
ALLOCATE(YREAERD%CVDAES(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAES   ',SIZE(YREAERD%CVDAES),SHAPE(YREAERD%CVDAES)
ALLOCATE(YREAERD%CVDAEL(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEL   ',SIZE(YREAERD%CVDAEL),SHAPE(YREAERD%CVDAEL)
ALLOCATE(YREAERD%CVDAEU(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEU   ',SIZE(YREAERD%CVDAEU),SHAPE(YREAERD%CVDAEU)
ALLOCATE(YREAERD%CVDAED(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAED   ',SIZE(YREAERD%CVDAED),SHAPE(YREAERD%CVDAED)

ALLOCATE(YRAERD15%CVDAES15(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAES15 ',SIZE(YRAERD15%CVDAES15),SHAPE(YRAERD15%CVDAES15)
ALLOCATE(YRAERD15%CVDAEL15(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEL15 ',SIZE(YRAERD15%CVDAEL15),SHAPE(YRAERD15%CVDAEL15)
ALLOCATE(YRAERD15%CVDAEU15(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEU15 ',SIZE(YRAERD15%CVDAEU15),SHAPE(YRAERD15%CVDAEU15)
ALLOCATE(YRAERD15%CVDAED15(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAED15 ',SIZE(YRAERD15%CVDAED15),SHAPE(YRAERD15%CVDAED15)
ALLOCATE(YRAERD15%CVDAEF15(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEF15 ',SIZE(YRAERD15%CVDAEF15),SHAPE(YRAERD15%CVDAEF15)

ALLOCATE(YRERAD%CVDAESS(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAESS  ',SIZE(YRERAD%CVDAESS),SHAPE(YRERAD%CVDAESS)
ALLOCATE(YRERAD%CVDAEDU(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEDU  ',SIZE(YRERAD%CVDAEDU),SHAPE(YRERAD%CVDAEDU)
ALLOCATE(YRERAD%CVDAEOM(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEOM  ',SIZE(YRERAD%CVDAEOM),SHAPE(YRERAD%CVDAEOM)
ALLOCATE(YRERAD%CVDAEBC(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAEBC  ',SIZE(YRERAD%CVDAEBC),SHAPE(YRERAD%CVDAEBC)
ALLOCATE(YRERAD%CVDAESU(NFLEVG+1))
IF(LLP)WRITE(IU,9) 'CVDAESU  ',SIZE(YRERAD%CVDAESU),SHAPE(YRERAD%CVDAESU)

ALLOCATE(YREOVLP%RA1OVLP(NFLEVG))
IF(LLP)WRITE(IU,9) 'RA1OVLP  ',SIZE(YREOVLP%RA1OVLP),SHAPE(YREOVLP%RA1OVLP)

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
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUALLO',1,ZHOOK_HANDLE)
END SUBROUTINE SUALLO
