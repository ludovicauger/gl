SUBROUTINE PKSPECA(YDGEOMETRY,PSPEC,KFIELDG)

!**** *PKSPECA*  - PACK SPECTRAL DATA THROUGH ARPEGE FILE

!     PURPOSE.
!     --------
!        To pack model spectral fields by writing to, then reading from a
!         file ARPEGE
!        In SM version : loop on all fields to write & read back
!        In DM version : Fields are distributed between the processors ; 
!        Each processor performs its own loop on fields to write & read back
!        on a local file.

!**   INTERFACE.
!     ----------
!       *CALL* *PKSPECA*

!        EXPLICIT ARGUMENTS
!        --------------------
!        PSPEC   : (Local) spectral fields array
!        KFIELDG : actual number of fields in spectral array

!        IMPLICIT ARGUMENTS
!        --------------------
!        None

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
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-03-16 No I/O in packing ; (LELAM and NGRSP) moved to PRESPFPOS
!      Modified : 01-03-20 S. Ivatek-Sahdan call DIWRSPE -> call DIWRSPE0
!                                         & call DISSPEC -> call DISSPEC0
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      D. Paradis & R. El Khatib : 04-07-22 GRIBEX
!      R. El Khatib & O.Spaniel : B_level + fullpos inline, correction
!      R. El Khatib, thanks to Alex Deckmin 12-Jan-2009 Bugfix for large
!                    number of mpi tasks
!      R. El Khatib 07-Aug-2009 Bugfix for GRIB 1 encoding
!      R. El Khatib 25-Mar-2010 Reduce communications overhead
!      P.Marguinaud 28-May-2010 Change SUMPIOH interface
!      P.Marguinaud 11-Sep-2012 Use DIWRSPEC_MOD instead of DIWRSPE0
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!      R. El khatib 16-May-2014 Optimization of in-line/off-line post-processing reproducibility
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NSCRTCH
USE YOMOPH0  , ONLY : CNMCA
USE YOMMP0   , ONLY : NPRTRW, MYPROC, MYSETV
USE YOMCT0   , ONLY : LELAM

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KFIELDG
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPEC(:,:) 
INTEGER(KIND=JPIM), PARAMETER :: JPFAOVRSZ=2

REAL(KIND=JPRB), ALLOCATABLE :: ZSPECBUF(:,:), ZVALCO(:), ZBUF1(:,:)
REAL(KIND=JPRB) :: ZSPFILE(1,YDGEOMETRY%YRDIM%NSEFRE)

INTEGER(KIND=JPIM) :: IFIELDS, IREP, JF, INBARI, INOMA, ILONGA
INTEGER(KIND=JPIM) :: INGRIB, INBPDG, INBCSP, ISTRON, IPUILA, IDMOPL
INTEGER(KIND=JPIM) :: ISPEC2G, IFLDS, ISETW
INTEGER(KIND=JPIM), ALLOCATABLE :: ITO(:), IVSET(:)


CHARACTER(LEN=16) :: CLSCRTCH, CLNOMA
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "spreord.intfb.h"
#include "set2pe.intfb.h"

#include "trans_inq.h"
#include "etrans_inq.h"
#include "gath_spec.h"
#include "egath_spec.h"
#include "dist_spec.h"
#include "edist_spec.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('PKSPECA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NSEFRE=>YDDIM%NSEFRE, NSPEC2=>YDDIM%NSPEC2, NSPEC2G=>YDDIM%NSPEC2G, &
 & NPOSSP=>YDMP%NPOSSP)
!     ------------------------------------------------------------------

!*       1. SETUP DISTRIBUTION
!           ------------------

IFLDS=KFIELDG

ALLOCATE(ITO(IFLDS))
ALLOCATE(IVSET(IFLDS))
DO JF=1,IFLDS
  IVSET(JF)=MYSETV
  ISETW=MOD(JF-1,NPRTRW)+1
  CALL SET2PE(ITO(JF),0,0,ISETW,MYSETV)
ENDDO
IFIELDS=COUNT(ITO==MYPROC)


!*       2. GATHER FIELDS
!           -------------

IF (LELAM) THEN
  CALL ETRANS_INQ(KSPEC2G=ISPEC2G)
  ALLOCATE(ZSPECBUF(ISPEC2G,IFIELDS))
  CALL EGATH_SPEC(PSPECG=ZSPECBUF,KFGATHG=IFLDS,KTO=ITO,KVSET=IVSET,PSPEC=PSPEC,LDIM1_IS_FLD=.FALSE.)
ELSE
  CALL TRANS_INQ(KSPEC2G=ISPEC2G)
  ALLOCATE(ZSPECBUF(ISPEC2G,IFIELDS))
  CALL GATH_SPEC(PSPECG=ZSPECBUF,KFGATHG=IFLDS,KTO=ITO,KVSET=IVSET,PSPEC=PSPEC,LDIM1_IS_FLD=.FALSE.)
ENDIF

!*       3.PACK THEN UNPACK DATA
!          ---------------------

IF (IFIELDS > 0) THEN
  ALLOCATE(ZVALCO(ISPEC2G+JPFAOVRSZ))
  INBARI=0
  CALL FANOUV(IREP,NSCRTCH,.FALSE.,CLSCRTCH,'NEW',.TRUE.,.TRUE.,1,1,INBARI,CNMCA)  
  CALL FAVEUR(IREP,NSCRTCH,INGRIB,INBPDG,INBCSP,ISTRON,IPUILA,IDMOPL)
  IF (.NOT.(INGRIB==-1 .OR. INGRIB==3)) THEN
    ALLOCATE(ZBUF1(1,ISPEC2G))
    DO JF=1,IFIELDS
      ZBUF1(1,:)=ZSPECBUF(:,JF)
      CALL SPREORD(YDGEOMETRY%YRDIM,1,ZSPFILE,ZBUF1,.FALSE.)
      CALL FACOND(IREP,NSCRTCH,'S',0,'FIELD',ZSPFILE,.TRUE.,CLNOMA,INOMA,ZVALCO,ILONGA)  
      CALL FADECO(IREP,NSCRTCH,'S',0,'FIELD',.TRUE.,CLNOMA,INOMA,ZVALCO,ILONGA,ZSPFILE)  
      CALL SPREORD(YDGEOMETRY%YRDIM,1,ZSPFILE,ZBUF1,.TRUE.)
      ZSPECBUF(:,JF)=ZBUF1(1,:)
    ENDDO
    DEALLOCATE(ZBUF1)
  ELSE
    DO JF=1,IFIELDS
      CALL FACOND(IREP,NSCRTCH,'S',0,'FIELD',ZSPECBUF(1,JF),.TRUE.,CLNOMA,INOMA,ZVALCO,ILONGA)
      CALL FADECO(IREP,NSCRTCH,'S',0,'FIELD',.TRUE.,CLNOMA,INOMA,ZVALCO,ILONGA,ZSPECBUF(1,JF))
    ENDDO
  ENDIF
  CALL FAIRNO(IREP,NSCRTCH,'DELETE')
  DEALLOCATE(ZVALCO)
ENDIF

!*       2. SCATTER FIELDS
!           --------------

IF (LELAM) THEN
  CALL EDIST_SPEC(PSPECG=ZSPECBUF,KFDISTG=IFLDS,KFROM=ITO,KVSET=IVSET,PSPEC=PSPEC,LDIM1_IS_FLD=.FALSE.)
ELSE
  CALL DIST_SPEC(PSPECG=ZSPECBUF,KFDISTG=IFLDS,KFROM=ITO,KVSET=IVSET,PSPEC=PSPEC,LDIM1_IS_FLD=.FALSE.)
ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('PKSPECA',1,ZHOOK_HANDLE)

END SUBROUTINE PKSPECA
