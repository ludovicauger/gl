SUBROUTINE EXTGPF (KFIELDS,PGPBUF,KFLDPTP,KSTAF,PREALG,KNFL,KDIMG,KNFD,&
 &KFLDOFF,LDCOM)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTMX
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer
USE YOMFPGIND, ONLY : NFPRGPNUM, NFPRGPIND
USE YOMCT0   , ONLY : NPROC

#ifdef DOC

!**** *EXTGPF*  - extracts 2-D fields from gridpoint file

!     Purpose.
!     --------
!     Write out the model level fileds of the model
!     gridpoint buffer. Performs a transpose from ordering by the
!     NPROMA based packets used in the gridpoint calculations
!     to an ordering by fields. The result is in the form of an
!     array PREALG dimensioned PREALG(KDIMG,KNFL) containing
!     the extracted fields stored from the north pole to the south
!     (poles excluded) stored in a compact way taking into
!     account the reduced grid. The result is suitable for being
!     fed directly to the output routines (FAIENC) or grib packing
!     routines (GRIBEX)

!**   Interface.
!     ----------
!        *CALL* *EXTGPF(...)

!        Explicit arguments :
!        --------------------

!        KFIELDS   - number of fields to be extracted from wrk file
!        PGPBUF    - memory buffer ( used in case of no real IO)
!        KFLDPTP   - array of field pointers for extraction
!        KSTAF     - first field to be extracted
!        PREALG    - extracted fields (output)
!        KNFL      - (local) number of global field treated by my proc.
!        KDIMG     - first dimension of output array PREALG
!        KNFD      - number of fields for each processor
!        KFLDOFF   - offset before the first global field belonging to my proc.
!        LDCOM     - .TRUE. if communications included

!        Implicit arguments :      None
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS


!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-10-01
!        M.Hamrud : 95-10-15 Interface block
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         -> polar values are not computed and stored any longer, only
!            non polar values are stored in the elements 1 to NGPTOTG of PREALG.
!    R. El Khatib : 99-12-28 remove poles rows
!    R. El Khatib : 00-11-02 Optional communications included so the output 
!     array can really be a global output array 
!    R. El Khatib : 01-01-17 Remove SM aspect
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


TYPE(gridpoint_buffer), INTENT(IN)  :: PGPBUF
INTEGER_M,INTENT(IN)  :: KFIELDS,KSTAF,KNFL,KDIMG
INTEGER_M,INTENT(IN)  :: KFLDPTP(PGPBUF%IFIELDS)
INTEGER_M,INTENT(IN)  :: KNFD(NPROC), KFLDOFF(NPROC)
LOGICAL,  INTENT(IN)  :: LDCOM
REAL_B   ,INTENT(OUT) :: PREALG(KDIMG,KNFL)



! === END OF INTERFACE BLOCK ===
REAL_B :: ZGPP(NPROMA,PGPBUF%IFIELDS)
REAL_B :: ZREALL(NGPTOT,KFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IGL1, IGL2, IGLEN, IGLST, &
             &INDEX, IPCT, IROF, IST, JF, JGL, &
             &JJPCT, JLON, JKGLO, JROF


INTERFACE
#include "sc2rdg.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.     COPY FROM NPROMA FORMAT TO FIELD FORMAT 
!               ----------------------------------------

IST=1
IPCT=1
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(PGPBUF,IPCT,JKGLO,IST,IEND,ZGPP)
  DO JF=1,KFIELDS
    DO JROF=IST,IEND
      ZREALL(JROF+JKGLO-1,JF)=ZGPP(JROF,KFLDPTP(JF+KSTAF-1))
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LDCOM) THEN

!*       2. DISTRIBUTE FIELDS TO "I/O" PROCESSORS
!           -------------------------------------

! (for post-processing only here, but it can easily be generalized)

  CALL DIWRGRFP(PREALG,ZREALL,KFIELDS,KDIMG,NGPTOT,NGPTOTMX,&
   &NFPRGPIND,NFPRGPNUM,KNFL,KNFD,KFLDOFF)

ELSE
 
  DO JF=1,KFIELDS
    PREALG(1:NGPTOT,JF)=ZREALL(1:NGPTOT,JF)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EXTGPF
