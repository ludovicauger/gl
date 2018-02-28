SUBROUTINE ESPFP(YDQTYPE,YDFPGEO,KFPDOM,KFPRESOL,KSPEC2,KORDER,CDNAME,KGPFIELD,KSPFIELD,KSPFIELDG,PFPBUF,PSPEC)

!**** *ESPFP*  - PRE-TREATMENT FOR FULL-POS OUTPUTS IN CASE
!                OF MODEL PLANE GEOMETRY

!     PURPOSE.
!     --------
!        To transform reduced fields into non-reduced fields before writing out
!        to FA files

!**   INTERFACE.
!     ----------
!       *CALL* *ESPFP*

!        EXPLICIT ARGUMENTS
!        ------------------
!           KFPDOM   : number of subdomains
!           KFPRESOL : spectral transforms resolution tag
!           KSPEC2   : spectral dimension
!           KORDER   : order of derivative for each fullpos field
!           CDNAME   : name of each fullpos field

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
 
!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      C. FISCHER *METEO-FRANCE*
!      ORIGINAL : 98-01-14

!     MODIFICATIONS.
!     --------------
!      M. Szczech   : 01-03-15 phasing - moving ESPFPDM into ESPFP (lmessp cleaning)
!      R. El Khatib : 01-05-04 SPDFP replaced by PSPEC
!      R. El Khatib : 03-04-17 Fullpos improvments, B-level distribution
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      O.Spaniel     Oct-2004 cleaning AL29
!      R. El Khatib 20-Aug-2012 variable spectral resolution
!                               GAUXBUF removed and replaced by HFPBUF
!      T.Dalkilic   30-Aug-2012 Map factor
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM  ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOMMP0   , ONLY : MYSETV
USE TYPE_FPRQDYNS, ONLY : TYPE_FPRQDYN
USE YOMFPGEO, ONLY : TFPGEO

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE (TYPE_FPRQDYN),  INTENT(IN) :: YDQTYPE
TYPE (TFPGEO),  INTENT(IN) :: YDFPGEO
INTEGER(KIND=JPIM), INTENT(IN) :: KFPDOM
INTEGER(KIND=JPIM), INTENT(IN) :: KFPRESOL(KFPDOM)
INTEGER(KIND=JPIM), INTENT(IN) :: KSPEC2(KFPDOM)
INTEGER(KIND=JPIM), INTENT(IN) :: KORDER(:)
CHARACTER(LEN=*),   INTENT(IN) :: CDNAME(:)
INTEGER(KIND=JPIM), INTENT(IN) :: KGPFIELD
INTEGER(KIND=JPIM), INTENT(IN) :: KSPFIELD
INTEGER(KIND=JPIM), INTENT(IN) :: KSPFIELDG
REAL(KIND=JPRB),    INTENT(INOUT) :: PFPBUF(YDFPGEO%NFPROMA,KGPFIELD,YDFPGEO%NFPBLOCS)
REAL(KIND=JPRB),    INTENT(INOUT) :: PSPEC(KSPFIELD,KSPEC2(1))

REAL(KIND=JPRB), ALLOCATABLE :: ZSPEC(:,:), ZREEL(:,:,:)

INTEGER(KIND=JPIM) :: IRESOL, JBLOC
INTEGER(KIND=JPIM) :: JI, JSE, JL, J
INTEGER(KIND=JPIM) :: IST, IEND, IJ, IORDER, ISL, IGG

INTEGER(KIND=JPIM) :: IGPG ! (Global) number of gridpoint fields to transform
INTEGER(KIND=JPIM) :: ISPG ! Global number of spectral fields to transform
INTEGER(KIND=JPIM) :: ISPL ! Local number of spectral fields to transform

INTEGER(KIND=JPIM) :: IVSETSC(KSPFIELDG), IORDSP(KSPFIELDG), IORDGP(KGPFIELD)
INTEGER(KIND=JPIM) :: ILOCB(KSPFIELD)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "edir_trans.h"
#include "einv_trans.h"

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPFP',0,ZHOOK_HANDLE)
ASSOCIATE(NFPBLOCS=>YDFPGEO%NFPBLOCS, NFPEND=>YDFPGEO%NFPEND, NFPROMA=>YDFPGEO%NFPROMA, &
 & RFPGM=>YDFPGEO%RFPGM)
!     ------------------------------------------------------------------

!*       1. Count fields to transform
!           -------------------------

WRITE(NULOUT,FMT='('' ALADIN OUTPUT MAPPING ...'')')

ISL=0
IGG=0
ISPG=0
IGPG=0
ISPL=0
DO J=1,YDQTYPE%NFPOSDYN
  IJ=YDQTYPE%NFPTRDYN(J)
  IORDER=ABS(KORDER(IJ))
  IF (IORDER > 0) WRITE(NULOUT,*) CDNAME(IJ)
  DO JL=1,YDQTYPE%ILEV(IJ)
    SELECT CASE (YDQTYPE%ISF(IJ))
    CASE (1:)
      IF (IORDER > 0) THEN
        ISPG=ISPG+1
        IF (ISPG > KSPFIELDG) CALL ABOR1('ESPFP : INTERNAL ERROR ISPG')
        IVSETSC(ISPG)=YDQTYPE%ISET(JL,IJ)
        IORDSP(ISPG)=IORDER
      ENDIF
      IF (YDQTYPE%ISET(JL,IJ)==MYSETV) THEN
        ISL=ISL+1
        IF (IORDER > 0) THEN
          ISPL=ISPL+1
          IF (ISPL > KSPFIELD) CALL ABOR1('ESPFP : INTERNAL ERROR ISPL')
          ILOCB(ISPL)=ISL
        ENDIF 
      ENDIF
    CASE DEFAULT
      IF (IORDER > 0) IGPG=IGPG+1
      IGG=IGG+1
      IF (IGG > KGPFIELD) CALL ABOR1('ESPFP : INTERNAL ERROR IGG') 
      IORDGP(IGG)=IORDER
    END SELECT
  ENDDO 
ENDDO
IF (ISL /= KSPFIELD) CALL ABOR1('ESPFP : INTERNAL ERROR ISL/KSPFIELD')
IF (IGG /= KGPFIELD) CALL ABOR1('ESPFP : INTERNAL ERROR IGG/KGPFIELD')


!*       3. Spectral fields
!           ---------------

IF (ISPG > 0) THEN

  IF (KFPDOM > 1) THEN
    CALL ABOR1('ESPFP : NOT READY FOR MULTI-SPECTRAL MAPPING')
  ELSE
    IRESOL=KFPRESOL(1)
  ENDIF
  ALLOCATE(ZSPEC(ISPL,KSPEC2(1)))
  DO J=1,ISPL
    ISL=ILOCB(J)
    DO JSE=1,KSPEC2(1)
      ZSPEC(J,JSE)=PSPEC(ISL,JSE)
    ENDDO
  ENDDO 
  ALLOCATE(ZREEL(NFPROMA,ISPG,NFPBLOCS))
  CALL EINV_TRANS(KRESOL=IRESOL,PSPSCALAR=ZSPEC,PGP=ZREEL,KPROMA=NFPROMA, &
   & KVSETSC=IVSETSC(1:ISPG))  
  DO JBLOC=1,NFPBLOCS
    IST= 1
    IEND=NFPEND(JBLOC)
    DO J=1,ISPG
      DO JI=IST,IEND
        ZREEL(JI,J,JBLOC)=ZREEL(JI,J,JBLOC)*RFPGM(JI,JBLOC)**IORDSP(J)
      ENDDO
    ENDDO
  ENDDO
  CALL EDIR_TRANS(KRESOL=IRESOL,PSPSCALAR=ZSPEC,PGP=ZREEL,KPROMA=NFPROMA, &
   & KVSETSC=IVSETSC(1:ISPG))  
  DEALLOCATE(ZREEL)
  DO J=1,ISPL
    ISL=ILOCB(J)
    DO JSE=1,KSPEC2(1)
      PSPEC(ISL,JSE)=ZSPEC(J,JSE)
    ENDDO
  ENDDO
  DEALLOCATE(ZSPEC)

ENDIF

!*       4. Gridpoint fields
!           ----------------

IF (IGPG > 0) THEN
  DO JBLOC=1,NFPBLOCS
    IST=1
    IEND=NFPEND(JBLOC)  
    DO J=1,KGPFIELD
      IF (IORDGP(J) > 0) THEN
        DO JI=IST,IEND
          PFPBUF(JI,J,JBLOC)=PFPBUF(JI,J,JBLOC)*RFPGM(JI,JBLOC)**IORDGP(J)
        ENDDO
      ENDIF
    ENDDO
  ENDDO
ENDIF

WRITE(NULOUT,FMT='(''... DONE '')')

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESPFP',1,ZHOOK_HANDLE)
END SUBROUTINE ESPFP
