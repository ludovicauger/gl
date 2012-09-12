SUBROUTINE ESPFP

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
!        --------------------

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
!      R. El Khatib : 01-05-04 SPDFP replaced by SPBFP
!      R. El Khatib : 03-04-17 Fullpos improvments, B-level distribution
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      O.Spaniel     Oct-2004 cleaning AL29
!      R. El Khatib 20-Aug-2012 variable spectral resolution
!                               GAUXBUF removed and replaced by HFPBUF
!      T.Dalkilic   30-Aug-2012 Map factor
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM  ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOMAFN    ,ONLY : TFP_DYNDS
USE YOMVPOS   ,ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN ,MYSFSET
USE YOMFP4L   ,ONLY : NDYNFPL  ,NFPSPBL  ,NFPSPBG
USE YOMFPC    ,ONLY : NFPDOM
USE YOMFPTRANS,ONLY : NFPRESOL
USE YOMFPSP   ,ONLY : SPBFP
USE YOMDFPB  , ONLY : HFPBUF   ,NSTAHFPB
USE YOMFPDIM , ONLY : NFPAUXB
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPSTART ,NFPEND, NFPROMA
USE YOMRFPDS , ONLY : NRFPOS, MFPGMO
USE YOMRFPB  , ONLY : RFPBUF   ,NSTARFPB

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB), ALLOCATABLE :: ZSPEC(:,:), ZREEL(:,:,:), ZGP(:,:), ZFPGM(:,:)
REAL(KIND=JPRB)              :: ZRFP(NFPROMA,NRFPOS)

INTEGER(KIND=JPIM) :: IRESOL, JBLOC, JFP
INTEGER(KIND=JPIM) :: JI, JSE, JL, J, IFPSPB, ISPEC2
INTEGER(KIND=JPIM) :: IST, IEND, IJ, IORDER, ISL, IGG

INTEGER(KIND=JPIM) :: IGPG ! (Global) number of gridpoint fields to transform
INTEGER(KIND=JPIM) :: ISPG ! Global number of spectral fields to transform
INTEGER(KIND=JPIM) :: ISPL ! Local number of spectral fields to transform

INTEGER(KIND=JPIM) :: IVSETSC(NFPSPBG), IORDSP(NFPSPBG), IORDGP(NDYNFPL)
INTEGER(KIND=JPIM), ALLOCATABLE :: ILOCB(:)
LOGICAL :: LLETRANS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "etrans_inq.h"
#include "edir_trans.h"
#include "einv_trans.h"
END INTERFACE

#include "abor1.intfb.h"
#include "sc2rdgfp.intfb.h"
#include "sc2wrgfp.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPFP',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1. Count fields to transform
!           -------------------------

WRITE(NULOUT,FMT='('' ALADIN OUTPUT MAPPING ...'')')

IF (ALLOCATED(SPBFP)) THEN
  IFPSPB=SIZE(SPBFP,DIM=1)
ELSE
  IFPSPB=0
ENDIF
IF (IFPSPB /= NFPSPBL) THEN
  CALL ABOR1('ESPFP INTERNAL ERROR : SPBFP IS ALLOCATED BUT NFPSPBL=0')
ENDIF

ALLOCATE(ILOCB(IFPSPB))

ISL=0
IGG=0
ISPG=0
IGPG=0
ISPL=0
DO J=1,NFPOSDYN
  IJ=NFPTRDYN(J)
  IORDER=ABS(TFP_DYNDS(IJ)%IORDR)
  IF (IORDER > 0) WRITE(NULOUT,*) TFP_DYNDS(IJ)%CLNAME
  DO JL=1,QFPTYPE%ILEV(IJ)
    SELECT CASE (QFPTYPE%ISF(IJ))
    CASE (1:)
      IF (IORDER > 0) THEN
        ISPG=ISPG+1
        IF (ISPG > NFPSPBG) CALL ABOR1('ESPFP : INTERNAL ERROR ISPG')
        IVSETSC(ISPG)=QFPTYPE%ISET(JL,IJ)
        IORDSP(ISPG)=IORDER
      ENDIF
      IF (QFPTYPE%ISET(JL,IJ)==MYSFSET) THEN
        ISL=ISL+1
        IF (IORDER > 0) THEN
          ISPL=ISPL+1
          IF (ISPL > IFPSPB) CALL ABOR1('ESPFP : INTERNAL ERROR ISPL')
          ILOCB(ISPL)=ISL
        ENDIF 
      ENDIF
    CASE DEFAULT
      IF (IORDER > 0) IGPG=IGPG+1
      IGG=IGG+1
      IF (IGG > NDYNFPL) CALL ABOR1('ESPFP : INTERNAL ERROR IGG') 
      IORDGP(IGG)=IORDER
    END SELECT
  ENDDO 
ENDDO
IF (ISL /= IFPSPB) CALL ABOR1('ESPFP : INTERNAL ERROR ISL/IFPSPB')
IF (IGG /= NDYNFPL) CALL ABOR1('ESPFP : INTERNAL ERROR IGG/NDYNFPL')

!*       2. Read Map Factor 
!           ---------------
  
IF (ISPG > 0 .OR. IGPG > 0) THEN
  ALLOCATE(ZFPGM(NFPROMA,NFPBLOCS))
  IF (NRFPOS > 0 .AND. MFPGMO > 0) THEN
    DO JBLOC=1,NFPBLOCS
      IST =NFPSTART(JBLOC)
      IEND=NFPEND(JBLOC)
      CALL SC2RDGFP(NFPROMA,NRFPOS,RFPBUF,NSTARFPB(JBLOC),IST,IEND,ZRFP)
      DO JFP=IST,IEND
        ZFPGM(JFP,JBLOC)=ZRFP(JFP,MFPGMO)
      ENDDO
    ENDDO 
  ELSE
    CALL ABOR1('ESPFP : MISSING MAP FACTOR')
  ENDIF  
ENDIF  

!*       3. Spectral fields
!           ---------------

IF (ISPG > 0) THEN

  IF (NFPDOM > 1) THEN
    CALL ABOR1('ESPFP : NOT READY FOR MULTI-SPECTRAL MAPPING')
  ELSE
    IRESOL=NFPRESOL(1)
  ENDIF
  CALL ETRANS_INQ(KRESOL=IRESOL,LDLAM=LLETRANS,KSPEC2=ISPEC2)
  IF (.NOT.LLETRANS) THEN
    CALL ABOR1('ESPFP: NOT THE RIGHT SPECTRAL RESOLUTION (LDLAM=F) !')
  ELSEIF (ISPEC2 /= SIZE(SPBFP,DIM=2)) THEN
    CALL ABOR1('ESPFP: NOT THE RIGHT SPECTRAL RESOLUTION (KSPEC2) !')
  ENDIF

  ALLOCATE(ZSPEC(ISPL,ISPEC2))
  DO J=1,ISPL
    ISL=ILOCB(J)
    DO JSE=1,ISPEC2
      ZSPEC(J,JSE)=SPBFP(ISL,JSE)
    ENDDO
  ENDDO 
  ALLOCATE(ZREEL(NFPROMA,ISPG,NFPBLOCS))
  CALL EINV_TRANS(KRESOL=IRESOL,PSPSCALAR=ZSPEC,PGP=ZREEL,KPROMA=NFPROMA, &
   & KVSETSC=IVSETSC(1:ISPG))  
  DO JBLOC=1,NFPBLOCS
    IST=NFPSTART(JBLOC)
    IEND=NFPEND(JBLOC)
    DO J=1,ISPG
      DO JI=IST,IEND
        ZREEL(JI,J,JBLOC)=ZREEL(JI,J,JBLOC)*ZFPGM(JI,JBLOC)**IORDSP(J)
      ENDDO
    ENDDO
  ENDDO
  CALL EDIR_TRANS(KRESOL=IRESOL,PSPSCALAR=ZSPEC,PGP=ZREEL,KPROMA=NFPROMA, &
   & KVSETSC=IVSETSC(1:ISPG))  
  DEALLOCATE(ZREEL)
  DO J=1,ISPL
    ISL=ILOCB(J)
    DO JSE=1,ISPEC2
      SPBFP(ISL,JSE)=ZSPEC(J,JSE)
    ENDDO
  ENDDO
  DEALLOCATE(ZSPEC)

ENDIF

DEALLOCATE(ILOCB)

!*       4. Gridpoint fields
!           ----------------

IF (IGPG > 0) THEN
  IF (NFPAUXB /= NDYNFPL) THEN
    CALL ABOR1('ESPFP : INTERNAL ERROR NFPAUXB /= NDYNFPL')
  ENDIF
  ALLOCATE(ZGP(NFPROMA,NDYNFPL))
  DO JBLOC=1,NFPBLOCS
    IST=NFPSTART(JBLOC)
    IEND=NFPEND(JBLOC)  
    CALL SC2RDGFP(NFPROMA,NFPAUXB,HFPBUF,NSTAHFPB(JBLOC),IST,IEND,ZGP)
    DO J=1,NDYNFPL
      IF (IORDGP(J) > 0) THEN
        DO JI=IST,IEND
          ZGP(JI,J)=ZGP(JI,J)*ZFPGM(JI,JBLOC)**IORDGP(J)
        ENDDO
      ENDIF
    ENDDO
    CALL SC2WRGFP(NFPROMA,NFPAUXB,HFPBUF,NSTAHFPB(JBLOC),IST,IEND,ZGP)
  ENDDO
  DEALLOCATE(ZGP)
ENDIF

IF (ALLOCATED(ZFPGM)) DEALLOCATE(ZFPGM)

WRITE(NULOUT,FMT='(''... DONE '')')

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPFP',1,ZHOOK_HANDLE)
END SUBROUTINE ESPFP
