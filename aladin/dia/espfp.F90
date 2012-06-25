SUBROUTINE ESPFP

!**** *ESPFP*  - PRE-TREATMENT FOR FULL-POS OUTPUTS IN CASE
!                OF MODEL PLANE GEOMETRY

!     PURPOSE.
!     --------
!        To transform reduced fields into non-reduced fields.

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
!        C. FISCHER *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-01-14
!        Modified : June 1998 by P. Le Moigne: call to sc2rdg and sc2wrg
!                   00-11-02 R. Randriamampianina remove NIO... and LIO...
!                             phasing sc2rdg ->sc2rdgfp ; sc2wrg -> sc2wrgfp
!    R. El Khatib : 00-08-18 derived type
!    M. Szczech   : 01-03-15 phasing - moving ESPFPDM into ESPFP (lmessp cleaning)
!    R. El Khatib : 01-05-04 SPDFP replaced by SPBFP
!    R. El Khatib : 03-04-17 Fullpos improvments, B-level distribution
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        O.Spaniel     Oct-2004 cleaning AL29
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN    ,ONLY : NULOUT
USE YOMDIM    ,ONLY : NSPEC2   ,NPROMA   ,NGPBLKS
USE YOMAFN    ,ONLY : TFP_DYNDS
USE YOMVPOS   ,ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN ,MYSFSET
USE YOMFPDIM  ,ONLY : NFPAUXB  ,NFPSPB   ,NFPDYNB
USE YOMFPSP   ,ONLY : SPBFP
USE YOMAUXB   ,ONLY : GAUXBUF
USE YOMGEM    ,ONLY : NGPTOT
USE YOMGC     ,ONLY : GM

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB), ALLOCATABLE :: ZSPEC(:,:), ZREEL(:,:,:), ZGP(:,:)

INTEGER(KIND=JPIM) :: JI, JKGLO, JSE, JL, J
INTEGER(KIND=JPIM) :: IST, IEND, IJ, IORDER, ISL, IGG, IBL

INTEGER(KIND=JPIM) :: IGPG ! (Global) number of gridpoint fields to transform
INTEGER(KIND=JPIM) :: ISPG ! Global number of spectral fields to transform
INTEGER(KIND=JPIM) :: ISPL ! Local number of spectral fields to transform

INTEGER(KIND=JPIM) :: IVSETSC(NFPDYNB), IORDSP(NFPDYNB), ILOCB(NFPSPB), IORDGP(NFPAUXB)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

INTERFACE
#include "edir_trans.h"
#include "einv_trans.h"
END INTERFACE

#include "abor1.intfb.h"
#include "sc2rdg.intfb.h"
#include "sc2wrg.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPFP',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

!*       1. Count fields to transform
!           -------------------------

WRITE(NULOUT,FMT='('' ALADIN OUTPUT MAPPING ...'')')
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
        IF (ISPG > NFPDYNB-NFPAUXB) CALL ABOR1('ESPFP : INTERNAL ERROR ISPG')
        IVSETSC(ISPG)=QFPTYPE%ISET(JL,IJ)
        IORDSP(ISPG)=IORDER
      ENDIF
      IF (QFPTYPE%ISET(JL,IJ)==MYSFSET) THEN
        ISL=ISL+1
        IF (IORDER > 0) THEN
          ISPL=ISPL+1
          IF (ISPL > NFPSPB) CALL ABOR1('ESPFP : INTERNAL ERROR ISPL')
          ILOCB(ISPL)=ISL
        ENDIF 
      ENDIF
    CASE DEFAULT
      IF (IORDER > 0) IGPG=IGPG+1
      IGG=IGG+1
      IF (IGG > NFPAUXB) CALL ABOR1('ESPFP : INTERNAL ERROR IGG') 
      IORDGP(IGG)=IORDER
    END SELECT
  ENDDO 
ENDDO
IF (ISL /= NFPSPB) CALL ABOR1('ESPFP : INTERNAL ERROR ISL/NFPSPB')
IF (IGG /= NFPAUXB) CALL ABOR1('ESPFP : INTERNAL ERROR IGG/NFPAUXB')

!*       2. Spectral fields
!           ---------------

IF (ISPG > 0) THEN
  ALLOCATE(ZSPEC(ISPL,NSPEC2))
  DO J=1,ISPL
    ISL=ILOCB(J)
    DO JSE=1,NSPEC2
      ZSPEC(J,JSE)=SPBFP(ISL,JSE)
    ENDDO
  ENDDO 
  ALLOCATE(ZREEL(NPROMA,ISPG,NGPBLKS))
  CALL EINV_TRANS(PSPSCALAR=ZSPEC,PGP=ZREEL,KPROMA=NPROMA, &
   & KVSETSC=IVSETSC(1:ISPG))  
  DO JKGLO=1,NGPTOT,NPROMA
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    IBL=(JKGLO-1)/NPROMA+1
    DO J=1,ISPG
      DO JI=IST,IEND
        ZREEL(JI,J,IBL)=ZREEL(JI,J,IBL)*GM(JKGLO+JI-1)**IORDSP(J)
      ENDDO
    ENDDO
  ENDDO
  CALL EDIR_TRANS(PSPSCALAR=ZSPEC,PGP=ZREEL,KPROMA=NPROMA, &
   & KVSETSC=IVSETSC(1:ISPG))  
  DEALLOCATE(ZREEL)
  DO J=1,ISPL
    ISL=ILOCB(J)
    DO JSE=1,NSPEC2
      SPBFP(ISL,JSE)=ZSPEC(J,JSE)
    ENDDO
  ENDDO
  DEALLOCATE(ZSPEC)
ENDIF

!*       3. Gridpoint fields
!           ----------------

IF (IGPG > 0) THEN
  ALLOCATE(ZGP(NPROMA,NFPAUXB))
  DO JKGLO=1,NGPTOT,NPROMA
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
    CALL SC2RDG(GAUXBUF,JKGLO,IST,IEND,ZGP)
    DO J=1,NFPAUXB
      IF (IORDGP(J) > 0) THEN
        DO JI=IST,IEND
          ZGP(JI,J)=ZGP(JI,J)*GM(JKGLO+JI-1)**IORDGP(J)
        ENDDO
      ENDIF
    ENDDO
    CALL SC2WRG(GAUXBUF,JKGLO,IST,IEND,ZGP)
  ENDDO
  DEALLOCATE(ZGP)
ENDIF

WRITE(NULOUT,FMT='(''... DONE '')')

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPFP',1,ZHOOK_HANDLE)
END SUBROUTINE ESPFP
