SUBROUTINE SUFPRFPBUF_CLIM(YDGEM)

!**** *SUFPRFPBUF_CLIM*  - INITIALIZE BUFFER RFPBUF, WHICH CONTAINS THE THE OUTPUT
!                   CLIMATOLOGY AND GEOMETRY

!     PURPOSE.
!     --------
!       READ OUTPUT CLIMATOLOGY, COPY GEOMETRY THEN FILL BUFFER
!       DM-environment is the one of arrival geometry.

!**   INTERFACE.
!     ----------
!       *CALL* *SUFPRFPBUF_CLIM*

!        EXPLICIT ARGUMENTS
!        --------------------
!          None

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-01-29 Remove SM aspects.
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      K. Yessad    : 31-01-2007 Cleanings + use DISGRIDFP.
!      R. El Khatib 31-Aug-2012 new E-zone management
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      R. El Khatib 01-Aug-2013 Optimization
!      R. El Khatib 06-07-2015 Move allocation of rfpbuf to _geom
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMGEM   , ONLY : TGEM
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPC   , ONLY : NFPCLI
USE YOMFPG   , ONLY : NFPRGPG  ,NFPRGPL  ,&
 & NFPRGPLX
USE YOMFPSC2 , ONLY : NFPBLOCS ,NFPROMA  ,NFPSTART ,NFPEND   ,NFPSORT
USE YOMRFPDS , ONLY : MFPVSO   ,NFPVSO
USE YOMRFPB  , ONLY : RFPBUF
USE YOMCT0   , ONLY : LARPEGEF
USE YOMMP0   , ONLY : MYPROC   ,NSTRIN, NPROC
USE YOMTAG   , ONLY : MTAGDISTGP
USE YOMFPGIND, ONLY : NFPRGPIND,NFPRGPNUM
USE YOMFPIOS , ONLY : NFPXFLD

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TGEM) , INTENT(INOUT) :: YDGEM
INTEGER(KIND=JPIM) :: IEND, JBLOC, IST, JFLD, JFP, ISTRIN
INTEGER(KIND=JPIM) :: ICHUNKS, IFLDSCH, JCH, IBFA, IEFA
INTEGER(KIND=JPIM) :: INFG, INFL, INFD(NPROC), IFLDOFF(NPROC)

INTEGER(KIND=JPIM), ALLOCATABLE :: IFPVSO(:)
REAL(KIND=JPRB), ALLOCATABLE :: ZFIELDG(:,:), ZFIELD(:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

#include "sumpioh.intfb.h"
#include "disgridfp.intfb.h"
#include "rdclimo.intfb.h"
#include "rdecclimo.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPRFPBUF_CLIM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. READ OUTPUT CLIMATOLOGY
!           -----------------------

IF (NFPVSO > 0) THEN
  ALLOCATE(ZFIELD(NFPRGPL,NFPVSO))
  IF (NFPXFLD <= 0) THEN
    IFLDSCH=NFPVSO
  ELSE
    IFLDSCH=NFPXFLD
  ENDIF
  ICHUNKS=(NFPVSO-1)/IFLDSCH+1
ELSE
  ICHUNKS=0
  IFLDSCH=0
ENDIF

DO JCH=1,ICHUNKS
  IBFA=(JCH-1)*IFLDSCH+1
  IEFA=MIN(JCH*IFLDSCH,NFPVSO)
  INFG=IEFA-IBFA+1
  ISTRIN=MAX(1,MIN(NSTRIN,NPROC))
  CALL SUMPIOH(KPROC=NPROC,KPRIO=ISTRIN,KFLG=INFG,KFLD=INFD,KFLDOFF=IFLDOFF)
  INFL=INFD(MYPROC)
  ALLOCATE(ZFIELDG(NFPRGPG,INFL))
  IF (INFL > 0) THEN
    ALLOCATE(IFPVSO(INFL))
    DO JFLD=1,INFL
      IFPVSO(JFLD)=MFPVSO(IBFA-1+IFLDOFF(MYPROC)+JFLD)
    ENDDO
    IF (.NOT.LARPEGEF) THEN
      CALL RDECCLIMO(ZFIELDG,NFPRGPG,INFL,IFPVSO,NFPCLI)
    ELSE
      CALL RDCLIMO(YDGEM,ZFIELDG,NFPRGPG,INFL,IFPVSO,NFPCLI)
    ENDIF
    DEALLOCATE(IFPVSO)
  ENDIF
  CALL DISGRIDFP(MTAGDISTGP,INFG,NFPRGPG,NFPRGPL,NFPRGPLX,INFL,NFPRGPIND,&
   & NFPRGPNUM,INFD,IFLDOFF,ZFIELDG,ZFIELD(1:NFPRGPL,IBFA:IEFA))
  DEALLOCATE(ZFIELDG)
ENDDO


!*       2. FILL BUFFER
!           -----------

IF (NFPVSO > 0) THEN
  DO JBLOC=1,NFPBLOCS
    IST =NFPSTART(JBLOC)
    IEND=NFPEND(JBLOC)
    DO JFLD=1,NFPVSO
      DO JFP=IST,IEND
        RFPBUF(JFP,JFLD,JBLOC)=ZFIELD(NFPSORT(JFP,JBLOC),JFLD)
      ENDDO
      DO JFP=IEND+1,NFPROMA
        RFPBUF(JFP,JFLD,JBLOC)=0.0_JPRB
      ENDDO
    ENDDO
  ENDDO
  DEALLOCATE(ZFIELD)
ENDIF

! ---------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPRFPBUF_CLIM',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPRFPBUF_CLIM
