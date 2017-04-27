SUBROUTINE SUFPRFPBUF_CLIM(YDFPUSERGEO)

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
!      R. El Khatib 08-Dec-2015 Interoperability GRIB2 vs FA
!      R. El Khatib 04-Aug-2016 use incfpf
!      R. El Khatib 16-Aug-2016 use output format for output climatology
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMFPG   , ONLY : NFPRGPG
USE YOMFPSC2 , ONLY : NFPEND
USE YOMRFPDS , ONLY : MFPVSO   ,NFPVSO, NFPMONTHLY
USE YOMRFPB  , ONLY : RFPBUF
USE YOMCT0   , ONLY : LARPEGEF
USE YOMMP0   , ONLY : MYPROC   ,NSTRIN, NPROC
USE YOMFPGIND, ONLY : NFPRGPIND,NFPRGPNUM
USE YOMFPIOS , ONLY : NFPXFLD
USE TYPE_FPUSERGEO, ONLY : TFPUSERGEO

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE (TFPUSERGEO) ,INTENT(IN)    :: YDFPUSERGEO(:)

INTEGER(KIND=JPIM) :: ISTRIN, IFILE, IST
INTEGER(KIND=JPIM) :: ICHUNKS, IFLDSCH, JCH, IBFA, IEFA, IBFABUF
INTEGER(KIND=JPIM) :: INFG, INFL, INFD(NPROC), IFLDOFF(NPROC)

REAL(KIND=JPRB), ALLOCATABLE :: ZFIELDG(:,:)

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!     ------------------------------------------------------------------

#include "sumpioh.intfb.h"
#include "incfpf.intfb.h"
#include "rdclimo.intfb.h"
#include "rdecclimo.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPRFPBUF_CLIM',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. READ OUTPUT CLIMATOLOGY
!           -----------------------

IF (NFPXFLD <= 0) THEN
  IFLDSCH=NFPVSO
ELSE
  IFLDSCH=NFPXFLD
ENDIF
ICHUNKS=(NFPVSO-1)/IFLDSCH+1

! IFILE=1 : constant values => do not try to test the date
! IFILE=2 : monthly values => test the date
IFILE=NFPMONTHLY+1

DO JCH=1,ICHUNKS
  IBFA=(JCH-1)*IFLDSCH+1
  IEFA=MIN(JCH*IFLDSCH,NFPVSO)
  INFG=IEFA-IBFA+1
  ISTRIN=MAX(1,MIN(NSTRIN,NPROC))
  CALL SUMPIOH(KPROC=NPROC,KPRIO=ISTRIN,KFLG=INFG,KFLD=INFD,KFLDOFF=IFLDOFF)
  INFL=INFD(MYPROC)
  ALLOCATE(ZFIELDG(NFPRGPG,INFL))
  IF (INFL > 0) THEN
    IST=IFLDOFF(MYPROC)+IBFA
    IF (LARPEGEF) THEN
      CALL RDCLIMO(YDFPUSERGEO,ZFIELDG,NFPRGPG,INFL,MFPVSO(IST:IST-1+INFL),IFILE)
    ELSE
      CALL RDECCLIMO(YDFPUSERGEO,ZFIELDG,NFPRGPG,INFL,MFPVSO(IST:IST-1+INFL))
    ENDIF
  ENDIF
! Shift field addresses by 1 because RFPBUF is sized 0:KFIELDS
  IBFABUF=IBFA+1
  CALL INCFPF(INFG,INFD,IFLDOFF,IBFABUF,SIZE(RFPBUF,DIM=1),SIZE(RFPBUF,DIM=2),SIZE(RFPBUF,DIM=3),&
   & NFPEND,NFPRGPG,NFPRGPNUM,NFPRGPIND,ZFIELDG,RFPBUF)
  DEALLOCATE(ZFIELDG)
ENDDO

! ---------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUFPRFPBUF_CLIM',1,ZHOOK_HANDLE)
END SUBROUTINE SUFPRFPBUF_CLIM
