SUBROUTINE WRPLFP(YDGEOMETRY,YDRIP,YDFPFIELDS,CDPREF)

!**** *WRPLFP*  - WRITES OUT THE PRESSURE LEVEL POST-PROCESSED FIELDS
!                  IN GRIB

!     PURPOSE.
!     --------
!        CODE IN GRIB FORMAT AND WRITE OUT THE PRESSURE LEVEL POST-PROCESSED FIELDS.

!**   INTERFACE.
!     ----------
!        *CALL* *WRPLFP(...)

!        EXPLICIT ARGUMENTS :     
!        --------------------

!        IMPLICIT ARGUMENTS :      THE SPECTRAL ARRAY.
!        --------------------      the post-processed array(s)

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
!      NILS WEDI  *ECMWF*
!      ORIGINAL : 97-02-20 (From WRPLPPG)

!     MODIFICATIONS.
!     --------------
!      R. El Khatib : 01-04-10 Enable post-processing of filtered spectra
!      R. El Khatib : 01-08-07 Pruning options
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      D.Dent     :02-05-15 remove references to extra field 099
!      D. Salmond   : 05-22-02 Fix to stop Orography overwriting of Geopotential
!      R. El Khatib : 03-04-17 Fullpos improvments
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib: 29-Feb-2012 simplified interface to norms computation
!      R. El Khatib: 19-Jul-2012 LFIT* => NFIT*
!      R. El Khatib: 10-Aug-2012 prepare for Fullpos-2
!      R. El Khatib 20-Aug-2012 GAUXBUF removed and replaced by HFPBUF
!      R. El Khatib 13-Dec-2012 Fullpos buffers reshaping
!      R. El Khatib 04-Aug-2014 Pruning of the conf. 927/928
!     ------------------------------------------------------------------

USE YOMRIP       , ONLY : TRIP
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMMP0   , ONLY : LSPLITOUT,MYSETV   
USE YOMCT0   , ONLY : NFPOS
USE YOMFPC   , ONLY : NFITP, NFITV, NFITT, CFPFMT
USE TYPE_FPFIELDS, ONLY : TFPFIELDS
USE YOMFPG   , ONLY : NFPRGPL
USE YOMFP4L  , ONLY : NFPSPBL  ,NFPSPBG 
USE YOMFPTRANS,ONLY : NFPRESOL
USE IOSPECE_MOD,  ONLY : IOSPECE_PL_SELECTF,  IOSPECE_PL_SELECTD,  IOSPECE_PL_COUNT
USE IOGRIDUE_MOD, ONLY : IOGRIDUE_PL_SELECTF, IOGRIDUE_PL_SELECTD, IOGRIDUE_PL_COUNT
USE IOFLDDESC_MOD, ONLY : IOFLDDESC
USE YOMIO_SERV, ONLY : IO_SERV_C001

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(GEOMETRY)  ,INTENT(IN)    :: YDGEOMETRY
TYPE(TRIP)      ,INTENT(INOUT) :: YDRIP
TYPE (TFPFIELDS),INTENT(IN)    :: YDFPFIELDS
CHARACTER(LEN=1),INTENT (IN)   :: CDPREF

!     ------------------------------------------------------------------

CHARACTER (LEN = 1) ::  CLMODE

REAL(KIND=JPRB) ,ALLOCATABLE    :: ZPTRFLD(:,:)
REAL(KIND=JPRB) ,ALLOCATABLE    :: ZREAL(:,:)
INTEGER(KIND=JPIM),ALLOCATABLE  :: IGRIBIOSH(:,:),IGRIBIOGG(:,:)

TYPE (IOFLDDESC),   ALLOCATABLE :: YLFLDSC (:)

INTEGER(KIND=JPIM) :: IFNUM_SP, IFNUM_GRUE, IFIT, INFP3DF
INTEGER(KIND=JPIM) :: ISPEC2
LOGICAL :: LLFPDIST

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "trans_inq.h"

#include "wroutgpgb.intfb.h"
#include "wroutspgb.intfb.h"
#include "wrplfp_io_serv.intfb.h"

#include "fcttim.func.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('WRPLFP',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

SELECT CASE (CDPREF)
CASE ('p')
  IFIT = NFITP
  INFP3DF = YDFPFIELDS%NFP3DFP
CASE ('v')
  IFIT = NFITV
  INFP3DF = YDFPFIELDS%NFP3DFV
CASE ('t')
  IFIT = NFITT
  INFP3DF = YDFPFIELDS%NFP3DFT
CASE DEFAULT
  CALL ABOR1 ('IOSPECE_MOD:IOSPECE_PL_SELECTD: UNKNOWN LEVEL TYPE')
END SELECT

IF (IO_SERV_C001%NPROC_IO > 0) THEN
  CALL WRPLFP_IO_SERV(YDGEOMETRY,YDRIP,YDFPFIELDS,CDPREF)
ELSE

!*       1.    PREPARATIONS.
!              --------------

CLMODE = 'w'

LLFPDIST=(CFPFMT == 'GAUSS')
!      -----------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA ON PRESSURE LEVELS.
!              ---------------------------------------

!*       2.1   EXTRACT AND COPY SPECTRAL FIELDS
!              --------------------------------

IF (NFPSPBG > 0.AND.(IFIT>0).AND.(NFPOS==2)) THEN

  IFNUM_SP = 0
  CALL IOSPECE_PL_COUNT (IFNUM_SP,CDPREF=CDPREF)

  ALLOCATE (YLFLDSC (IFNUM_SP))
  CALL IOSPECE_PL_SELECTD (YLFLDSC,CDPREF=CDPREF)

  CALL TRANS_INQ(KRESOL=NFPRESOL(1),KSPEC2=ISPEC2)

  ALLOCATE (ZPTRFLD (ISPEC2, NFPSPBL))
  CALL IOSPECE_PL_SELECTF (ZPTRFLD, PACK (YLFLDSC, MASK=YLFLDSC%IVSET == MYSETV),CDPREF=CDPREF)

! Initialise igribiosh data structure
!   1 - grib code
!   2 - level 
!   3 - bset to send this field
!   4 - local level for sending bset

  ALLOCATE (IGRIBIOSH (4, IFNUM_SP))
  IGRIBIOSH (1,1:IFNUM_SP) = YLFLDSC%IGRIB
  IGRIBIOSH (2,1:IFNUM_SP) = YLFLDSC%ILEVG
  IGRIBIOSH (3,1:IFNUM_SP) = YLFLDSC%IVSET
  IGRIBIOSH (4,1:IFNUM_SP) = YLFLDSC%ILEVL
  DEALLOCATE (YLFLDSC)

!  Gather global fields and write out

  CALL WROUTSPGB(YDGEOMETRY%YRDIM,YDRIP,ZPTRFLD,IFNUM_SP,IGRIBIOSH,CDPREF,NFPRESOL(1))

  DEALLOCATE (ZPTRFLD)
  DEALLOCATE (IGRIBIOSH)

ENDIF

!      -----------------------------------------------------------

!*       3.0   WRITE OUT UPPER AIR GRID POINT FIELDS
!              --------------------------------------

IF( LSPLITOUT )THEN
  CLMODE = 'w'
ELSE
  CLMODE = 'a'
ENDIF

IF (INFP3DF+YDFPFIELDS%NFP2DF > 0) THEN

  IFNUM_GRUE = 0
  CALL IOGRIDUE_PL_COUNT(YDGEOMETRY%YRGEM,YDFPFIELDS,IFNUM_GRUE,CDPREF=CDPREF)

  IF(IFNUM_GRUE > 0) THEN

    ALLOCATE (YLFLDSC (IFNUM_GRUE))
    CALL IOGRIDUE_PL_SELECTD(YDGEOMETRY%YRGEM,YDFPFIELDS,YLFLDSC,CDPREF=CDPREF)
   
    ALLOCATE (ZREAL (NFPRGPL, IFNUM_GRUE))
    CALL IOGRIDUE_PL_SELECTF(YDGEOMETRY%YRGEM,YDFPFIELDS,ZREAL, YLFLDSC,CDPREF=CDPREF)
   
    ALLOCATE (IGRIBIOGG (2, IFNUM_GRUE))
    IGRIBIOGG (1,1:IFNUM_GRUE) = YLFLDSC%IGRIB
    IGRIBIOGG (2,1:IFNUM_GRUE) = YLFLDSC%ILEVG
    DEALLOCATE (YLFLDSC)

    CALL WROUTGPGB(YDGEOMETRY%YRDIM,YDRIP,ZREAL,NFPRGPL,IFNUM_GRUE,IGRIBIOGG,CDPREF,CLMODE,NFPRESOL(1),LLFPDIST)
    DEALLOCATE (IGRIBIOGG)
    DEALLOCATE (ZREAL)

  ENDIF

ENDIF
ENDIF

IF (LHOOK) CALL DR_HOOK('WRPLFP',1,ZHOOK_HANDLE)

END SUBROUTINE WRPLFP

