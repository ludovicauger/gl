SUBROUTINE SU4FPOS(YDFPCNT,YDGEOMETRY,YDPHY,YDFPFIELDS,KTIME,KFPDOM,CDFPDOM,YDFPVAB,LDLAGGED)

!**** *SU4FPOS*  - INITIALIZE FULL-POS level 4

!     PURPOSE.
!     --------
!        INITIALIZE COMMON BLOCKS YOMFP4 AND PTRFP4, WHICH CONTAIN THE REQUESTS
!           FOR POST-PROCESSING AT A GIVEN TIME STEP.

!**   INTERFACE.
!     ----------
!       *CALL* *SU4FPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KTIME  : time in model
!        KFPDOM : number of subdomains
!        CDFPDOM: names of the subdomains
!        LDLAGGED : Lagged call

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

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
!      R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!      R. El Khatib : 03-04-17 Fullpos improvemnts
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!      K. Yessad (July 2014): Move some variables.
!     ------------------------------------------------------------------

USE YOMPHY       , ONLY : TPHY
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY :  JPIM     ,JPRB
USE YOMHOOK   ,ONLY :  LHOOK    ,DR_HOOK
USE YOMLUN    ,ONLY :  NULOUT
USE YOMFPCNT , ONLY : TFPCNT
USE TYPE_FPFIELDS, ONLY : TFPFIELDS
USE YOM4FPOS , ONLY :  NOFPP    ,NOFPH    ,NOFPS    ,NOFPPV   ,&
 & NOFPTH   ,NOFPI    ,NCPFP    ,NCHFP    ,NCTFP    ,NCIFP    ,&
 & NCVFP    ,NCSFP    ,NAFPP    ,NAFPH    ,NAFPT    ,NAFPV    ,NAFPI   ,&
 & NAFPS    ,NIPFP    ,NIHFP    ,NITFP    ,NIVFP    ,NISFP    ,NIIFP   ,&
 & NPFP     ,NHFP     ,NTFP     ,NVFP     ,NSFP     ,NIFP     ,NOFP2A  ,&
 & NC2FP    ,NI2FP    ,NOFP2F   ,NTFPP    ,NTFPH    ,NTFPTH   ,NTFPI   ,&
 & NTFPPV   ,NTFPS    ,NOFPF    ,NCFFP    ,NAFPF    ,NIFFP    ,NFFP    ,&
 & NTFPF
USE YOMCT0  , ONLY :  LECMWF
USE YOMVERT  , ONLY : TVAB

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(TFPCNT)      ,INTENT(IN) :: YDFPCNT
TYPE(GEOMETRY)    ,INTENT(IN) :: YDGEOMETRY
TYPE(TPHY)        ,INTENT(IN) :: YDPHY
TYPE (TFPFIELDS),  INTENT(OUT) :: YDFPFIELDS
INTEGER(KIND=JPIM),INTENT(IN)    :: KTIME
INTEGER(KIND=JPIM),INTENT(IN)    :: KFPDOM
CHARACTER(LEN=*)  ,INTENT(IN)    :: CDFPDOM(KFPDOM)
TYPE(TVAB)        ,INTENT(IN)    :: YDFPVAB
LOGICAL           ,INTENT(IN)    :: LDLAGGED

!     ------------------------------------------------------------------

CHARACTER(LEN=120) :: CLYFILE
LOGICAL :: LLNOPPFIL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "ppreq.intfb.h"
#include "sufpc.intfb.h"
#include "sufpfields.intfb.h"
#include "sualfpos.intfb.h"
#include "sufpdyn.intfb.h"
#include "sufpphy.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SU4FPOS',0,ZHOOK_HANDLE)
ASSOCIATE(LFPCNT=>YDFPCNT%LFPCNT, LFPNAMELIST=>YDFPCNT%LFPNAMELIST)
!     ------------------------------------------------------------------

!*       1. INITIALIZE REQUESTS ON PHYSICS AND FLUXES
!           -----------------------------------------

WRITE(NULOUT,'(''--- Set up Fullpos fields list'')')
IF (LECMWF) THEN
  !*    Initialize Fullpos fields request
  IF (LFPCNT.AND..NOT.LDLAGGED) THEN
    CALL PPREQ(KTIME,LLNOPPFIL,CLYFILE)
    CALL SUFPC(YDGEOMETRY,CLYFILE,LFPNAMELIST)
  ENDIF
  CALL SUFPFIELDS(YDFPCNT,YDFPVAB,YDFPFIELDS)
  LLNOPPFIL=.TRUE. ! pp file was read as an alternative standard namelist and fullpos hasd been reconstructed
ELSE
  !*    Initialize Fullpos fields request
  CALL SUFPFIELDS(YDFPCNT,YDFPVAB,YDFPFIELDS)
  IF (LFPCNT) THEN
    CALL PPREQ(KTIME,LLNOPPFIL,CLYFILE) ! a selection file is read as a complement to the standard namelist
  ELSE
    LLNOPPFIL=.TRUE.
  ENDIF
ENDIF


CALL SUALFPOS(YDFPFIELDS,KFPDOM)

!*       1.2 PHYSICAL FIELDS

CALL SUFPPHY(YDPHY,YDFPFIELDS,KFPDOM,CDFPDOM,LLNOPPFIL,CLYFILE)

!*       2. INITIALIZE REQUESTS ON DYNAMICS
!           -------------------------------

CALL SUFPDYN(YDFPFIELDS,KFPDOM,CDFPDOM,NTFPP,NTFPH,NTFPTH,NTFPPV,NTFPS,NTFPI,NTFPF,NOFP2F,&
 & NOFPP,NOFPH,NOFPTH,NOFPPV,NOFPS,NOFPI,NOFPF,&
 & NAFPP,NAFPH,NAFPT,NAFPV,NAFPS,NAFPI,NAFPF,NOFP2A,&
 & NCPFP,NCHFP,NCTFP,NCVFP,NCSFP,NCIFP,NCFFP,NC2FP,&
 & NPFP,NHFP,NTFP,NVFP,NSFP,NIFP,NFFP,&
 & NIPFP,NIHFP,NITFP,NIVFP,NISFP,NIIFP,NIFFP,NI2FP,&
 & LLNOPPFIL,CLYFILE)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SU4FPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SU4FPOS
