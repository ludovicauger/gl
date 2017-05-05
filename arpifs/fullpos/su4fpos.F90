SUBROUTINE SU4FPOS(YDGEOMETRY,YDRIP,YDPHY,YDFPFIELDS,KTIME)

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
USE YOMRIP, ONLY : TRIP
USE PARKIND1  ,ONLY :  JPIM     ,JPRB
USE YOMHOOK   ,ONLY :  LHOOK    ,DR_HOOK
USE YOMFPC   , ONLY :  LFPCNT
USE TYPE_FPFIELDS, ONLY : TFPFIELDS, DEALLOC_FPFIELDS
USE YOM4FPOS , ONLY :  NOFPP    ,NOFPH    ,NOFPS    ,NOFPPV   ,&
 & NOFPTH   ,NOFPI    ,NCPFP    ,NCHFP    ,NCTFP    ,NCIFP    ,&
 & NCVFP    ,NCSFP    ,NAFPP    ,NAFPH    ,NAFPT    ,NAFPV    ,NAFPI   ,&
 & NAFPS    ,NIPFP    ,NIHFP    ,NITFP    ,NIVFP    ,NISFP    ,NIIFP   ,&
 & NPFP     ,NHFP     ,NTFP     ,NVFP     ,NSFP     ,NIFP     ,NOFP2A  ,&
 & NC2FP    ,NI2FP    ,NOFP2F   ,NTFPP    ,NTFPH    ,NTFPTH   ,NTFPI   ,&
 & NTFPPV   ,NTFPS    ,NOFPF    ,NCFFP    ,NAFPF    ,NIFFP    ,NFFP    ,&
 & NTFPF
USE YOMCT0   , ONLY :  LECMWF

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN) :: YDGEOMETRY
TYPE(TRIP)        ,INTENT(IN) :: YDRIP
TYPE(TPHY)        ,INTENT(INOUT):: YDPHY
TYPE (TFPFIELDS),  INTENT(INOUT) :: YDFPFIELDS
INTEGER(KIND=JPIM),INTENT(IN)    :: KTIME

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
!     ------------------------------------------------------------------

!*       1. INITIALIZE REQUESTS ON PHYSICS AND FLUXES
!           -----------------------------------------

IF (LFPCNT) THEN
  CALL PPREQ(KTIME,LLNOPPFIL,CLYFILE)
  IF (LECMWF) THEN
    CALL SUFPC(YDGEOMETRY,YDRIP,YDPHY,CLYFILE)
    CALL DEALLOC_FPFIELDS(YDFPFIELDS)
    CALL SUFPFIELDS(YDFPFIELDS)
    LLNOPPFIL=.TRUE. ! pp file was read as an alternative standard namelist and fullpos hasd been reconstructed
  ENDIF
ELSE
  LLNOPPFIL=.TRUE.
ENDIF

CALL SUALFPOS(YDFPFIELDS)

!*       1.2 PHYSICAL FIELDS

CALL SUFPPHY(YDPHY,YDFPFIELDS,LLNOPPFIL,CLYFILE)

!*       2. INITIALIZE REQUESTS ON DYNAMICS
!           -------------------------------

CALL SUFPDYN(YDFPFIELDS,NTFPP,NTFPH,NTFPTH,NTFPPV,NTFPS,NTFPI,NTFPF,NOFP2F,&
 & NOFPP,NOFPH,NOFPTH,NOFPPV,NOFPS,NOFPI,NOFPF,&
 & NAFPP,NAFPH,NAFPT,NAFPV,NAFPS,NAFPI,NAFPF,NOFP2A,&
 & NCPFP,NCHFP,NCTFP,NCVFP,NCSFP,NCIFP,NCFFP,NC2FP,&
 & NPFP,NHFP,NTFP,NVFP,NSFP,NIFP,NFFP,&
 & NIPFP,NIHFP,NITFP,NIVFP,NISFP,NIIFP,NIFFP,NI2FP,&
 & LLNOPPFIL,CLYFILE)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SU4FPOS',1,ZHOOK_HANDLE)
END SUBROUTINE SU4FPOS
