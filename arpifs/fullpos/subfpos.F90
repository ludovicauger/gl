SUBROUTINE SUBFPOS(YDGEOMETRY,KMDLRESOL)

!**** *SUBFPOS*  - INITIALIZE FULL-POS (2nd part)

!     PURPOSE.
!     --------
!        INITIALIZE MODULE YOMFPF WHICH DESCRIBES THE SPECTRAL FILTER TO
!            BE APPLIED
!        INITIALIZE MODULE YOMFPOP WHICH CONTAINS POST-PROCESSING
!            FILE-HANDLING PARAMETERS
!        INITIALIZE MODULES YOMRFPDS, YOMWFPDS, PTRFPB2 WHICH CONTAIN
!            RESPECTIVELY THE DESCRIPTORS OF BUFFERS/WORKFILE OF 
!            - CLIMATOLOGY & GEOMETRY
!            - WEIGHTS AND INDEXES
!            - AUXILARY FIELDS FOR HORIZONTAL POST-PROCESSING
!        INITIALIZE MODULE YOMFPIOS WHICH CONTAINS THE PARAMETERS FOR
!            IO SCHEME ON POST-PROCESSING BUFFERS

!**   INTERFACE.
!     ----------
!       *CALL* *SUBFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KMDLRESOL : model spectral resolution indicator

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
!      R. El Khatib     20-May-2005 NFPWIDE moved to YOMFPDS
!      K. Yessad: 27-02-2007 Optimisation of distributed memory in FULL-POS
!      K. Yessad Aug-2007: allow to relax the C1 constraint (NDLNPR=0) in NH
!      G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!      R. El Khatib : 01-Mar-2012 LFPOS => NFPOS
!      R. El Khatib  24-Jul-2012 move out geometry setup + modularization of distribution
!      R. El Khatib  31-Jul-2012 Setup spectral transforms
!      R. El Khatib 27-Jul-2016 dynamic computation of halo width for interpolations over C+I+E
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM    ,JPRB
USE YOMHOOK   ,ONLY : LHOOK   ,DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMRFPDS , ONLY : NRFPOS

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(INOUT) :: YDGEOMETRY !! INOUT needed for call to SUFPWIDE 
INTEGER(KIND=JPIM),INTENT(IN)    :: KMDLRESOL

CHARACTER (LEN = 35) ::  CLINE=' '
INTEGER(KIND=JPIM) :: IFPWIDE
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "sualfpos.intfb.h"
#include "sufpf.intfb.h"
#include "sufptrans.intfb.h"
#include "sufpios.intfb.h"
#include "sufpoph.intfb.h"
#include "sufpdistrib.intfb.h"
#include "sufptr2.intfb.h"
#include "sufpwide.intfb.h"
#include "sufprfpds.intfb.h"
#include "sufpwfpds.intfb.h"
#include "sufprfpbuf_clim.intfb.h"
#include "sufprfpbuf_geom.intfb.h"
#include "sufpwfpbuf.intfb.h"
#include "fpiniphy.intfb.h"
#include "sufpmapf.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUBFPOS',0,ZHOOK_HANDLE)

CALL GSTATS(2001,0)

!     ------------------------------------------------------------------

!*       1. CONTROL REQUEST VS SETUP OF THE PHYSICS IN THE MODEL
!           ----------------------------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : control of surface fields pointers == ',CLINE
  CALL FPINIPHY

!*       2. MISCELLANEOUS ALLOCATIONS
!           -------------------------

  WRITE(NULOUT,*) ' == Full-Pos : allocate time-dependent arrays == ',CLINE
  CALL SUALFPOS

!*       3. SETUP OUTPUT SPECTRAL TRANSFORMS
!           --------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup output spectral transforms == ',CLINE
  CALL SUFPTRANS(KMDLRESOL)


!*       4. INITIALIZE DISTRIBUTION AND SLICING
!           -----------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup horizontal distribution == ',CLINE
  CALL SUFPDISTRIB(YDGEOMETRY,IFPWIDE)


!*       5. SETUP HORIZONTAL WEIGHTS (STD)
!           ------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup interpolation weights == ',CLINE
  CALL SUFPWFPDS

!*       6. SETUP HORIZONTAL HALOS
!           ----------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup halo for horizontal interpolations == ',CLINE
  CALL SUFPWIDE(YDGEOMETRY,IFPWIDE)

!*       7. INITIALIZE SPECTRAL FILTERS
!           ---------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup spectral filters == ',CLINE
  CALL SUFPF(YDGEOMETRY%YRGEM,KMDLRESOL)

!*       8. INITIALIZE OUTPUT FILES HANDLING
!           --------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup output files handling == ',CLINE
  CALL SUFPOPH(YDGEOMETRY%YRGEM)

!*       9. INITIALIZE MODULES YOMRFPDS, YOMWFDS, YOMFPTR2
!           ----------------------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup auxilary data == ',CLINE
  CALL SUFPRFPDS
  CALL SUFPTR2

!*      10 . INITIALIZE MODULE YOMFPIOS
!           ---------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup I/O handling == ',CLINE
  CALL SUFPIOS

!*      11 . MAP FACTOR 
!           -----------
  WRITE(NULOUT,*) ' == Full-Pos : setup map factor for LAM == ',CLINE
  CALL SUFPMAPF

!*      12 . INITIALIZE MODULE BUFFER CONTROL ARRAYS
!           ----------------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : fill auxilary data arrays == ',CLINE
  IF (NRFPOS > 0) THEN
!   _geom contains the allocation of the buffer. Should better make 2 buffer,
!   one for each
    CALL SUFPRFPBUF_GEOM
    CALL SUFPRFPBUF_CLIM
  ENDIF
  CALL SUFPWFPBUF(YDGEOMETRY)

!     ------------------------------------------------------------------

CALL GSTATS(2001,1)

IF (LHOOK) CALL DR_HOOK('SUBFPOS',1,ZHOOK_HANDLE)

END SUBROUTINE SUBFPOS
