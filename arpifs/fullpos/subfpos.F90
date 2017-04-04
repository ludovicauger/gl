SUBROUTINE SUBFPOS(YDGEOMETRY,YDMODEL)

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
!           YDGEOMETRY : model geometry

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

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM    ,JPRB
USE YOMHOOK   ,ONLY : LHOOK   ,DR_HOOK

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NFPOS
USE YOMFPFIELDS, ONLY : YFPFIELDS
USE YOMFPUSERGEO, ONLY : YFPUSERGEO
USE YOMFPC   , ONLY : CFPFMT, NFPDOM, CFPDOM
USE YOMFPG   , ONLY : RFPGM, RFPNORX, RFPNORY, RFPLA, RFPLO
                        
IMPLICIT NONE           
                        
TYPE(GEOMETRY)    ,INTENT(IN) :: YDGEOMETRY
TYPE(MODEL)       ,INTENT(INOUT):: YDMODEL

CHARACTER (LEN = 35) ::  CLINE=' '
INTEGER(KIND=JPIM) :: IFPWIDE, IRFPOS, IFPVSO, J
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "sufpfields.intfb.h"
#include "sufpmodelgeo.intfb.h"
#include "sufpusergeo.intfb.h"
#include "suafn.intfb.h"
#include "sufpd.intfb.h"
#include "sufpg.intfb.h"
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
#include "sufpmapf.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUBFPOS',0,ZHOOK_HANDLE)

CALL GSTATS(2001,0)

!     ------------------------------------------------------------------

!*    Initialize Fullpos field names and descriptors
WRITE(NULOUT,*) '--- Set up Fullpos fields list',CLINE
CALL SUFPFIELDS(YFPFIELDS)

!*    Initialize Fullpos field names and descriptors
WRITE(NULOUT,*) '--- Set up Fullpos fields descriptors ',CLINE
CALL SUAFN(YDMODEL%YRML_PHY_SLIN%YRPHNC,YDMODEL%YRML_GCONF%YGFL,YDMODEL%YRML_PHY_MF%YRPHY,YDGEOMETRY%YRDIMV%NFLEVG, &
 & YFPFIELDS%NSFXPRE_CNT)

!*    Initialize full post processing (horizontal domains)
WRITE(NULOUT,*) '------ Set up F-post processing domains ',CLINE
CALL SUFPD(YDGEOMETRY%YRDIM,YDGEOMETRY%YREGEO)
!*    Full Post-processing (horizontal part) after model geometry and before spectral transforms
WRITE(NULOUT,*) '- Set up F-post processing, Horizontal geometry -',CLINE
! for now, at least, after sufpfields because of the vertical geometry not well understood !
CALL SUFPG(YDGEOMETRY,YFPFIELDS%NFP3S,YFPFIELDS%NRFP3S)


!*    Initialize Fullpos horizontal output geometry
WRITE(NULOUT,*) '--- Set up Fullpos output horizontal geometries ',CLINE
ALLOCATE(YFPUSERGEO(NFPDOM))
DO J=1,SIZE(YFPUSERGEO)
  WRITE(UNIT=NULOUT,FMT='('' CFPDOM('',I2,'') = '',A9)') J,CFPDOM(J)
  IF (CFPFMT == 'MODEL') THEN
    CALL SUFPMODELGEO(YDGEOMETRY,YFPUSERGEO(J))
  ELSE
    CALL SUFPUSERGEO(J,YFPUSERGEO(J))
  ENDIF
  WRITE(UNIT=NULOUT,FMT='('' '')')
ENDDO

!*       3. SETUP OUTPUT SPECTRAL TRANSFORMS
!           --------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup output spectral transforms == ',CLINE
  CALL SUFPTRANS(YFPUSERGEO,YDGEOMETRY%YRDIM%NRESOL)


!*       4. INITIALIZE DISTRIBUTION AND SLICING
!           -----------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup horizontal distribution == ',CLINE
  CALL SUFPDISTRIB(YFPUSERGEO,YDGEOMETRY,IFPWIDE)


!*       5. SETUP HORIZONTAL WEIGHTS (STD)
!           ------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup interpolation weights == ',CLINE
  CALL SUFPWFPDS(YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_PHY_MF%YRPHY,YFPFIELDS)

!*       6. SETUP HORIZONTAL HALOS
!           ----------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup halo for horizontal interpolations == ',CLINE
  CALL SUFPWIDE(YDGEOMETRY,YDMODEL%YRML_DYN%YRSLREP,IFPWIDE)

!*       7. INITIALIZE SPECTRAL FILTERS
!           ---------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup spectral filters == ',CLINE
  CALL SUFPF(YFPUSERGEO,YFPFIELDS,YDGEOMETRY%YRGEM%RSTRET,YDGEOMETRY%YRDIM%NRESOL)

!*       8. INITIALIZE OUTPUT FILES HANDLING
!           --------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup output files handling == ',CLINE
  CALL SUFPOPH(YFPUSERGEO)

!*       9. INITIALIZE MODULES YOMRFPDS, YOMWFDS, YOMFPTR2
!           ----------------------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup auxilary data == ',CLINE
  CALL SUFPRFPDS(YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_PHY_MF%YRPHY,YFPFIELDS,IRFPOS,IFPVSO)
  CALL SUFPTR2(YDMODEL%YRML_PHY_EC%YREPHY,YDMODEL%YRML_PHY_MF%YRPHY,YFPFIELDS)

!*      10 . INITIALIZE MODULE YOMFPIOS
!           ---------------------------

  WRITE(NULOUT,*) ' == Full-Pos : setup I/O handling == ',CLINE
  CALL SUFPIOS

!*      11 . MAP FACTOR 
!           -----------

IF (NFPOS==2) THEN
  ! Spectral outputs need smoothed map factor
  IF (SIGN(1._JPRB,YFPUSERGEO(1)%FPRPK) > 0._JPRB) THEN
    ! Plane geometry
    WRITE(NULOUT,*) ' == Full-Pos : setup map factor for LAM == ',CLINE
    CALL SUFPMAPF
  ENDIF
ENDIF

!*      12 . INITIALIZE MODULE BUFFER CONTROL ARRAYS
!           ----------------------------------------

  WRITE(NULOUT,*) ' == Full-Pos : fill auxilary data arrays == ',CLINE
  IF (IRFPOS > 0) THEN
!   _geom contains the allocation of the buffer. Should better make 2 buffer,
!   one for each
    CALL SUFPRFPBUF_GEOM
    IF (IFPVSO > 0) THEN
      CALL SUFPRFPBUF_CLIM(YFPUSERGEO)
    ENDIF
  ENDIF
  CALL SUFPWFPBUF(YDGEOMETRY)

IF (ALLOCATED(RFPGM)) DEALLOCATE(RFPGM)
IF (ALLOCATED(RFPNORX)) DEALLOCATE(RFPNORX)
IF (ALLOCATED(RFPNORY)) DEALLOCATE(RFPNORY)
IF (ALLOCATED(RFPLA)) DEALLOCATE(RFPLA)
IF (ALLOCATED(RFPLO)) DEALLOCATE(RFPLO)

!     ------------------------------------------------------------------

CALL GSTATS(2001,1)

IF (LHOOK) CALL DR_HOOK('SUBFPOS',1,ZHOOK_HANDLE)

END SUBROUTINE SUBFPOS
