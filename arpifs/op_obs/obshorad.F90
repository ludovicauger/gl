   SUBROUTINE OBSHORAD(YDGEOMETRY,YDSL,KPROMB,YDGOM,KTS)

!     *OBSHORAD* - Horizontal interpolation of the model variables
!                  from grid points to observation points (adjoint part)

!     Purpose.
!     -------
!        To prepare use of interpolation routines.

!     Interface.
!     ---------
!        CALL OBSHORAD(...)

!     Explicit arguments :
!     --------------------
!            YDSL     : SL_STRUCT definition
!            KPROMB   : Length of work.
!            YDG      :
!            YDGOM    :

!     Externals.
!     ---------

!     Author
!     ------
!     90-05-19 Original by D. Vasiljevic

!     Modifications
!     -------------
!     02-06-19 S.Saarinen  : CALL GETDB to get ABNOB, MAPOMM & OBSTYPE
!     02-03-27 C. Fischer  : Modified correction of compas (adapted from P Moll)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     K. Yessad (Jan 2010): revised code (first draft)
!     09-12-04 H. Hersbach : 10-m neutral wind.
!     G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     J.Hague      21-Mar-2011 YDGOM Derived type added
!     J.Hague      12-Aug-2011 YDGOM%YOBB1_TLAD passed to MPOBSEQAD_UNPCK
!     A.Geer       09-Jan-2012 More configurable interpolation
!     J.Hague      28-May-2012 New GOMs
!     A. Mary      23-Jul-2012 Moved u,v conversion in geographical axes to HOPAD,PREINTUVAD
!     A.Geer       13-Nov-2012 GOMS more private: new access methods
!     O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!    -------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LELAM    
USE YOMCST   , ONLY : RPI
USE GOM_MOD  , ONLY : TYPE_GOM, GOM_MAKE_POST_INTERP, GOM_FINISH_POST_INTERP,&
  & GOM_MESSAGE_PASSING_AD, GOM_SENDOBS_DETAILS_AD
USE EINT_MOD , ONLY : SL_STRUCT
USE YOMTAG   , ONLY : MTAGGOMMPAD

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
TYPE(TYPE_GOM)    ,INTENT(INOUT) :: YDGOM
INTEGER(KIND=JPIM),INTENT(IN)    :: KTS

!    -------------------------------------------------------------------

REAL(KIND=JPRB) :: ZLON(KPROMB,1),ZLAT(KPROMB,1)
INTEGER(KIND=JPIM) :: JOBTYP(KPROMB)

INTEGER(KIND=JPIM) :: ITAG

INTEGER(KIND=JPIM) :: JOBS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------


#include "slintad.intfb.h"

!    --------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSHORAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
!    --------------------------------------------------------------------

!*       1. PRESET.
!           ------

CALL GSTATS_BARRIER(797)

CALL GSTATS(44,0)

CALL GSTATS(1861,0)

!*       1.1   EXTRACT LAT., LON., OBS. TYPE AND OBS. NUMBERS
CALL GOM_SENDOBS_DETAILS_AD(YDGOM,KTS,ZLAT(:,1),ZLON(:,1),JOBTYP)

DO JOBS=1,KPROMB
  IF ( .NOT. LELAM) THEN
    IF (ZLON(JOBS,1) < 0.0_JPRB) THEN
      ZLON(JOBS,1) = ZLON(JOBS,1) + 2.0_JPRB*RPI
    ENDIF
    IF (ZLON(JOBS,1) >= 2.0_JPRB*RPI) THEN
      ZLON(JOBS,1) = ZLON(JOBS,1) - 2.0_JPRB*RPI
    ENDIF
  ENDIF
ENDDO

CALL GSTATS(1861,1)

! Setup post-interpolation buffer for GOMs
CALL GOM_MAKE_POST_INTERP(NFLEVG,KTS,YDGOM,LDAD=.TRUE.)

!    -------------------------------------------------------------------
!*       3. TAKE INTERPOLATED VARIABLES FROM GOMU ETC.
!           ------------------------------------------

CALL GSTATS(44,2)
CALL GSTATS(94,0)

ITAG  = MTAGGOMMPAD+KTS
CALL GOM_MESSAGE_PASSING_AD(KTS,ITAG,YDGOM)

CALL GSTATS(94,1)
CALL GSTATS(44,3)

!    -------------------------------------------------------------------
!*       2.  S/L INTERPOLATOR
!            ----------------

!*      2.1   Interpolation

IF(KPROMB > 0) THEN
  CALL SLINTAD(YDGEOMETRY,KPROMB,KTS,YDSL,ZLAT,ZLON,YDGOM)  
ENDIF

CALL GOM_FINISH_POST_INTERP(YDGOM)

CALL GSTATS(44,1)

!    -------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('OBSHORAD',1,ZHOOK_HANDLE)
END SUBROUTINE OBSHORAD
