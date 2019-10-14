SUBROUTINE CPG2LAGAD(YDGEOMETRY,YDGMV,YDML_GCONF,YDDYN,KNUMB,KIBL,PGMV,PGMVS,PUT1,PVT1)

!**** *CPG2LAGAD* - Grid point calculations 2D lagged part .(ADJ.)

!     Purpose.
!     --------
!           Grid point calculations 2D lagged part (adjoint).

!**   Interface.
!     ----------
!        *CALL* *CPG2LAGAD(...)*

!        Explicit arguments :
!        --------------------

!        ASSOCIATED WITH INPUT or INPUT-OUTPUT IN CPG2LAG:
!         KNUMB     : number of elements of arrays for which computations (I)
!                     are performed (used in message passing version).
!         KIBL      : index into YRGSGEOM instance in YDGEOMETRY
!         PGMV      : "t-dt" and "t" upper air GMV variables.             (IO)
!         PGMVS     : "t-dt" and "t" surface GMV variables.               (IO)

!        ASSOCIATED WITH OUTPUT IN CPG2LAG:
!         PUT1      : t+dt U-wind.                                        (IO)
!         PVT1      : t+dt V-wind.                                        (IO)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ARPEGE documentation vol 2 ch 1 and vol 3 ch 6

!     Author.
!     -------
!      J.N. Thepaut  *ECMWF*
!      Original : 92-04-01

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Dec 2008): remove useless dummy arguments.
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TGSGEOM
!      T. Wilhelmsson (Sept 2013) Geometry and setup refactoring.
!     ------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE YOMDYN                 , ONLY : TDYN
USE GEOMETRY_MOD           , ONLY : GEOMETRY
USE YOMGMV                 , ONLY : TGMV
USE PARKIND1               , ONLY : JPIM, JPRB
USE YOMHOOK                , ONLY : LHOOK, DR_HOOK
USE YOMCT0                 , ONLY : LTWOTL
USE YOMCT2                 , ONLY : NSTOP2
USE YOMCT3                 , ONLY : NSTEP

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TGMV)        ,INTENT(INOUT) :: YDGMV
TYPE(TDYN)        ,INTENT(INOUT) :: YDDYN
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
INTEGER(KIND=JPIM),INTENT(IN)    :: KNUMB 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIBL 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMV(YDGEOMETRY%YRDIM%NPROMA,1,YDGMV%NDIMGMV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PGMVS(YDGEOMETRY%YRDIM%NPROMA,YDGMV%NDIMGMVS) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PUT1(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PVT1(YDGEOMETRY%YRDIM%NPROMA) 
!------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IST, IEND, JROF
LOGICAL ::  LLLSTEP
REAL(KIND=JPRB) :: ZDUMARR(1,1,1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------

#include "gptf1ad.intfb.h"

!------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPG2LAGAD',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, &
 & YDGSGEOM=>YDGEOMETRY%YRGSGEOM(KIBL))
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NDIMGMV=>YDGMV%NDIMGMV, NDIMGMVS=>YDGMV%NDIMGMVS, YT0=>YDGMV%YT0, &
 & YT9=>YDGMV%YT9)
!------------------------------------------------------------------

!*       1.    PRELIMINARY COMPUTATIONS.
!              -------------------------

IST =1
IEND=KNUMB
IF(NSTEP < NSTOP2-1) THEN
  LLLSTEP=.FALSE.
ELSE
  LLLSTEP=.TRUE.
ENDIF

!     ------------------------------------------------------------------

!*       2.   LAGGED PART OF GRIDPOINT COMPUTATIONS
!             -------------------------------------

! divide by map factor
DO JROF=IST,IEND
  PUT1(JROF)=PUT1(JROF)/YDGSGEOM%GM(JROF)
  PVT1(JROF)=PVT1(JROF)/YDGSGEOM%GM(JROF)
ENDDO

IF(LTWOTL) THEN
  IF(LLLSTEP) THEN
    PGMV(:,:,YT0%NDIM+1:) = 0.0_JPRB
    PGMVS(:,YT0%NDIMS+1:) = 0.0_JPRB
  ENDIF
  DO JROF=IST,IEND
    PGMV(JROF,1,YT0%MU)=PGMV(JROF,1,YT0%MU)+PGMV(JROF,1,YT9%MU)
    PGMV(JROF,1,YT9%MU)=0.0_JPRB
    PGMV(JROF,1,YT0%MV)=PGMV(JROF,1,YT0%MV)+PGMV(JROF,1,YT9%MV)
    PGMV(JROF,1,YT9%MV)=0.0_JPRB
  ENDDO
ELSE
  CALL GPTF1AD(YDGEOMETRY,YDGMV,YDML_GCONF,YDDYN,IST,IEND,LLLSTEP,PGMV,PGMVS,ZDUMARR)
ENDIF

!------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CPG2LAGAD',1,ZHOOK_HANDLE)
END SUBROUTINE CPG2LAGAD

