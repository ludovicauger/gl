SUBROUTINE LCNORGGTL(YDGEOMETRY,KSTART,KPROF,PGELAM,PGELAT,PGM,&
 & PUT0,PVT0,PTT0,PQT0,PSPT0,&
 & PUPP,PVPP,PTPP,PQPP,PSPPP)  

!**** *LCNORGGTL* - field localization

!     PURPOSE.
!     --------
!      To multiply the input field by a weight function in gridpoint space.

!**   INTERFACE.
!     ----------
!        *CALL* *LCNORGGTL(..)

!        EXPLICIT ARGUMENTS :
!        --------------------
!        KSTART    : first point of computations               (input)
!        KPROF     : last  point of computations               (input)
!        PGELAM    : longitude on the real earth               (input)
!        PGELAT    : latitude on the real earthh               (input)
!        PUT0      : zonal wind time t                         (input)
!        PVT0      : meridional wind time t                    (input)
!        PTT0      : temperature time t                        (input)
!        PQT0      : humidity time t                           (input)
!        PSPT0     : surface pressure variable time t          (input)

!        PUPP      : zonal wind postprocessed                  (output)
!        PVPP      : meridional wind postprocessed             (output)
!        PTPP      : temperature postprocessed                 (output)
!        PQPP      : humidity postprocessed                    (output)
!        PSPPP     : surface pressure variable postprocessed   (output)

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!     The mask is defined :
!     - vertically: by the min (NLEVMIN) and max (NMAXLEV) level number
!       (the top of the atm has lev=1, the surface level lev=NFLEVG);
!     - horizontally: it is defined by the NW (point 1) and the SE
!       (point 3) corners.
!     So we have: - by the south (ALAT3) and the north (ALAT1) latitude
!                 - by the west (ALON1) and the east (ALON3) longitude
!     (Greenwich has lon=0.0, and the long goes from 0.0 to 2.*RPI
!     - by variable type : LSELU,LSELV,LSELT,LSELQ,LSELSP for U,V,T,q,Ps
!        Be aware that only gridpoints within the mask will be selected, so
!     don't try to use it for small areas.

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------
!        ECMWF Research Department Technical Memos nos.196 and 197

!     AUTHOR.
!     -------
!      Roberto Buizza                     *ECMWF*
!      ORIGINAL : 93-02-03

!     MODIFICATIONS.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLCZ   , ONLY : NLEVMIN, NLEVMAX, ALAT1, ALON1, ALAT3, ALON3,&
 & LSELU, LSELV, LSELT, LSELQ, LSELSP, LFORCEWR, LRAIN, RLRAIN   
USE YOMCST   , ONLY : RPI
USE YOMSENS  , ONLY : NJROPT
IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTART 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAM(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGELAT(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGM(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PQT0(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT0(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PUPP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PVPP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTPP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQPP(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PSPPP(YDGEOMETRY%YRDIM%NPROMA) 
REAL(KIND=JPRB) :: ZMASK(YDGEOMETRY%YRDIM%NPROMA)

INTEGER(KIND=JPIM) :: JL, JLEV, JROF
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

!*    1. Define the gg mask.
!     ----------------------

IF (LHOOK) CALL DR_HOOK('LCNORGGTL',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG)
DO JROF=KSTART,KPROF
  IF(ALON1 < ALON3) THEN
    IF ( PGELAT(JROF) >= ALAT3.AND.PGELAT(JROF) <= ALAT1.AND.&
       & (PGELAM(JROF) >= ALON1.AND.PGELAM(JROF) <= ALON3) ) THEN  
      ZMASK(JROF)=1.0_JPRB
    ELSE
      ZMASK(JROF)=0.0_JPRB
    ENDIF
  ELSE
    IF ( PGELAT(JROF) >= ALAT3.AND.PGELAT(JROF) <= ALAT1.AND.&
       & ((PGELAM(JROF) >= ALON1.AND.PGELAM(JROF) <= 2.0_JPRB*RPI).OR.&
       & (PGELAM(JROF) >= 0.0_JPRB  .AND.PGELAM(JROF) <= ALON3)) ) THEN  
      ZMASK(JROF)=1.0_JPRB
    ELSE
      ZMASK(JROF)=0.0_JPRB
    ENDIF
  ENDIF
ENDDO

!    get TL forcing in grid space, no mask

IF(LFORCEWR) THEN
  DO JL=KSTART,KPROF
    ZMASK(JL)=1.0_JPRB
  ENDDO
ENDIF

IF(NJROPT == 2) THEN
  DO JROF=KSTART,KPROF
    ZMASK(JROF)=ZMASK(JROF)/PGM(JROF)**2
  ENDDO
ENDIF

!*    2. Multiply the input field selectively by the mask.
!     ----------------------------------------------------

!      line to select surface pressure
DO  JROF=KSTART,KPROF
  IF(LSELSP) THEN 
    PSPPP(JROF)=ZMASK(JROF)*PSPT0(JROF)
  ELSE
    PSPPP(JROF)=0.0_JPRB
  ENDIF
  IF(LRAIN) THEN
    RLRAIN(JROF)=ZMASK(JROF)*RLRAIN(JROF)
    IF(LSELSP) PSPPP(JROF)=RLRAIN(JROF)
  ENDIF
ENDDO

!* initialize output vector

DO JLEV=1,NFLEVG
  DO JL=1,NPROMA
    PUPP(JL,JLEV)=0.0_JPRB
    PVPP(JL,JLEV)=0.0_JPRB
    PTPP(JL,JLEV)=0.0_JPRB
    PQPP(JL,JLEV)=0.0_JPRB
  ENDDO
ENDDO

DO JLEV=MAX(NLEVMIN,1),MIN(NLEVMAX,NFLEVG)
  DO JL=KSTART,KPROF
!        lines to select other parameters
    IF(LSELU) PUPP(JL,JLEV)=ZMASK(JL)*PUT0(JL,JLEV)
    IF(LSELV) PVPP(JL,JLEV)=ZMASK(JL)*PVT0(JL,JLEV)
    IF(LSELT) PTPP(JL,JLEV)=ZMASK(JL)*PTT0(JL,JLEV)
    IF(LSELQ) PQPP(JL,JLEV)=ZMASK(JL)*PQT0(JL,JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('LCNORGGTL',1,ZHOOK_HANDLE)
END SUBROUTINE LCNORGGTL
