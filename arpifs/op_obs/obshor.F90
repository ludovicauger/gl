SUBROUTINE OBSHOR(YDSL,LDMVO5,KPROMB,YDGOM,YDECVAR)

!     *OBSHOR* - Horizontal interpolation of the model variables
!                from grid points to observation points.

!     Purpose.
!     -------
!        To prepare use of interpolation routines.

!     Interface.
!     ---------
!        CALL OBSHOR(...)

!     Explicit arguments.
!     ------------------
!            YDSL     : SL_STRUCT definition
!            LDMVO5   : LOAD GOMU5 ETC. ARRAYS IN YOMMVO WITH TRAJECTORY VALUES
!            KPROMB   : Length of work.
!            YDGOM    :
!            YDECVAR  :

!     Externals.
!     ---------

!**   AUTHOR
!     -------
!     90-05-19 Original by D. Vasiljevic

!     Modifications.
!     -------------
!     02-06-19 S.Saarinen  : CALL GETDB to get ABNOB, MAPOMM & OBSTYPE
!     08-07-04 H.Hersbach  : Add ocean current and wave Charnock
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     30-Jun-2008 J. Masek : Removed argument KIBUFP1.
!     K. Yessad (Jan 2010): revised code (first draft)
!     09-12-04 H. Hersbach : 10-m neutral wind
!     10-11-18 J. Hague    : Pass unpacking of ZBF arrays to mpobseq_pack
!     G.Mozdzynski (Jan 2011): OOPS cleaning, use of derived type SL_STRUCT
!     J.Hague      21-Mar-2011 YDGOM Derived type added
!     A.Geer       17-Jun-2011 Cleaned mpobseq interface
!     A. Mary      23-Jul-2012 Moved u,v conversion in geographical axes to HOP,PREINTUV
!     J.Hague      12-Aug-2011 YOBB1 part of YDGOM
!     A.Geer       13-Jan-2012 Interpolation controlled per-obstype
!     A.Geer       23-Mar-2012 GOMs simplified
!    -------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LELAM    ,LCANARI
USE YOMCST   , ONLY : RPI
USE YOMDIM   , ONLY : NFLEVG
USE YOMDIMO  , ONLY : NACTIM
USE YOMGEM   , ONLY : NSTTYP
USE YOMOBS   , ONLY : LSLREJ
USE YOMECTAB , ONLY : TECVAR
USE YOMTAG   , ONLY : MTAGGOMMP
USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSYRCD   ,NSHSCD   ,&
 & NABSCD   ,NSHRED   ,NATSHS   ,NDRIBU   ,NTEMP    ,&
 & NLDTCD   ,NROCOB   ,NSHTCD   ,NROCSH   ,NPILOT   ,&
 & NLDPCD   ,NWPPCD   ,NSHPCD   ,NRADOH
USE GOM_MOD , ONLY : TYPE_GOM, GOM_MAKE_POST_INTERP, GOM_FINISH_POST_INTERP, &
 & GOM_MESSAGE_PASSING, GOM_ACCESS, GID
USE EINT_MOD , ONLY : SL_STRUCT

!    -------------------------------------------------------------------

IMPLICIT NONE

TYPE(SL_STRUCT),   INTENT(INOUT) :: YDSL
LOGICAL           ,INTENT(IN)    :: LDMVO5 
INTEGER(KIND=JPIM),INTENT(IN)    :: KPROMB 
TYPE(TYPE_GOM)    ,INTENT(INOUT) :: YDGOM
TYPE(TECVAR)      ,INTENT(INOUT) :: YDECVAR

!    -------------------------------------------------------------------

REAL(KIND=JPRB) :: ZOBSST(KPROMB)
REAL(KIND=JPRB) :: ZLON(KPROMB),ZLAT(KPROMB)

INTEGER(KIND=JPIM) :: ICDTYP(KPROMB),ILSOBS(KPROMB),ICDRET(KPROMB),JOBTYP(KPROMB)

INTEGER(KIND=JPIM) :: IOFFTS, ITS, JOBS, ITAG

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!    -------------------------------------------------------------------

#include "slint.intfb.h"

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSHOR',0,ZHOOK_HANDLE)
!    --------------------------------------------------------------------

!*       1. PRESET.
!           ------

CALL GSTATS(43,0)
ITS = YDECVAR%NTSLOTNO

!*       1.1   EXTRACT LAT., LON., OBS. TYPE AND OBS. NUMBERS
IOFFTS = YDGOM%GLOB%NSTASEND(1,ITS)
DO JOBS = 1 , KPROMB
  ZLAT(JOBS) = YDGOM%GLOB%RLATSEND(IOFFTS+JOBS)
  ZLON(JOBS) = YDGOM%GLOB%RLONSEND(IOFFTS+JOBS)
  IF ( .NOT. LELAM ) THEN
    IF (ZLON(JOBS) < 0.0_JPRB) THEN
      ZLON(JOBS) = ZLON(JOBS) + 2.0_JPRB*RPI
    ENDIF
    IF (ZLON(JOBS) >= 2.0_JPRB*RPI) THEN
      ZLON(JOBS) = ZLON(JOBS) - 2.0_JPRB*RPI
    ENDIF
  ENDIF
  ICDTYP(JOBS) = YDGOM%GLOB%NCHSEND(IOFFTS+JOBS)
  ICDRET(JOBS) = YDGOM%GLOB%NRETSEND(IOFFTS+JOBS)
  ILSOBS(JOBS) = MOD(YDGOM%GLOB%NTYPSEND(IOFFTS+JOBS),100)
  JOBTYP(JOBS) = MOD(YDGOM%GLOB%NTYPSEND(IOFFTS+JOBS),100)
ENDDO

! Setup post-interpolation buffer for GOMs
CALL GOM_MAKE_POST_INTERP(NFLEVG,ITS,YDGOM)

! Canari-specific land-sea-mask-dependent interpolation
IF (LCANARI.AND.LSLREJ) THEN
  DO JOBS = 1,KPROMB
    IF ( ICDRET(JOBS) == 1 ) THEN
      ILSOBS(JOBS) = 2
    ELSE
      IF ( ILSOBS(JOBS) == NSYNOP ) THEN
        IF ( ICDTYP(JOBS) == NSRSCD .OR. ICDTYP(JOBS) == NATSCD .OR. &
           & ICDTYP(JOBS) == NSYRCD .OR. ICDTYP(JOBS) == NRADOH     ) THEN  
          ILSOBS(JOBS) = 1
        ELSEIF ( ICDTYP(JOBS) == NSHSCD .OR. ICDTYP(JOBS) == NABSCD .OR. &
           & ICDTYP(JOBS) == NSHRED .OR. ICDTYP(JOBS) == NATSHS     ) THEN  
          ILSOBS(JOBS) = 0
        ENDIF
      ELSEIF ( ILSOBS(JOBS) == NDRIBU ) THEN
        ILSOBS(JOBS) = 0
      ELSEIF ( ILSOBS(JOBS) == NTEMP ) THEN
        IF ( ICDTYP(JOBS) == NLDTCD .OR. ICDTYP(JOBS) == NROCOB ) THEN
          ILSOBS(JOBS) = 1
        ELSEIF ( ICDTYP(JOBS) == NSHTCD .OR. ICDTYP(JOBS) == NROCSH ) THEN
          ILSOBS(JOBS) = 0
        ENDIF
      ELSEIF ( ILSOBS(JOBS) == NPILOT ) THEN
        IF ( ICDTYP(JOBS) == NLDPCD .OR. ICDTYP(JOBS) == NWPPCD ) THEN
          ILSOBS(JOBS) = 1
        ELSEIF ( ICDTYP(JOBS) == NSHPCD ) THEN
          ILSOBS(JOBS) = 0
        ENDIF
      ENDIF
    ENDIF
  ENDDO
ENDIF

!    -------------------------------------------------------------------
!*       2. S/L INTERPOLATOR.
!           ----------------

!*       2.1  Interpolation

ZOBSST(:)=0.0_JPRB
CALL SLINT(KPROMB,ITS,YDSL,YDGOM,ILSOBS,ZLAT,ZLON,JOBTYP,ZOBSST)

CALL GSTATS(43,1)

CALL GSTATS(93,0)

ITAG  = MTAGGOMMP+YDECVAR%NTSLOTNO
IF(LDMVO5) ITAG=ITAG+NACTIM
CALL GOM_MESSAGE_PASSING(YDECVAR%NTSLOTNO,ITAG,YDGOM)

CALL GSTATS(93,1)

CALL GOM_FINISH_POST_INTERP(YDGOM)

!    -------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('OBSHOR',1,ZHOOK_HANDLE)
END SUBROUTINE OBSHOR
