SUBROUTINE ELSRW(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,LDIFI,LDREADCOU)

!**** *ELSRW* - Control of time events for large scale fields

!     Purpose :   For some time steps: Swap ,
!     -------     read   in GT3BUF the large scale field

!** Interface :
!   ----------
!              *CALL* *ELSRW

!              Explicit arguments :   LDIFI: true if called from dfi session
!              -------------------

!              Implicit arguments :  None
!              -------------------

!     Method.
!     ------

!     Externals.
!     ---------
!            ERLBC : Read  and write into buffer for time NETLS1+NEFRCL 

!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN

!     Author.
!     ------
!      V. Ducrocq     *CNRM/GMAP*   METEO-FRANCE
!      Original : 92-04-24

!     Modifications.
!     -------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      B. Bochenek (Oct 2013): EWB1, EWB2 removed, LLSWAP -> LLREADCOU
!      P.Marguinaud(Oct 2014): Read coupling files from IO server
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      P. Marguinaud: June 2018 read LBC file on restart
!----------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT2   , ONLY : NSTAR2CPL
USE YOMCT3   , ONLY : NSTEP
USE YOMINI   , ONLY : LDFI
USE YOMDFI   , ONLY : NEDFI    ,NSTDFI
USE YEMLBC_INIT,ONLY : LCCPL

!----------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)       :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)      :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)       :: YDMTRAJ
TYPE(MODEL)    ,INTENT(INOUT)       :: YDMODEL
LOGICAL           ,INTENT(IN)    :: LDIFI
LOGICAL, OPTIONAL ,INTENT(OUT)   :: LDREADCOU
!----------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IFILE

LOGICAL :: LLREADCOU
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "erlbc.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ELSRW',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDRIP=>YDMODEL%YRML_GCONF%YRRIP, &
 & YDML_LBC=>YDMODEL%YRML_LBC)

ASSOCIATE( &
 & NSTOP=>YDRIP%NSTOP)
!----------------------------------------------------------------------
!*    1. Fist time step
!      ----------------

IF (NSTEP == NSTAR2CPL) THEN
  YDML_LBC%NETLS1=NSTEP
ENDIF

!-----------------------------------------------------------------
!*    2. Read LBC time step
!      ---------------------

IF (LDFI.AND.NEDFI == 6) THEN
  LLREADCOU = (LDIFI.AND.(NSTEP == (YDML_LBC%NETLS1+YDML_LBC%NEFRCL)).AND.(NSTEP /= NSTOP))&
   & .OR.((.NOT.LDIFI).AND.(NSTEP+NSTDFI == (YDML_LBC%NETLS1+YDML_LBC%NEFRCL)).AND.(&
   & NSTEP /= NSTOP))
ELSE
  LLREADCOU=((NSTEP == (YDML_LBC%NETLS1+YDML_LBC%NEFRCL)).AND.(NSTEP /= NSTOP))
ENDIF
IF (LLREADCOU) THEN
  YDML_LBC%NETLS1=YDML_LBC%NETLS1+YDML_LBC%NEFRCL
  IF (LCCPL) THEN
    IFILE = ((YDML_LBC%NETLS1+YDML_LBC%NEFRCL)-NSTAR2CPL)/YDML_LBC%NEFRCL + 2
  ELSE
    IFILE = ((YDML_LBC%NETLS1+YDML_LBC%NEFRCL)-NSTAR2CPL)/YDML_LBC%NEFRCL + 1
  ENDIF
  CALL ERLBC(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,IFILE)
ENDIF

IF (PRESENT (LDREADCOU)) LDREADCOU = LLREADCOU


!----------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ELSRW',1,ZHOOK_HANDLE)
END SUBROUTINE ELSRW

