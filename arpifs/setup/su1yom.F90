SUBROUTINE SU1YOM(YDFIELDS,YDMTRAJ)

!**** *SU1YOM*  - Initialize level 1 commons and some higher

!     Purpose.
!     --------
!           Initialize level 1 commons
!            and some higher level commons.
!**   Interface.
!     ----------
!        *CALL* *SU1YOM

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :   Common YOMCT1
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        SUSPEC   -
!        SUVAZX   - INITIALSE CONTROL VARIABLE
!        SUCNTVVA - INITIALSE CONTROL VARIABLE
!        SUCOS    - INITIALISE COST FUNCTION (SIMULATED OBS.)
!        ABORT

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-15

!     Modifications.
!     --------------
!      P.Smolikova 02-09-30 -  Interface to SUSPEC for d4 in NH
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      M.Hamrud      01-Dec-2005 Generalized IO scheme
!      K.Yessad  : June 2006   Possibility to read purely gp ARPEGE files
!      R. El Khatib  26-Nov-2008  Cleaning
!      A. Alias : 07-Aug-2009 N1SFXHIS added
!      K. Yessad (Jan 2010): remove useless variables.
!        R. El Khatib  09-Aug-2011 LWRSPEC
!      M. Fisher 15-Feb-2013 Introduce CVA_STRUCT
!      K. Yessad (July 2014): Move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULNAM
USE YOMARPHY , ONLY : YRARPHY
USE YOMMP0   , ONLY : NPRINTLEV
USE YOMCT0   , ONLY : LECMWF, NCONF, LSIMOB, LARPEGEF_RDGP_INIT, NFRSFXHIS
USE YOMCT1   , ONLY : N1POS, N1HIS, N1GDI, N1SDI, N1DHP, N1ISP, N1RES, N1XFU, &
 & N1DHFG, N1DHFZ, N1DHFD, N1CFU, LRFILAF, N1SFXHIS, LWRSPEC
USE YOMSP    , ONLY : SPA3
USE YOMLDDH  , ONLY : YRLDDH
USE YOMVRTLX , ONLY : L801TL
USE YOM_YGFL , ONLY : YGFL
USE YOMCVA   , ONLY : CVA_STRUCT
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(FIELDS), INTENT(INOUT)  :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)   :: YDMTRAJ
INTEGER(KIND=JPIM) :: ICONF

LOGICAL :: LLINOR, LLSPOR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namct1.nam.h"

!     ------------------------------------------------------------------

#include "posnam.intfb.h"
#include "sucos.intfb.h"
#include "sugridf.intfb.h"
#include "sugridu.intfb.h"
#include "suinif.intfb.h"
#include "suspec.intfb.h"
#include "suvazx.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SU1YOM',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF)
ASSOCIATE(NUMGPFLDS=>YGFL%NUMGPFLDS, &
 & LHDEFD=>YRLDDH%LHDEFD, LHDEFG=>YRLDDH%LHDEFG, LHDEFZ=>YRLDDH%LHDEFZ, &
 & LHDPR=>YRLDDH%LHDPR, LSDDH=>YRLDDH%LSDDH, LMSE=>YRARPHY%LMSE)

!     ------------------------------------------------------------------

!*       1.    Initialize control variable (first step of the descent)
!              -------------------------------------------------------

ICONF=NCONF/100
IF (ANY(SPREAD(ICONF,1,5) == (/1,4,5,6,8/))) THEN

  IF (.NOT.LSIMOB) THEN  ! REAL observations

    IF (NCONF/=131) THEN
      ! ky: for the time being LDRDGRIDSP is let to F in this call to SUINIF
      !     (not called in conf 1 or 131).
      CALL SUINIF(YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF,0,SPA3)
      IF (NPRINTLEV >=2) THEN
        WRITE(NULOUT,*) ' SU1YOM: SUINIF(0) called '
        CALL FLUSH(NULOUT)
      ENDIF
      ALLOCATE(CVA_STRUCT)
      CALL SUVAZX(YDFIELDS,YDMTRAJ,CVA_STRUCT)
      IF (NPRINTLEV >=2) THEN
        WRITE(NULOUT,*) ' SU1YOM: SUVAZX (case .NOT.LSIMOB) called '
        CALL FLUSH(NULOUT)
      ENDIF
    ELSE
      WRITE(NULOUT,*)'MODEL FIELDS ARE INITIALIZED BY SU1YOM'
      CALL SUINIF(YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,YDFIELDS%YRSURF,1,SPA3,LDRDGRIDSP=LARPEGEF_RDGP_INIT)
      IF (NPRINTLEV >=2) THEN
        WRITE(NULOUT,*) ' SU1YOM: SUINIF(1) called '
        CALL FLUSH(NULOUT)
      ENDIF
      ALLOCATE(CVA_STRUCT)
      CALL SUVAZX(YDFIELDS,YDMTRAJ,CVA_STRUCT)
    ENDIF

  ELSE
    ALLOCATE(CVA_STRUCT)
    CALL SUVAZX(YDFIELDS,YDMTRAJ,CVA_STRUCT)
    IF (NPRINTLEV >=2) THEN
      WRITE(NULOUT,*) ' SU1YOM: SUVAZX (case LSIMOB) called '
      CALL FLUSH(NULOUT)
    ENDIF

    LLINOR=.TRUE.
    IF (.NOT.L801TL) THEN
      CALL SUSPEC(YDFIELDS%YRGFL,YDMTRAJ%YRGFL5,SPA3,KFILE=0, &
       & LDRDGRIDSP=LARPEGEF_RDGP_INIT,LDINOR=LLINOR,LDSPOR=LLSPOR)
      IF (NPRINTLEV >=2) THEN
        WRITE(NULOUT,*) ' SU1YOM: SUSPEC called '
        CALL FLUSH(NULOUT)
      ENDIF
    ENDIF

    IF(.NOT.LLSPOR) THEN
      CALL SUGRIDF(YDFIELDS%YRSURF,0,SPA3%OROG,LLSPOR)
    ENDIF
    IF( NUMGPFLDS>0 ) THEN
      CALL SUGRIDU(YDFIELDS%YRGFL,0)
    ENDIF
  ENDIF
ENDIF
!     ------------------------------------------------------------------

!*       2.    Initialize YOMCT1.
!              ------------------

!        2.1 Set implicit default values

N1POS=1
N1HIS=1
N1GDI=1
N1SDI=1
N1DHP=0
N1DHFG=0
N1DHFZ=0
N1DHFD=0
N1CFU=1
N1XFU=1
N1ISP=0
N1RES=1
N1SFXHIS=0
LRFILAF=.TRUE.
LWRSPEC=.TRUE.

!        2.2 Modify default values according to LECMWF

IF (LECMWF) THEN
  LRFILAF=.FALSE.
  N1ISP=0
ELSE
  N1ISP=1
ENDIF

!*       2.3   READ NAMELIST.

CALL POSNAM(NULNAM,'NAMCT1')
READ(NULNAM,NAMCT1)

!*       2.4.1    CONTROLE SORTIES DDH

IF ( LSDDH ) THEN
  IF ( LHDPR ) N1DHP = 1
  IF (LHDEFG) N1DHFG=1
  IF (LHDEFZ) N1DHFZ=1
  IF (LHDEFD) N1DHFD=1
ELSE
  N1DHP = 0
  N1DHFG=0
  N1DHFZ=0
  N1DHFD=0
ENDIF

!*       2.4.2    CONTROLE SORTIES SURFEX

IF ( .NOT.LMSE.AND.N1SFXHIS==1_JPIM ) THEN
   WRITE(NULOUT,*) ' INCONSISTENCY BETWEEN LMSE/N1SFXHIS/NFRSFXHIS :&
    & LMSE=',LMSE,' N1SFXHIS=',N1SFXHIS,' NFRSFXHIS=',NFRSFXHIS
   CALL ABOR1('CALLED IN SU1YOM')
ENDIF

!*       2.5   PRINT VALUES

WRITE(UNIT=NULOUT,FMT='('' N1POS = '',I1,'' N1HIS = '',I1,&
 & '' N1GDI = '',I1,'' N1SDI = '',I1,'' N1DHP = '',I1,&
 & '' N1DHFG= '',I1,'' N1DHFZ= '',I1,'' N1DHFD= '',I1,&
 & '' N1CFU = '',I1,'' N1XFU = '',I1,'' N1ISP = '',I1,&
 & '' N1RES = '',I1,'' N1SFXHIS = '',I1)') &
 & N1POS,N1HIS,N1GDI,N1SDI,N1DHP,N1DHFG,N1DHFZ,N1DHFD,N1CFU,N1XFU,&
 & N1ISP,N1RES,N1SFXHIS  
WRITE(UNIT=NULOUT,FMT='('' LRFILAF = '',L2,'' LWRSPEC = '',L2)') &
 & LRFILAF, LWRSPEC

!     ------------------------------------------------------------------

!*       3.    Initialize cost-function.
!              -------------------------

IF(NCONF/100 == 1.OR.NCONF/100 == 7.OR.NCONF/100 == 8)THEN
  CALL SUCOS
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SU1YOM',1,ZHOOK_HANDLE)
END SUBROUTINE SU1YOM
