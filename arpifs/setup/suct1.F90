SUBROUTINE SUCT1

!**** *SUCT1*  - Initialize module yomct1

!     Purpose.
!     --------
!           Initialize module yomct1
!
!**   Interface.
!     ----------
!        *CALL* *SUCT1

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

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      R. El Khatib *Meteo-France*
!      Original : 02-Apr-2015 from SU1YOM.

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMLUN   , ONLY : NULOUT, NULNAM
USE YOMARPHY , ONLY : YRARPHY
USE YOMCT0   , ONLY : LARPEGEF, LECMWF
USE YOMCT1   , ONLY : N1POS, N1HIS, N1GDI, N1SDI, N1DHP, N1ISP, N1RES, N1XFU, &
 & N1DHFG, N1DHFZ, N1DHFD, N1CFU, LRFILAF, N1SFXHIS, LWRSPEC
USE YOMLDDH  , ONLY : YRLDDH

!     ------------------------------------------------------------------

IMPLICIT NONE

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namct1.nam.h"

#include "posnam.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUCT1',0,ZHOOK_HANDLE)
ASSOCIATE(LHDEFD=>YRLDDH%LHDEFD, LHDEFG=>YRLDDH%LHDEFG, LHDEFZ=>YRLDDH%LHDEFZ, &
 & LHDPR=>YRLDDH%LHDPR, LSDDH=>YRLDDH%LSDDH)
!     ------------------------------------------------------------------

!*       2.    Initialize YOMCT1.
!              ------------------

!        2.1 Set implicit default values

N1POS=1
N1HIS=1
N1SDI=1
N1ISP=0
N1RES=1
N1SFXHIS=0
LWRSPEC=.TRUE.
LRFILAF=.TRUE.
N1GDI=1
N1DHP=0
N1DHFG=0
N1DHFZ=0
N1DHFD=0
N1CFU=1
N1XFU=1

!        2.2 Modify default values according to LECMWF

IF (LECMWF) THEN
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

LRFILAF=LRFILAF.AND.LARPEGEF

!*       2.4.2    CONTROLE SORTIES SURFEX

IF ( .NOT.YRARPHY%LMSE) N1SFXHIS=0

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
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUCT1',1,ZHOOK_HANDLE)
END SUBROUTINE SUCT1
