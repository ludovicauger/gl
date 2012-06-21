      SUBROUTINE SUZDI


      USE YOMLUN   , ONLY : NULOUT   ,NULNAM
      USE YOMCT0   , ONLY : NCONF    ,LMESSP
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMZDI   , ONLY : NFRZFI   ,NFRZFIR  ,NFRZFIP  ,NFRZDY   ,
     &            NFRZDYR  ,NFRZDYP  ,NFRZGI   ,NFRZGIR  ,NFRZGIP  ,
     &            NFRZFFR  ,NFRZFFP  ,LZDIPL   ,LZDIFI   ,LZDIDY   ,
     &            LZDIGI   ,LZDIFF

#ifdef DOC

!**** *SUZDI * - Initialize control common for zonal mean diagnostics

!     Purpose.
!     --------
!                 Initialize YOMZDI
!**   Interface.
!     ----------
!        *CALL* *SUZDI

!     Explicit arguments :   None.
!     --------------------


!     Implicit arguments :
!     --------------------
!        Common  YOMZDI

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-10-26
!        Modified by R. EL Khatib : 93-04-02 Set-up defaults controled by LECMWF
!        Modified by K. YESSAD (DEC 1993): Add map factor and stability
!                        criteria in ZDI.
!        Modified by K. YESSAD (AUG 1998): No zonal diagnostics for DM.
!     ------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL (L)
#include "namzdi.h"

!     ------------------------------------------------------------------

!*       1.    SET DEFAULT VALUES.
!              -------------------


!        1.1 Set implicit default values


      LZDIPL=.FALSE.

      LZDIFI=.FALSE.
      NFRZFI=1
      NFRZFIR=1
      NFRZFIP=1

      LZDIDY=.FALSE.
      NFRZDY=1
      NFRZDYR=1
      NFRZDYP=100000

      LZDIGI=.FALSE.
      NFRZGI=1
      NFRZGIR=1
      NFRZGIP=1

      LZDIFF=.FALSE.
      NFRZFFR=1
      NFRZFFP=1

!        1.2 Modify default values according to LECMWF


      IF (LECMWF) THEN
      ELSE
      ENDIF

!     ------------------------------------------------------------------

!*       2.    READ NAMELIST.
!              --------------

      CALL POSNAM(NULNAM,'NAMZDI')
      READ(NULNAM,NAMZDI)
!     ------------------------------------------------------------------

!*       3.    PRINT YOMZDI.
!              -------------


      IF (NCONF.EQ.911.OR.NCONF.EQ.912) THEN
        WRITE (UNIT=NULOUT,FMT='('' NO ZONAL DIAGNOSTICS FOR '',
     &   '' DILATATION OR ROTATION MATRIX INITIALIZATION. '')')
        LZDIPL=.FALSE.
        LZDIFI=.FALSE.
        NFRZFI=100000
        LZDIDY=.FALSE.
        NFRZDY=100000
        LZDIGI=.FALSE.
        NFRZGI=100000
        LZDIFF=.FALSE.
        NFRZFFR=100000
        NFRZFFP=100000
      ENDIF

      IF (LMESSP) THEN
        WRITE (NULOUT,*) ' NO ZONAL DIAGNOSTICS FOR DM. '
        LZDIPL=.FALSE.
        LZDIFI=.FALSE.
        NFRZFI=100000
        LZDIDY=.FALSE.
        NFRZDY=100000
        LZDIGI=.FALSE.
        NFRZGI=100000
        LZDIFF=.FALSE.
        NFRZFFR=100000
        NFRZFFP=100000
      ENDIF

      WRITE(UNIT=NULOUT,FMT='('' LZDIPL = '',L4)')LZDIPL

      WRITE(UNIT=NULOUT,FMT='('' LZDIFI = '',L4,
     & '' NFRZFI = '',I6,'' NFRZFIR = '',I6,
     & '' NFRZFIP = '',I6)')
     & LZDIFI,NFRZFI,NFRZFIR,NFRZFIP

      WRITE(UNIT=NULOUT,FMT='('' LZDIDY = '',L4,
     & '' NFRZDY = '',I6,'' NFRZDYR = '',I6,
     & '' NFRZDYP = '',I6)')
     & LZDIDY,NFRZDY,NFRZDYR,NFRZDYP

      WRITE(UNIT=NULOUT,FMT='('' LZDIGI = '',L4,
     & '' NFRZGI = '',I6,'' NFRZGIR = '',I6,
     & '' NFRZGIP = '',I6)')
     & LZDIGI,NFRZGI,NFRZGIR,NFRZGIP

      WRITE(UNIT=NULOUT,FMT='('' LZDIFF = '',L4,
     & 16X              ,'' NFRZFFR = '',I6,
     & '' NFRZFFP = '',I6)')
     & LZDIFF       ,NFRZFFR,NFRZFFP
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUZDI
