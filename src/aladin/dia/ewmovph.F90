SUBROUTINE EWMOVPH

!**** *EWMOVPH* -

!     Purpose.
!     --------
!     Movies of physical fields

!**   Interface.
!     ----------
!        *CALL* *EWMOVPH*

!        Explicit arguments :     none
!        --------------------

!     Method.
!     -------
!        See documentation

!     Author.
!     -------
!        Yves Bouteloup  *METEO-FRANCE*   (like WMOVIE)

!     Modifications.
!     --------------
!        Original : 93-04-01
!        Modified : 97-08-06 P. Lamboley format 4.2
!        Modified : 98-03-13 VALPARAISO
!        Modified : 98-11-26 P.Neytchev, Phasing call to *DIWRGRID*
!        Modified : 01-03-15 M.Szczech phasing->al15 (lmessp cleaning)
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R. El Khatib : 23-Apr-2010 use diwgrid_mod instead of diwgrid
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB     ,JPIS
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
USE YOMCT0   , ONLY : NPROC
USE YOMDIM   , ONLY : NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG   ,NDLON  
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TSTEP
USE YOMWM    , ONLY : FTHSOR
USE YOMGEM   , ONLY : NGPTOTG  ,NGPTOT
USE YOMMP    , ONLY : MYPROC
USE DIWRGRID_MOD, ONLY : DIWRGRID_SEND, DIWRGRID_RECV

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER :: CLCOMM *30
INTEGER(KIND=JPIM) :: ISEC
INTEGER(KIND=JPIS) :: ISHORT(NGPTOTG)
INTEGER(KIND=JPIM) :: ILEV,IBITS,ICOMPRESS
REAL(KIND=JPRB) :: ZFTHSORGA(NGPTOTG) , ZFTHSORG(NGPTOTG)
REAL(KIND=JPRB) :: ZTIME

INTEGER(KIND=JPIM) :: IOPROC, IROF, JGL, JLON, I_KGL, I_KGPTOTA

LOGICAL :: LLOPEN

REAL(KIND=JPRB) :: ZEPS, ZMAX, ZMIN, ZRA, ZRB
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "wmovieh.intfb.h"
#include "wrimoph.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWMOVPH',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

IOPROC=1

!     RECV GLOBAL FIELDS ZFTHSORG

IF (NPROC > 1) THEN
  IF (MYPROC /= IOPROC) THEN
    CALL DIWRGRID_SEND(IOPROC,1,FTHSOR,1)
  ELSE
    CALL DIWRGRID_RECV(1,FTHSOR,1,ZFTHSORG)
  ENDIF
ELSE
  ZFTHSORG(1:NGPTOT)=FTHSOR(1:NGPTOT)
ENDIF

IF (MYPROC == IOPROC) THEN
  INQUIRE (NPPPSH,OPENED=LLOPEN)
  IF (.NOT.LLOPEN) CALL WMOVIEH

!       Write out comments
  CLCOMM='RAYONNEMENT SORTANT'
  ISEC=NSTEP*TSTEP
  ZTIME=REAL(NSTEP,JPRB)*TSTEP/3600._JPRB
  WRITE (NULOUT,100) CLCOMM,ZTIME,ISEC
  100 FORMAT ('WMOVIE : WRITING ',A,'. TIME=',F6.2,' (',I8,'s).' )

  ILEV=0
  ZEPS=EPSILON(1.0_JPRB)*100._JPRB
  IBITS=16
  ICOMPRESS=0
  IROF=0
  I_KGL=NDLON
  DO JGL=NDGUNG,NDGUXG
    DO JLON=NDLUNG,NDLUXG
      IROF=IROF+1
      ZFTHSORGA(IROF)=ZFTHSORG(I_KGL*(JGL-NDGUNG)+JLON)
    ENDDO
  ENDDO
  ZMIN=ZFTHSORGA(1)
  ZMAX=ZMIN
  I_KGPTOTA=(NDLUXG-NDLUNG+1)*(NDGUXG-NDGUNG+1)
  ZMIN=MIN(ZMIN,MINVAL(ZFTHSORGA(1:I_KGPTOTA)))
  ZMAX=MAX(ZMAX,MAXVAL(ZFTHSORGA(1:I_KGPTOTA)))
  IF (ZMAX-ZMIN < ZEPS) THEN
    ZRA=1.0_JPRB
  ELSE
    ZRA=65534._JPRB/(ZMAX-ZMIN)
  ENDIF
  ZRB=-ZRA*(ZMAX+ZMIN)*0.5_JPRB
  IROF=1
  DO IROF=1,I_KGPTOTA
    ISHORT(IROF)=NINT(ZRA*ZFTHSORGA(IROF)+ZRB)
  ENDDO
  CALL WRIMOPH(NSTEP,TSTEP,ILEV,CLCOMM,IBITS,ICOMPRESS,ZRA,&
   & ZRB,ISHORT,I_KGPTOTA,NPPPSH)  
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWMOVPH',1,ZHOOK_HANDLE)
END SUBROUTINE EWMOVPH
