SUBROUTINE PPRESET(KTIME,LDNOPPFIL,CDYFILE)


#include "tsmbkind.h"

USE YOMFPC   , ONLY : LFPCNT
USE YOMDIM   , ONLY : NFPGT1   ,NFPAUXB  ,NFPGT0B ,NDGSAL   ,&
            &NDGENL  ,NDGSAG   ,NDGENG
USE YOMAUXB  , ONLY : GAUXBUF
USE YOMCT0   , ONLY : NPRTRNS ,LALLOPR
USE YOMGEM   , ONLY : NGPTOT
USE YOMFP4   , ONLY : NAUXFPB
USE YOMLUN   , ONLY : NULOUT
USE YOMIOS   , ONLY : NPCKFGX  ,NEXPBGX
USE GRIDPOINT_BUFFERS

#ifdef DOC

!**** *PPRESET*  - Reset post-processing setup

!     PURPOSE.
!     --------
!        To reset the post-processing dimensions and arrays

!**   INTERFACE.
!     ----------
!       *CALL* *PPRESET*

!        EXPLICIT ARGUMENTS
!        --------------------
!        KTIME  : time in model

!        IMPLICIT ARGUMENTS
!        --------------------
!        See modules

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
!        RYAD EL KHATIB *METEO-FRANCE* & DAVID DENT *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 99-10-14 
!        Modified 00-01-10 : D.Dent : remove CALL SUDIM
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

INTEGER_M     :: KTIME
LOGICAL       :: LDNOPPFIL 
CHARACTER*(*) :: CDYFILE

!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IFLD, IFLDGAUX, IGL1, IGL2, ILEN, ILEV,&
             &IST, ISUMMEN, JD, JDOM, JFLD, JGL, JJPCT, &
             &JLEV, JSD   , IFLDFPOS, IFLDS0, IFLDS1, IAUX0, IAUX1


!*       1. RESET CONTROL VARIABLES
!           -----------------------

IF (LFPCNT) THEN
  CALL DEALFPOS
  CALL PPREQ(KTIME,LDNOPPFIL,CDYFILE)
  CALL SUFPC(CDYFILE)
!  CALL SUDIM
  CALL SUFPD
  CALL SUALFPOS
  CALL SUBFPOS
ENDIF

!*       2. RESET GP BUFFERS DIMENSIONS
!           ---------------------------

IF ( NFPAUXB > 0) THEN
  IF(ALLOCATED_GRIDPOINT_BUFFER(GAUXBUF)) THEN
    CALL DEALLOCATE_GRIDPOINT_BUFFER(GAUXBUF)
  ENDIF
ENDIF


RETURN
9991 FORMAT(1X,'ARRAY ',A10,' DEALLOCATED ')
END SUBROUTINE PPRESET
