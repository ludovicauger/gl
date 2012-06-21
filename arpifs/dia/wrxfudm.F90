SUBROUTINE WRXFUDM(KNUMER)


#include "tsmbkind.h"

USE YOMXFU   , ONLY : NFDXFU   ,NTYPXFU  ,TYPE_XFU
USE YOMDIM   , ONLY : NPROMA
USE YOMGEM   , ONLY : NGPTOT, NGPTOT_CAP
USE YOMCT0   , ONLY : LRPLANE, LELAM
USE YOMXFUB  , ONLY : XFUBUF
USE YOMGC    , ONLY : GM

!**** * WRXFUDM  * - ROUTINE TO EXTRAXCT AND WRITE INSTANTANEOUS FLUXES

!     PURPOSE.
!     --------
!        WRITES YOMYFU ON DISK

!**   INTERFACE.
!     ----------
!        *CALL* *WRXFUDM*

!     EXPLICIT ARGUMENTS :
!     --------------------
!         KNUMER : logical unit number of the file


!     IMPLICIT ARGUMENTS :
!     --------------------
!        COMMON  YOMYFU

!     METHOD.
!     -------
!     EXTERNALS.
!     ----------

!         FAIENC    (SEE MANIPULATION DE FICHIER ARPEGE)
!         EXTGPFT

!     REFERENCE.
!     ----------
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE IFS

!     AUTHOR.
!     -------
!        O.CLARY

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 06/92
!        Modified : 18/08/93 R. El Khatib (PBL temperature extrema)
!        Modified : 07/10/94 EB and DG (surface fluxes)
!        Modififed: 95-06-02 by R. El Khatib (GRNORM)
!        Modified : 95-10-22 by M.Hamrud (interface block for EXTGPFT)
!        Modified : 97-03-13 by JPh. Piedelievre (Distributed Memory)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of the last argument (.FALSE.) in 'CALL DIWRGRID'.
!    R. El Khatib : 99-12-28 remove poles rows
!        Modified : 00-03-29 R. El Khatib Indexes of convections & PBL calculations
!        Modified : 00-03 by R. El Khatib - derived types
!        Modified : 01-11 by S. Ivatek-Sahdan - bf - problem in ALADIN extension
!                        zone, all fluxes from NGPTOT_CAP+1 to NGPTOT => 0
!        -----------------------------------------------------------

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KNUMER

REAL_B :: ZREAL(NGPTOT,NFDXFU)
REAL_B :: ZGP(NPROMA,NFDXFU)

CHARACTER(LEN=4) :: CLPREF(NFDXFU)
CHARACTER(LEN=16) :: CLSUFF(NFDXFU)
INTEGER_M :: ILEV(NFDXFU), IPAR(NFDXFU)


!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, JF, IPCT, JROF, IST, JKGLO, IOFF, JL

INTERFACE
#include "sc2rdg.h"
END INTERFACE

!     ---------------------------------------------------------------

!*       1.  PREPARATIONS

IOFF=0
DO JF=1,NTYPXFU
  DO JL=1,TYPE_XFU(JF)%ILEV
    CLPREF(IOFF+JL)=TYPE_XFU(JF)%CLPREF(JL)
    ILEV(IOFF+JL)=TYPE_XFU(JF)%INUMLEV(JL)
    CLSUFF(IOFF+JL)=TYPE_XFU(JF)%CLSUFF
    IPAR(IOFF+JL)=TYPE_XFU(JF)%IPARITY
  ENDDO
  IOFF=IOFF+TYPE_XFU(JF)%ILEV
ENDDO

!*       2.  READ THE BUFFER

IST=1
IPCT=1
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(XFUBUF,IPCT,JKGLO,IST,IEND,ZGP)
  DO JF=1,NFDXFU
    DO JROF=IST,IEND
      ZREAL(JROF+JKGLO-1,JF)=ZGP(JROF,JF)
    ENDDO
  ENDDO
ENDDO

IF (LELAM) THEN
  DO JF=1,NFDXFU
    ZREAL(NGPTOT_CAP+1:NGPTOT,JF)=_ZERO_
  ENDDO
ENDIF

!       3.  DE-REDUCE VECTOR FIELDS

IF (LRPLANE) THEN
  DO JF=1,NFDXFU
    IF (IPAR(JF) == 1) THEN
      ZREAL(1:NGPTOT,JF)=ZREAL(1:NGPTOT,JF)*GM(1:NGPTOT)
    ENDIF
  ENDDO
ENDIF

!       4.   PACK & WRITE OUT TO FILE

CALL WRGP2FA(ZREAL,CLPREF,ILEV,CLSUFF,NFDXFU,KNUMER)
!     ----------------------------------------------------------------

RETURN
END SUBROUTINE WRXFUDM
