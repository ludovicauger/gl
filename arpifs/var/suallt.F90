SUBROUTINE SUALLT

!**** *SUALLT * - Allocate additional space for trajectory.

!     Purpose.
!     --------
!           Allocate space for the grid-point and spectral trajectory.

!**   Interface.
!     ----------
!        *CALL* *SUALLT*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------
!        Common  YOMDIM
!        Pointer block  YOMSP
!        Pointer block  YOMSPT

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
!        Original : 88-05-19

!        Modifications:
!      Modified 91-07-03 by Philippe Courtier cleaning
!      Modified 93-04-13 by Laurent Labbe - allocate trajectory boundary array -
!      Modified 95-06-06 by L. Isaksen - allocate trajectory boundary array -
!      Modified 98-03-25 by C. Fischer and C. Soci - add test for allocations -
!      Modified 97-12-01 by E. Holm - ozone included
!      Modified 98-10-27 by G. Mozdzynski - allocate grid-point trajectory
!      Modified 99-12-06 by C. Fischer - allocate sp5velt1 pointer
!      Modified 00-02-15 by C. Temperton - allocate semi-Lag. trajectory
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : NSTART   ,NSTOP    ,LRUBC    ,LSLAG
USE YOMCT1   , ONLY : NTRAJE   ,LTRAJGP
USE YOMCT2   , ONLY : NSTAR2   ,NSTOP2
USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NFTHER   ,NFPASS   ,NFD2D    ,NFC2D    ,&
            &NFLSUR   ,NSPEC2   ,NS3D     ,NS2D     ,LSPT     ,&
            &LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,NPROMA   ,&
            &NG3D0    ,NG2D0    ,NFLEVG   ,NGPBLKS
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP5A3    ,SP5A2    ,&
            &SP5VOR   ,SP5DIV   ,SP5HV    ,SP5T     ,SP5Q     ,&
            &SP5O3    ,SP5W     ,SP5S     ,SP5SV    ,SP5D2D   ,&
            &SP5SP    ,SP5C2D   ,SP5OR    ,SP5VELT1
USE YOMNMIA  , ONLY : NITNMI
USE YOMSPT   , ONLY : SPECTRAJ
USE YOMGC5   , ONLY : OROG5    ,OROG5L   ,OROG5M
USE YOMGEM   , ONLY : NBDYSZ   ,NGPTOT
USE YOMVWRK  , ONLY : NPCKFTR  ,NPCKGPTRAJ
USE YOMMP    , ONLY : NPSP
USE YOMGT5B  , ONLY : GPTRAJ   ,GPTRAJPK
USE YOMGT0B  , ONLY : GPDEPART
USE YOMTNEWT , ONLY : LTNEWT
USE YOMTRSL  , ONLY : NLENGTSLB,TRAJSL
USE YOMVAR   , ONLY : L3DFGAT


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLKSIZE, IFLDS, IPT, IS


!     ------------------------------------------------------------------

!*       1.    ALLOCATE SPACE FOR ARRAYS.
!              --------------------------

IF (.NOT.ALLOCATED(SP5A3)) THEN
  ALLOCATE(SP5A3(NFLSUR,NSPEC2,NS3D))
ENDIF
WRITE(NULOUT,9990) 'SP5A3    ',SIZE(SP5A3    ),SHAPE(SP5A3    )
SP5VOR => SP5A3(1:NFLSUR,1:NSPEC2,1)
SP5DIV => SP5A3(1:NFLSUR,1:NSPEC2,2)
IF(NFTHER > 0) THEN
  SP5HV => SP5A3(1:NFLSUR,1:NSPEC2,3:2+NFTHER)
ENDIF
IPT = 3
IF(LSPT) THEN
  SP5T => SP5A3(1:NFLSUR,1:NSPEC2,IPT)
  IPT = IPT+1
ENDIF
IF(LSPQ) THEN
  SP5Q => SP5A3(1:NFLSUR,1:NSPEC2,IPT)
  IPT = IPT+1
ENDIF
IF(LSPO3) THEN
  SP5O3 => SP5A3(1:NFLSUR,1:NSPEC2,IPT)
  IPT = IPT+1
ENDIF
IF(LSPL) THEN
  SP5W => SP5A3(1:NFLSUR,1:NSPEC2,IPT)
  IPT = IPT+1
ENDIF
IF(LSPI) THEN
  SP5S => SP5A3(1:NFLSUR,1:NSPEC2,IPT)
  IPT = IPT+1
ENDIF
IF(NFPASS > 0) THEN
  SP5SV => SP5A3(1:NFLSUR,1:NSPEC2,2+NFTHER+1:2+NFTHER+NFPASS)
ELSE
  SP5SV => SP5A3(1:1,1:1,1:1)
ENDIF
IF (.NOT.ALLOCATED(SP5A2)) THEN
  ALLOCATE(SP5A2(NSPEC2,NS2D))
ENDIF
WRITE(NULOUT,9990) 'SP5A2    ',SIZE(SP5A2    ),SHAPE(SP5A2    )
IF(NFD2D > 0) THEN
  SP5D2D => SP5A2(1:NSPEC2,1:NFD2D)
  SP5SP  => SP5A2(1:NSPEC2,1)
  IF (LRUBC) THEN
    SP5VELT1 => SP5A2(1:NSPEC2,2)
  ELSE
    SP5VELT1 => SP5A2(1:NSPEC2,1)
  ENDIF
ENDIF
IF(NFC2D > 0) THEN
  SP5C2D  => SP5A2(1:NSPEC2,NFD2D+1:NFD2D+NFC2D)
  SP5OR   => SP5A2(1:NSPEC2,NFD2D+1)
ENDIF
IF(NTRAJE == 0)THEN
  IF (.NOT.ALLOCATED(SPECTRAJ)) THEN
    IS = SIZE(SPA3)+SIZE(SPA2)
    IS = (IS+NPCKFTR-1)/NPCKFTR
    ALLOCATE(SPECTRAJ(IS,(NSTART-NITNMI):NSTOP))
    WRITE(NULOUT,9990) 'SPECTRAJ ',SIZE(SPECTRAJ ),SHAPE(SPECTRAJ)
  ENDIF
ENDIF

IF (LTRAJGP .AND. .NOT.ALLOCATED(GPTRAJ)) THEN
  IFLDS=NG3D0*NFLEVG+NG2D0
  IF (NPCKGPTRAJ == 1) THEN
    IF (.NOT.ALLOCATED(GPTRAJ))&
     &ALLOCATE(GPTRAJ(NPROMA,IFLDS,NGPBLKS,(NSTART-NITNMI):NSTOP))
    WRITE(NULOUT,9990) 'GPTRAJ   ',SIZE(GPTRAJ   ),SHAPE(GPTRAJ  )
  ELSEIF (NPCKGPTRAJ == 2) THEN
    IBLKSIZE=(NPROMA*IFLDS+1)/2
    IF (.NOT.ALLOCATED(GPTRAJPK))&
     &ALLOCATE(GPTRAJPK(IBLKSIZE,NGPBLKS,(NSTART-NITNMI):NSTOP))
    WRITE(NULOUT,9990) 'GPTRAJPK ',SIZE(GPTRAJPK ),SHAPE(GPTRAJPK)
  ELSE
    CALL ABOR1('SUALLT: NPCKGPTRAJ>2 NOT ALLOWED')
  ENDIF
ENDIF

IF (LSLAG.AND..NOT.ALLOCATED(TRAJSL)) THEN
  ALLOCATE(TRAJSL(NLENGTSLB,0:NSTOP))
  WRITE(NULOUT,9990) 'TRAJSL   ',SIZE(TRAJSL),SHAPE(TRAJSL)
ENDIF

IF ((LTNEWT .OR. L3DFGAT) .AND. .NOT.ALLOCATED(GPDEPART)) THEN
  IFLDS=NG3D0*NFLEVG+NG2D0
  ALLOCATE(GPDEPART(NPROMA,IFLDS,NGPBLKS))
  WRITE(NULOUT,9990) 'GPDEPART ',SIZE(GPDEPART ),SHAPE(GPDEPART)
ENDIF

!     ------------------------------------------------------------------
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',9I8)

RETURN
END SUBROUTINE SUALLT
