SUBROUTINE SUALMP2


#include "tsmbkind.h"

USE YOMCT0   , ONLY : NCONF    ,NPRINTLEV,NPRTRNS  ,&
            &NPRTRV   ,LALLOPR  ,LELAM    ,&
            &NPRGPNS, NPRGPEW
USE YOMDIM   , ONLY : NDGSA    ,NDGSAG   ,NDGSAL   ,&
            &NDGEN    ,NDGENG   ,NDGENL   ,&
            &NLEI3    ,NUMP     ,NUMCP    ,NGPBLKS  ,&
            &NMSMAX
USE YOMMP    , ONLY : NUMVMO   ,NUMVMOJB ,&
            &MYLATS   ,NVMODIST,NGLOBALINDEX
USE YOMLAP   , ONLY : MYMS
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG
USE YOMINI   , ONLY : NEINI

#ifdef DOC

!**** *SUALMP2 * - Routine to allocate space for some distributed memory arrays

!     Purpose.
!     --------
!           Allocate space for MYLATS, MYNVMO, and MYMS

!**   Interface.
!     ----------
!        *CALL* *SUALMP2*

!     Explicit arguments :  None
!     --------------------


!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group *ECMWF*

!     Modifications.
!     --------------
!        Original : 95-10-01
!        Modified by K. YESSAD (MARCH 1997): parallelisation of FULL-POS,
!         allocation of NFPCORE.
!        K. YESSAD (APRIL 1997): add NUMPROCGP.
!        Modified : 98-10-06 R. El Khatib - Remove NUMPROCGP
!     ------------------------------------------------------------------

#endif

IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: INVMODMXPP, IU

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLDONMI, LLP, LLVAR


LLP = NPRINTLEV >= 1.OR. LALLOPR
IU = NULOUT
ALLOCATE(MYLATS(NDGSAL:NDGENL))
IF(LLP)WRITE(IU,9) 'MYLATS   ',SIZE(MYLATS   ),SHAPE(MYLATS   )

LLVAR=NCONF/100 /= 0.AND.NCONF/100 /= 2
LLDONMI=NEINI /= 0.AND.NEINI /= 2
IF (LLDONMI) THEN
  IF (LLVAR) THEN
    INVMODMXPP=MAX(MAXVAL(NUMVMO),MAXVAL(NUMVMOJB))
  ELSE
    INVMODMXPP=MAXVAL(NUMVMO)
  ENDIF
  ALLOCATE(NVMODIST(INVMODMXPP,NPRTRV))
  IF(LLP)WRITE(IU,9) 'NVMODIST ',SIZE(NVMODIST ),SHAPE(NVMODIST )
ENDIF
ALLOCATE(MYMS(NUMCP))
IF(LLP)WRITE(IU,9) 'MYMS     ',SIZE(MYMS     ),SHAPE(MYMS     )

ALLOCATE(NGLOBALINDEX(NGPTOT))
IF(LLP)WRITE(IU,9) 'NGLOBALIND',SIZE(NGLOBALINDEX),SHAPE(NGLOBALINDEX)

!     ------------------------------------------------------------------
9 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE SUALMP2
