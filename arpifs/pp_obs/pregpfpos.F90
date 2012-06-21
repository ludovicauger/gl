SUBROUTINE PREGPFPOS (LDBEFORE,LDPHY,LDXFU,LDCFU)


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : LARPEGEF
USE YOMDPHY  , ONLY : NGP
USE YOMGPPB  , ONLY : GPPBUF
USE YOMCFU   , ONLY : NFDCFU
USE YOMGFUB  , ONLY : GFUBUF
USE YOMXFU   , ONLY : NFDXFU
USE YOMXFUB  , ONLY : XFUBUF
USE YOMGPSK  , ONLY : GPSSUBUF ,GPSCFBUF ,GPSXFBUF
USE YOMPHYDS , ONLY : NMAXGCOD ,NFLDPTP
USE GRIDPOINT_BUFFERS , ONLY : ALLOCATED_GRIDPOINT_BUFFER, &
                             & ALLOCATE_GRIDPOINT_BUFFER,  &
                             & DEALLOCATE_GRIDPOINT_BUFFER

#ifdef DOC

!**** *PREGPFPOS*  - Prepare Full Post-Processing on grid point fields

!     PURPOSE.
!     --------
!        To save model gp data and pack current data before go post-processing

!**   INTERFACE.
!     ----------
!       *CALL* *PREGPFPOS*

!        EXPLICIT ARGUMENTS
!        --------------------
!           LDBEFORE: .TRUE.  = operation to be performed BEFORE post-processing
!                   : .FALSE. = operation to be performed AFTER  post-processing
!           LDPHY   : Post-processing on physical fields activated
!           LDXFU   : Post-processing on instantaneous fluxes activated
!           LDCFU   : Post-processing on cumulated fluxes activated

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE.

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
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-01-28 by R. El Khatib (from gridfpos)
!                 
!        Modified : 00-11-23 by R. Randriamampianina: 
!                                  Skip process for empty buffers.
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE
LOGICAL, INTENT(IN) :: LDBEFORE, LDPHY, LDXFU, LDCFU

INTEGER_M :: IFLDPTC(NFDCFU), IFLDPTX(NFDXFU), IFLDPTS(NGP)
LOGICAL LLAFTER

!     LOCAL INTEGER SCALARS
INTEGER_M :: JF



!*       1. BEFORE POST-PROCESSING
!           ----------------------

!        1.1 Save & pack physical fields

IF (NGP > 0.AND.LDPHY.AND.LDBEFORE) THEN
  IF (.NOT.ALLOCATED_GRIDPOINT_BUFFER(GPSSUBUF)) THEN
    CALL ALLOCATE_GRIDPOINT_BUFFER ('GPSSUBUF',GPSSUBUF,GPPBUF%IFIELDS, &
               &  GPPBUF%IPACK, GPPBUF%IEXPB)
  ENDIF
  CALL CPGRIDF(GPPBUF,GPSSUBUF)
  IF (LARPEGEF) THEN
    CALL PKGRIDA(NMAXGCOD,GPPBUF,NFLDPTP)
  ELSE
    CALL PKGRIDG(NMAXGCOD,GPPBUF,NFLDPTP)
  ENDIF
ENDIF

!        1.2 Save & pack instantaneous fluxes

IF (LDXFU.AND.LDBEFORE.AND.NFDXFU > 0) THEN
  IF(.NOT.ALLOCATED_GRIDPOINT_BUFFER(GPSXFBUF))THEN
    CALL ALLOCATE_GRIDPOINT_BUFFER('GPSXFBUF',GPSXFBUF,XFUBUF%IFIELDS, &
               &  XFUBUF%IPACK, XFUBUF%IEXPB)
  ENDIF
  CALL CPGRIDF(XFUBUF,GPSXFBUF)
  DO JF=1,NFDXFU
    IFLDPTX(JF)=JF
  ENDDO
  IF (LARPEGEF) THEN
    CALL PKGRIDA(NFDXFU,XFUBUF,IFLDPTX)
  ELSE
    CALL PKGRIDG(NFDXFU,XFUBUF,IFLDPTX)
  ENDIF
ENDIF

!        1.3 Save & pack cumulated fluxes

IF (LDCFU.AND.LDBEFORE.AND.NFDCFU > 0) THEN
  IF(.NOT.ALLOCATED_GRIDPOINT_BUFFER(GPSCFBUF))THEN
    CALL ALLOCATE_GRIDPOINT_BUFFER('GPSCFBUF',GPSCFBUF,GFUBUF%IFIELDS, &
               & GFUBUF%IPACK, GFUBUF%IEXPB)
  ENDIF
  CALL CPGRIDF(GFUBUF,GPSCFBUF)
  DO JF=1,NFDCFU
    IFLDPTC(JF)=JF
  ENDDO
  IF (LARPEGEF) THEN
    CALL PKGRIDA(NFDCFU,GFUBUF,IFLDPTC)
  ELSE
    CALL PKGRIDG(NFDCFU,GFUBUF,IFLDPTC)
  ENDIF
ENDIF


!*       2. AFTER POST-PROCESSING
!           ---------------------


LLAFTER=.NOT.LDBEFORE

!        1.2 Recover physical fields

IF (LDPHY.AND.LLAFTER.AND.NGP > 0) THEN
  CALL CPGRIDF(GPSSUBUF,GPPBUF)
  IF (ALLOCATED_GRIDPOINT_BUFFER(GPSSUBUF) ) THEN
    CALL DEALLOCATE_GRIDPOINT_BUFFER (GPSSUBUF)
  ENDIF
ENDIF

!        1.2 Recover instantaneous fluxes 

IF (LDXFU.AND.LLAFTER.AND.NFDXFU > 0) THEN
  CALL CPGRIDF(GPSXFBUF,XFUBUF)
  IF ( ALLOCATED_GRIDPOINT_BUFFER(GPSXFBUF) ) THEN
    CALL DEALLOCATE_GRIDPOINT_BUFFER(GPSXFBUF)
  ENDIF
ENDIF

!        1.3 Recover cumulated fluxes 

IF (LDCFU.AND.LLAFTER.AND.NFDCFU > 0) THEN
  CALL CPGRIDF(GPSCFBUF,GFUBUF)
  IF (ALLOCATED_GRIDPOINT_BUFFER(GPSCFBUF) ) THEN
    CALL DEALLOCATE_GRIDPOINT_BUFFER(GPSCFBUF)
  ENDIF
ENDIF


! ---------------------------------------------------------------------
RETURN
END SUBROUTINE PREGPFPOS
