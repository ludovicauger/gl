SUBROUTINE SC2RDG (PGPBUF,KPCT,KJUMP,KSTA,KEND,PGP)
#ifdef DOC

!**** *SC2RDG* - Read in gridpoint array from work file

!     Purpose.  Read in gridpoint array from
!     --------  workfile or alternativly copy from grid-point buffer.

!**   Interface.
!     ----------
!        *CALL* *SC2RDG(...)

!        --------------------  PGPBUF  - grid-point buffer
!                              KPCT    - packet number  
!                              KJUMP   - points to first column
!                                        processed by this call
!                              KSTA    - starting point in pct
!                              KEND    - end point in pct     
!                              PGP     - output array   

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. MIOREAD - read routine from MIO package
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        MIO documentation

!     Author.
!     -------
!        Mats Hamrud  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-08-01
!        M Fisher : 99-11-10  -  introduced the gridpoint_buffer type
!     ------------------------------------------------------------------
#endif

USE YOMDIM   , ONLY : NDGSA, NPROMA
USE YOMLUN   , ONLY : NULERR
USE GRIDPOINT_BUFFERS , ONLY : GRIDPOINT_BUFFER

#include "tsmbkind.h"

IMPLICIT NONE

TYPE(gridpoint_buffer), INTENT(IN)  :: PGPBUF
INTEGER_M             , INTENT(IN)  :: KPCT,KJUMP,KSTA,KEND
REAL_B                , INTENT(OUT) :: PGP(NPROMA,PGPBUF%IFIELDS)

! === END OF INTERFACE BLOCK ===


!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLOCKS, IJUMP, IPCKUNIT, ISTA, IWORDS, JF, J,&
           & ISTAGPB,II

INTERFACE
#include "emptb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    READ IN GRIDPOINT ARRAY.
!              ------------------------

IF( .NOT. ASSOCIATED (PGPBUF%GPBUF)) THEN
  WRITE(NULERR,*)'SC2RDG:GRID-POINT BUFFER NOT ALLOCATED ',PGPBUF%CLNAME
  CALL ABOR1('SC2RDG:GRID-POINT BUFFER NOT ALLOCATED')
ENDIF
IF( .NOT.PGPBUF%LFILLED) THEN
  WRITE(NULERR,*)'SC2RDG:GRID-POINT BUFFER NOT FILLED ',PGPBUF%CLNAME
  CALL ABOR1('SC2RDG:GRID-POINT BUFFER NOT FILLED')
ENDIF
ISTAGPB = PGPBUF%ISTA(KPCT)
IWORDS = KEND-KSTA+1


!*       1.3       COPY FROM GRIDPOINT BUFFER

IJUMP=KJUMP-1
IF (PGPBUF%IPACK == 1) THEN
  ISTA=ISTAGPB+1+IJUMP*PGPBUF%IFIELDS
ELSE

!  It is assumed that GT9BUF data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

  IBLOCKS=IJUMP/NPROMA
  IF (IBLOCKS*NPROMA /= IJUMP)&
   &CALL ABOR1('SC2RDG: INCONSISTENT WRITING OF PACKED DATA')
  IPCKUNIT = (NPROMA+PGPBUF%IPACK-1)/PGPBUF%IPACK
  ISTA = ISTAGPB+1+IPCKUNIT*IBLOCKS*PGPBUF%IFIELDS
ENDIF

IF(PGPBUF%IPACK == 1) THEN
  II = ISTA
  DO JF=1,PGPBUF%IFIELDS
    DO J=1,IWORDS
      PGP(KSTA+J-1,JF) = PGPBUF%GPBUF(II)
      II = II+1
    ENDDO
  ENDDO
  ISTA = II
ELSE
  DO JF=1,PGPBUF%IFIELDS
    CALL EMPTB(IWORDS,PGP(KSTA,JF),PGPBUF%GPBUF,PGPBUF%IBLEN,ISTA, &
    & PGPBUF%IPACK,PGPBUF%IEXPB)
  ENDDO
ENDIF

IF(ISTA > PGPBUF%IBLEN+1) then
  WRITE(NULERR,*)PGPBUF%CLNAME, ISTA,PGPBUF%IBLEN
  CALL ABOR1('SC2RDG:GRID-POINT BUFFER TOO SMALL')
ENDIF
  

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SC2RDG
