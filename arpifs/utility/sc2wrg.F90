SUBROUTINE SC2WRG(PGPBUF,KPCT,KJUMP,KSTA,KEND,PGP)
#ifdef DOC

!**** *SC2WRG* - Write out gridpoint array to work file

!     Purpose.  Write out the gridpoint array to work file
!     --------  or alternativly copy to grid-point buffer.
!               Optionally the fields are packed before writing out.

!**   Interface.
!     ----------
!        *CALL* *SC2WRG(...)*

!        Explicit arguments :  
!        --------------------  PGPBUF - grid-point buffer     (output)
!                              KPCT   - packet number         (input)
!                              KJUMP - points to first column 
!                                    processed by this call   (input)
!                              KSTA    - start address        (input)
!                              KEND    - end adress           (input)
!                              PGP     - input array         (input)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals. MIOWRITE - write routine from MIO package
!     ---------- FILLB    - interface to packing routines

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
!        Modified : 92-12-20 M.Hamrud - packing and compacting of fields
!     ------------------------------------------------------------------
#endif

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NPROMA, NDGSA
USE YOMLUN   , ONLY : NULERR
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer


IMPLICIT NONE


INTEGER_M               ,INTENT(IN)    :: KPCT,KJUMP,KSTA,KEND
TYPE(GRIDPOINT_BUFFER)  ,INTENT(INOUT) :: PGPBUF
REAL_B   ,INTENT(IN)  :: PGP(NPROMA,PGPBUF%IFIELDS)

! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBLOCKS, IJUMP, &
             &IPCKUNIT,  ISTA, IWORDS,  JF, ISTAGPB, II, J


INTERFACE
#include "fillb.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

IF( .NOT. ASSOCIATED (PGPBUF%GPBUF)) THEN
  WRITE(NULERR,*)'SC2WRG:GRID-POINT BUFFER NOT ALLOCATED',PGPBUF%CLNAME
  CALL ABOR1('SC2WRG:GRID-POINT BUFFER NOT ALLOCATED')
ENDIF

!*       1.1       CALCULATE LENGTHS

ISTAGPB = PGPBUF%ISTA(KPCT)
IWORDS  = KEND-KSTA+1


!*       1.3       COPY TO GRIDPOINT BUFFER

IJUMP = KJUMP-1
IF (PGPBUF%IPACK == 1) THEN
  ISTA = ISTAGPB+1+IJUMP*PGPBUF%IFIELDS
ELSE

!  It is assumed that GT9BUF data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

  IBLOCKS = IJUMP/NPROMA
  IF (IBLOCKS*NPROMA /= IJUMP)&
   &CALL ABOR1('SC2WRG: INCONSISTENT WRITING OF PACKED DATA')
  IPCKUNIT = (NPROMA+PGPBUF%IPACK-1)/PGPBUF%IPACK
  ISTA = ISTAGPB+1+IPCKUNIT*IBLOCKS*PGPBUF%IFIELDS
ENDIF

IF(PGPBUF%IPACK == 1) THEN
  II = ISTA
  DO JF=1,PGPBUF%IFIELDS
    DO J=1,IWORDS
      PGPBUF%GPBUF(II) = PGP(KSTA+J-1,JF)
      II = II+1
    ENDDO
  ENDDO
  ISTA = II
ELSE
  DO JF=1,PGPBUF%IFIELDS
    CALL FILLB(IWORDS,PGP(KSTA,JF),PGPBUF%GPBUF,PGPBUF%IBLEN,ISTA, &
     & PGPBUF%IPACK,PGPBUF%IEXPB)
  ENDDO
ENDIF

IF(ISTA > PGPBUF%IBLEN+1) then
  WRITE(NULERR,*)PGPBUF%CLNAME, ISTA,PGPBUF%IBLEN
  CALL ABOR1('SC2WRG:GRID-POINT BUFFER TOO SMALL')
ENDIF

PGPBUF%LFILLED = .TRUE.

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SC2WRG
