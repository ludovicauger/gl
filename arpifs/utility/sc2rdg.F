      SUBROUTINE SC2RDG(KPROMA,KPCT,KFIELDS,KIOGP,KDGSA,
     &                  PGPBUF,KBLEN,KSTAGPB,KJUMP,LDIO,
     &                  KSTA,KEND,KPACK,KEXPB,PGP)
#ifdef DOC

!**** *SC2RDG* - Read in gridpoint array from work file

!     Purpose.  Read in gridpoint array from
!     --------  workfile or alternativly copy from grid-point buffer.

!**   Interface.
!     ----------
!        *CALL* *SC2RDG(...)

!        Explicit arguments :  KPROMA  - dimensioning  
!        --------------------  KPCT    - packet number  
!                              KFIELDS - number of fields
!                              KIOGP   - I/O unit for workfile
!                              KDGSA   - "firsts" latitude
!                              PGPBUF  - grid-point buffer
!                              KBLEN   - length of PGPBUF
!                              KSTAGPB - start adress in buf.
!                              KJUMP   - points to first column
!                                        processed by this call
!                              LDIO    - .TRUE. if IO scheme 
!                              KSTA    - starting point in pct
!                              KEND    - end point in pct     
!                              KPACK   - packing factor       
!                              KEXPB   - number of bits for exponent
!                                        in packed data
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
!     ------------------------------------------------------------------
#endif

      USE YOMDIM   , ONLY : NPROMA

      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN)  :: KPROMA,KPCT,KFIELDS,KIOGP,KDGSA,KJUMP
      REAL   ,INTENT(IN)  :: PGPBUF(:)
      INTEGER,INTENT(IN)  :: KBLEN,KSTAGPB,KSTA,KEND,KPACK,KEXPB
      LOGICAL,INTENT(IN)  :: LDIO
      REAL   ,INTENT(OUT) :: PGP(KPROMA,KFIELDS)
! === END OF INTERFACE BLOCK ===
      REAL ZGPB(((KPROMA*KFIELDS-1)/512+1)*512)
      INTEGER LOC

      INTERFACE
#include "emptb.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    READ IN GRIDPOINT ARRAY.
!              ------------------------

      IWORDS=KEND-KSTA+1

!*       1.2       READ IN BUFFER
      IF(LDIO) THEN
        IZGPB=LOC(ZGPB)
        IREC=KPCT-KDGSA+1
        ILENR=0
        CALL MIOREAD(KIOGP,IREC,ILENR,IZGPB,'WAIT')
        ISTA=1
        DO JF=1,KFIELDS
          CALL EMPTB(IWORDS,PGP(KSTA,JF),ZGPB,ILENR,ISTA,KPACK,KEXPB)
        ENDDO

!*       1.3       COPY FROM GRIDPOINT BUFFER

      ELSE
        IJUMP=KJUMP-1
        IF (KPACK.EQ.1) THEN
          ISTA=KSTAGPB+1+IJUMP*KFIELDS
        ELSE

!  It is assumed that GT9BUF data always is read/written in
!  NPROMA chunks (except for the last potentially smaller chunk).
!  Restrictions are necessary because reading/writing of packed
!  data has to start on a word boundary.

          IBLOCKS=IJUMP/NPROMA
          IF (IBLOCKS*NPROMA.NE.IJUMP)
     &     CALL ABOR1('SC2RDG: INCONSISTENT WRITING OF PACKED DATA')
          IPCKUNIT = (NPROMA+KPACK-1)/KPACK
          ISTA = KSTAGPB+1+IPCKUNIT*IBLOCKS*KFIELDS
        ENDIF

        DO JF=1,KFIELDS
          CALL EMPTB(IWORDS,PGP(KSTA,JF),PGPBUF,KBLEN,ISTA,KPACK,KEXPB)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2RDG
