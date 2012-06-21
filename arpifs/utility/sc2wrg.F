      SUBROUTINE SC2WRG(KPROMA,KPCT,KFIELDS,KIOGP,KDGSA,
     &                  PGPBUF,KBLEN,KSTAGPB,LDIO,
     &                  KSTA,KEND,KPACK,KEXPB,PGP)
#ifdef DOC

!**** *SC2WRG* - Write out gridpoint array to work file

!     Purpose.  Write out the gridpoint array to work file
!     --------  or alternativly copy to grid-point buffer.
!               Optionally the fields are packed before writing out.

!**   Interface.
!     ----------
!        *CALL* *SC2WRG(...)*

!        Explicit arguments :  KPROMA -  dimensioning         (input)
!        --------------------  KPCT   - packet number         (input)
!                              KFIELDS - number of fields     (input)
!                              KIOGP- I/O unit for workfile   (input)
!                              KDGSA   - "firsts" latitude
!                              PGPBUF - grid-point buffer     (output)
!                              KBLEN  - length of PGPBUF      (input)
!                              KSTAGPB - start adress in buf. (input)
!                              KSTA    - start adress         (input)
!                              KEND    - end adress           (input)
!                              KPACK   - packing factor       (input)
!                              KEXPB - exp. bits fro packing  (input)
!                              LDIO    - .TRUE. if IO scheme  (input)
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

      IMPLICIT LOGICAL (L)

      INTEGER,INTENT(IN)  :: KPROMA,KPCT,KFIELDS,KIOGP,KDGSA
      REAL   ,INTENT(OUT) :: PGPBUF(:)
      INTEGER,INTENT(IN)  :: KBLEN,KSTAGPB,KSTA,KEND,KPACK,KEXPB
      LOGICAL,INTENT(IN)  :: LDIO
      REAL   ,INTENT(IN)  :: PGP(KPROMA,KFIELDS)
! === END OF INTERFACE BLOCK ===
      REAL ZGPB(((KPROMA*KFIELDS-1)/512+1)*512)
      INTEGER LOC

      INTERFACE
#include "fillb.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE OUT GRIDPOINT ARRAY.
!              --------------------------

!*       1.1       CALCULATE LENGTHS

      ILEN=KPROMA*KFIELDS
      IWORDS=KEND-KSTA+1

!*       1.2       WRITE OUT BUFFER

      IF(LDIO) THEN
        IZGPB=LOC(ZGPB)
        ILENR=((ILEN-1)/512+1)*512
        ISTA=1
        DO JF=1,KFIELDS
          CALL FILLB(IWORDS,PGP(KSTA,JF),ZGPB,ILENR,ISTA,KPACK,KEXPB)
        ENDDO
        ILENP=ISTA-1
        ILENRP=((ILENP-1)/512+1)*512
        IREC=KPCT-KDGSA+1
        CALL MIOWRITE(KIOGP,IREC,ILENRP,IZGPB,'WAIT')

!*       1.3       COPY TO GRIDPOINT BUFFER

      ELSE
        ISTAGPB=KSTAGPB+1
        DO JF=1,KFIELDS
          CALL FILLB(IWORDS,PGP(KSTA,JF),PGPBUF,KBLEN,ISTAGPB,
     &               KPACK,KEXPB)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SC2WRG



