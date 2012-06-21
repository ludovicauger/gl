      SUBROUTINE COA2COO(PREPORT,KREPORT,KSLOT,
     &                   PROWCMA,KROWCMA,
     &                   PGLOCMA,KGLOCMA,KCMAARL,KNOCMAR,KTABLE)

!**** SUBROUTINE COA2COO - CREATE FINAL OUTPUT OLD CMA FILE

!        D. VASILJEVIC   ECMWF     22/1/93

!     PURPOSE
!     -------

!        CREATE FINAL OUTPUT OLD CMA FILE

!**   INTERFACE
!     ---------

!        CALL COA2COO(PREPORT,KREPORT,KSLOT,
!                     PROWCMA,KROWCMA,
!                     PGLOCMA,KGLOCMA,KCMAARL,KNOCMAR,KTABLE)
!     WHERE:
!           PREPORT  = CMA REPORT
!           KREPORT  = CMA REPORT
!           KSLOT    = TIME SLOT INDEX

!        COA2COO IS CALLED BY

!     METHOD
!     ------

!        AUX. OLD CMA FILE IS COPIED TO A FINAL OLD CMA OUTPUT
!     FILE.

!     EXTERNALS
!     ---------

!        ORDERS  - CRAY SORT
!        ENDRUN  - ABORT

!-----------------------------------------------------------------------


      USE YOMOCMA  , ONLY : NMXGLOCL ,NMXROCML ,NMXOCMRL ,NMXROWS
      USE PARSORT  , ONLY : JPXSORTO ,JPXWORKL

#include "implic.h"
      REAL
     & PROWCMA (NMXROCML)  ,  PGLOCMA (NMXGLOCL)  ,  PREPORT (NMXOCMRL)

!-----------------------------------------------------------------------

      INTEGER
     & KROWCMA (NMXROCML)  ,  KGLOCMA (NMXGLOCL)  ,  KREPORT (NMXOCMRL)
     & ,KTABLE  (NMXROWS )

     & ,IDATA   (2,JPXSORTO),  IINDEX  (JPXSORTO)  ,  IWORK   (JPXWORKL)
!*
!-----------------------------------------------------------------------

!        1.             READ IN AUX. OLD CMA AND COPY IT TO OUTPUT
!                       ------------------------------------------
!                       OLD CMA FILE (NOT IMPLEMENTED)
!                       ------------------------------

#ifdef CRAY
      IF(LOOCMMER)                                    GO TO 2
      WRITE(NOUT,'(''0ERROR IN SUBROUTINE COA2COO;'',
     &             '' FILE RESIDENT OLD CMA NOT IMPLEMENTED'')')
      CALL ENDRUN
!*
!-----------------------------------------------------------------------

!        2.             MEMORY RESIDENT
!                       ---------------

 2    CONTINUE

!*          2.0         PRESET

      ITOTOB  = 0
      INONTOV = 0
      ISCAOB  = 0
      ITOTLN  = 0
      INODATR = 0
      IMXDARL = 0
      IMXREPL = 0
      INOAA10 = 0
      INOAA11 = 0
      INOAA12 = 0
      INOAA14 = 0

!*          2.1         SORT OLD CMA

      IPOINT = 0
      ICOUNT = 0

!*          2.1.1       LOOP OVER GLOBAL ARRAY

 211  CONTINUE
      IF(IPOINT.GE.KCMAARL)                       GO TO 2112

!*          2.1.1.1     STORE VARIOUS PARAMETERS

      ICOUNT = ICOUNT + 1
      IF(ICOUNT.GT.NMXSORTO)      THEN
        WRITE(NOUT,'(''0ERROR IN COA2COO; NO. OF OBS. TOO BIG'')')
        WRITE(NOUT,'('' NO. OF OBS. REACHED/ALLOWED: '',I10)') ICOUNT
        CALL ENDRUN
      ENDIF
      IDATA(1,ICOUNT) = KGLOCMA(IPOINT+NOCMBOX)
      IDATA(2,ICOUNT) = IPOINT
      IPOINT = IPOINT + KGLOCMA(IPOINT+NOCMRLN)
      GO TO 211

!*          2.1.1.2     CROSS CHECK

 2112 CONTINUE

!*          2.1.2       SORT IT

      NMODE = 0
      CALL ORDERS(NMODE ,IWORK ,IDATA ,IINDEX,ICOUNT,NRECLN,NKEYLN,
     &            NRADIX                                           )
      IF(NMODE.LT.0)     THEN
        WRITE(NOUT,'('' ERROR IN COA2COO, ORDERS RETURN CODE: '',I5)')
     &   NMODE
        IF(NMODE.NE.-7)  THEN
          CALL ENDRUN
        ENDIF
      ENDIF

!*          2.1.3       TAKE OUT SORTED REPORTS

      IROWCR          = 0
      IROWPO          = NINLEN
      KROWCMA(NINLEN) = NINLEN
      DO JLOOP    =   1    ,    ICOUNT
        ISTART= IDATA (2,IINDEX(JLOOP))
        IROW  = KGLOCMA(ISTART+NOCMBOX)/1000
        IF(IROW.NE.IROWCR)  THEN
          IF(IROWCR.NE.0)     THEN
            CALL RPLOCMA(PROWCMA,KROWCMA,KTABLE ,KSLOT  ,
     &                   ITOTOB ,INONTOV,ISCAOB ,ITOTLN ,
     &                   INODATR,IMXDARL,IMXREPL,
     &                   INOAA10,INOAA11,INOAA12,INOAA14 )
          ENDIF
          IROWCR          = IROW
          IROWPO          = NINLEN
          KROWCMA(NINLEN) = NINLEN
        ENDIF

        IF(IROWPO+KGLOCMA(ISTART+NOCMRLN).GT.NMXROCML)    THEN
          WRITE(NOUT,'(''0ERROR IN COA2COO; ROW ARRAY TOO SMALL'')')
          WRITE(NOUT,'('' ROW ARRAY LEN.: '',I10)') NMXROCML
          CALL ENDRUN
        ENDIF

        DO JCOPY = 1 , KGLOCMA(ISTART+NOCMRLN)
          PROWCMA(IROWPO+JCOPY) = PGLOCMA(ISTART+JCOPY)
        ENDDO
        IROWPO = IROWPO + KGLOCMA(ISTART+NOCMRLN)
        KROWCMA(NINLEN) = KROWCMA(NINLEN) + KGLOCMA(ISTART+NOCMRLN)
      ENDDO
      CALL RPLOCMA(PROWCMA,KROWCMA,KTABLE ,KSLOT ,
     &             ITOTOB ,INONTOV,ISCAOB ,ITOTLN,
     &             INODATR,IMXDARL,IMXREPL,
     &             INOAA10,INOAA11,INOAA12,INOAA14 )

!*          2.2         UPDATE DDRs

      LLPRINT = .TRUE.
      CALL OCMDDR (KSLOT  ,KTABLE ,LLPRINT,
     &             ITOTOB ,INONTOV,ISCAOB ,ITOTLN,
     &             INODATR,IMXDARL,IMXREPL,
     &             INOAA10,INOAA11,INOAA12,INOAA14 )
#endif
!*
!-----------------------------------------------------------------------

!        3.             RETURN
!                       ------

      RETURN
      END SUBROUTINE COA2COO
