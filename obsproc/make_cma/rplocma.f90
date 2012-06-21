      SUBROUTINE RPLOCMA(PROWCMA,KROWCMA,KTABLE ,KSLOT  ,
     &                   KTOTOB ,KNONTOV,KSCAOB ,KTOTLN ,
     &                   KNODATR,KMXDARL,KMXREPL,
     &                   KNOAA10,KNOAA11,KNOAA12,KNOAA14 )

!**** SUBROUTINE RPLOCMA - RESET POINTERS AND WRITE OUT ROW OF DATA

!        D. VASILJEVIC    ECMWF    15/06/1995

!     PURPOSE
!     -------

!        RESET POINTERS AND WRITE OUT ROW OF CMA DATA

!**   INTERFACE
!     ---------

!        CALL RPLOCMA(KCMNUM)
!     WHERE KCMNUM = CMA FILE NUMBER
!           KCFPOS = POSITION IN COF ARRAY

!        RPLOCMA IS CALLED FROM SUBROUTINE RETSEL

!     METHOD
!     ------

!        WRITE OUT CMA ROW OF DATA AND RESET THEIR POINTERS
!     AND TABLES.

!**   EXTERNALS
!     ---------

!     WRITEU  -  WRITE UNBLOCKED FILE
!     CHECKIO -  CHECK I/O COMPLITION
!     ENDRUN  -  ERROR EXIT ROUTINE

!-----------------------------------------------------------------------


      USE YOMOCMA  , ONLY : NMXROCML ,NMXROWS
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC

#include "implic.h"
      REAL
     & PROWCMA (NMXROCML)

!-----------------------------------------------------------------------

      INTEGER
     & KROWCMA (NMXROCML)
     & ,KTABLE  (NMXROWS )

!-----------------------------------------------------------------------

#include "stmfun.h"

!*
!-----------------------------------------------------------------------

!        1.       OLD CMA OUT
!                 -----------

#ifdef CRAY

!*          1.1   CHECK IF CMA EMPTY

      IF(KROWCMA(NINLEN).EQ.NINLEN)  THEN
        GO TO 2
      ENDIF

!*          1.2   RECORD LEN. TO BE MULTIPLE OF 512

      IRECLN  = (KROWCMA(NINLEN)/MBLOLN+1) * MBLOLN
      KNODATR = KNODATR + 1
      IF(IRECLN.GT.KMXDARL)   KMXDARL = IRECLN

!*          1.2.1 REMEBAR REC. LEN.

      KTOTLN         =  KTOTLN + KROWCMA(NINLEN)

!*          1.2.2 FIND OUT NO. OF OBS. IN THIS ROW

      IPOS   = NINLEN
      ILEN   = NINLEN
      LLEND  = .FALSE.
 1221 CONTINUE
      IF(LLEND)                                        GO TO 130
      IF(ILEN+KROWCMA(IPOS+NOCMRLN).GE.KROWCMA(NINLEN))  THEN
        LLEND= .TRUE.
      ENDIF
      KTOTOB  = KTOTOB + 1

      IF(KROWCMA(IPOS+NOCMRLN).GT.KMXREPL) THEN
        KMXREPL = KROWCMA(IPOS+NOCMRLN)
      ENDIF

      IF(KROWCMA(IPOS+NOCMOTP).EQ.NSATEM)  THEN
        IF(KROWCMA(IPOS+NOCMSID)     .EQ.'      10'.OR.
     &   KROWCMA(IPOS+NOCMSID)     .EQ.'     235'    ) THEN
          KNOAA10 = KNOAA10 + 1
        ELSEIF(KROWCMA(IPOS+NOCMSID).EQ.'      11'.OR.
     &   KROWCMA(IPOS+NOCMSID).EQ.'     236'    ) THEN
          KNOAA11 = KNOAA11 + 1
        ELSEIF(KROWCMA(IPOS+NOCMSID).EQ.'      12'.OR.
     &   KROWCMA(IPOS+NOCMSID).EQ.'     237'    ) THEN
          KNOAA12 = KNOAA12 + 1
        ELSEIF(KROWCMA(IPOS+NOCMSID).EQ.'      14'.OR.
     &   KROWCMA(IPOS+NOCMSID).EQ.'     239'    ) THEN
          KNOAA14 = KNOAA14 + 1
        ENDIF
        II4=KROWCMA  (IPOS  +NOCMITY)/1000000
        IAX=KROWCMA  (IPOS  +NOCMITY)/1000
        IIC=(IAX*1000-II4*1000000)/1000
        ICDTYP=KROWCMA  (IPOS  +NOCMITY) - IAX*   1000
        IF(ICDTYP.NE.NSTMCD .AND. ICDTYP.NE.NSTOVS .AND.
     &   ICDTYP.NE.NGTHR2 .AND. ICDTYP.NE.NSSMI       ) THEN
          KNONTOV = KNONTOV + 1
        ENDIF
      ELSEIF(KROWCMA(IPOS+NOCMOTP).EQ.NSCATT) THEN
        KSCAOB  = KSCAOB + 1
      ELSE
        KNONTOV = KNONTOV + 1
      ENDIF

      ILEN = ILEN + KROWCMA(IPOS+NOCMRLN)
      IPOS = IPOS + KROWCMA(IPOS+NOCMRLN)
      GO TO 1221

!*          1.3   UPDATE CMA TABLE (TABLE OF LENGTHS OF RECORDS)

 130  CONTINUE
      IROW        = KROWCMA(NINLEN+NOCMBOX)
      IROW        = IROW / 1000
      KTABLE(IROW)= IRECLN

!*          1.4   WRITE OUT CMA RECORD

      IUNIT = NOCMAIO(KSLOT)
      CALL WRITEU(IUNIT ,PROWCMA,IRECLN,IROW    ,
     &            KTABLE,NLATM+1,     2,NMXOCMDL )

!*          1.4.1 CHECK FOR I/O

      IUNITS = 0
      CALL CHECKIO(IUNIT,IUNITS)
      IF(IUNITS.LT.0)                                   GO TO 2

      WRITE(NOUT,'(''1I/O ERROR ON UNIT'',I5)') IUNIT
      IF(IUNITS.EQ.0) WRITE(NOUT,'('' END OF FILE DETECTED'')')
      CALL ENDRUN
#endif
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

 2    CONTINUE
      RETURN
      END SUBROUTINE RPLOCMA
