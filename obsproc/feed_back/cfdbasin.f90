      SUBROUTINE CFDBASIN(CDRUN,
     &                    PICMDDR1,PICMDDR2,
     &                    KICMDDR1,KICMDDR2,
     &                    PIREPORT,PIHEADER,PIBODYE ,
     &                    KIREPORT,KIHEADER,KIBODYE ,
     &                    PIGLOCMA,KIGLOCMA,
     &                    KCMPROR ,KCMREPE ,KCMREPR ,
     &                    PROWCMA ,KROWCMA ,
     &                    PGLOCMA ,KGLOCMA ,KTABLE  ,
     &                    POCMAREP,KOCMAREP,
     &                    KOCMPROR,KOCMREPE          )

!**** SUBROUTINE CFDBASIN - SINGLE TASK (NON-MPP) OLD CMA FEEDBACK

!        D.VASILJEVIC     ECMWF     1/7/94

!     PURPOSE
!     -------

!        MASTER ROUTINE FOR SINGLE TASK (NON-MPP) OLD CMA FEEDBACK

!**   INTERFACE
!     ---------

!        CALL CFDBASIN(CDRUN,
!                      PICMDDR1,PICMDDR2,
!                      KICMDDR1,KICMDDR2,
!                      PIREPORT,PIHEADER,PIBODYE ,
!                      KIREPORT,KIHEADER,KIBODYE ,
!                      PIGLOCMA,KIGLOCMA,
!                      KCMPROR ,KCMREPE ,KCMREPR ,
!                      PROWCMA ,KROWCMA ,
!                      PGLOCMA ,KGLOCMA ,KTABLE  ,
!                      POCMAREP,KOCMAREP,
!                      KOCMPROR,KOCMREPE          )
!     WHERE:  
!           PICMDDR1 = CMA DDR 1 ARRAY
!           PICMDDR2 = CMA DDR 2 ARRAY
!           KICMDDR1 = CMA DDR 1 ARRAY
!           KICMDDR2 = CMA DDR 2 ARRAY
!           PIREPORT = CMA REPORT ARRAY
!           PIHEADER = CMA REPORT HEADER ARRAY
!           PIBODYE  = CMA REPORT BODY ENTRY ARRAY
!           KIREPORT = CMA REPORT ARRAY
!           KIHEADER = CMA REPORT HEADER ARRAY
!           KIBODYE  = CMA REPORT BODY ENTRY ARRAY
!           PIGLOCMA = GLOBAL CMA ARRAY
!           KIGLOCMA = GLOBAL CMA ARRAY
!           KCMPROR  = ACC. ARRAY FOR NO. OF PROCESSED CMA REPS.
!           KCMREPE  = ACC. ARRAY FOR NO. OF EXTRACTED CMA REPS.
!           KCMREPR  = ACC. ARRAY FOR NO. OF RETREIVED CMA REPS.
!           PROWCMA  = OLD CMA ROW OF DATA ARRAY
!           KROWCMA  = OLD CMA ROW OF DATA ARRAY
!           PGLOCMA  = GLOBAL OLD CMA ARRAY
!           KGLOCMA  = GLOBAL OLD CMA ARRAY
!           KTABLE   = TABLE OF ROW OLD CMA ROW LEN.
!           POCMAREP = OLD CMA REPORT ARRAY
!           KOCMAREP = OLD CMA REPORT ARRAY
!           KOCMPROR = ACC. ARRAY FOR NO. OF PROCESSED OLD CMA REPS.
!           KOCMREPE = ACC. ARRAY FOR NO. OF EXTRACTED OLD CMA REPS.

!     METHOD
!     ------


!     EXTERNALS
!     ---------

!        INICMAIO - INITIALISE INPUT CMA FILE
!        INIOOCMF - INITIALISE OUTPUT OLD CMA FILE
!        SCANCMA1 - SCAN CMA REPORTS 
!        OCMDDR   - OLD CMA DDR
!        COA2COO  - AUX. OLD CMA TO OLD CMA OUTPUT
!        CMASTA   - CMA STAT.
!        OCMASTA  - OLD CMA STAT.
!        FINCMAIO - FINISH PROCESSING WITH INPUT CMA FILE 
!        FINOOCMF - FINISH PROCESSING WITH OUTPUT OLD CMA FILE

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE PARCMA   , ONLY : JPMXICDL ,JPMXOTP  ,JPMXOCT
      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXOTP   ,NMXOCT   ,
     &            NMXBEL   ,NMXHEL   ,NMXCRL   ,NMXDCL
      USE YOMOCMA  , ONLY : LOCMAF   ,NMXGLOCL ,NMXROCML ,NMXOCMRL ,
     &            NMXROWS
      USE YOMGLP   , ONLY : NO6HTSL  ,NOCMA
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC

#include "implic.h"
      REAL
     & PIREPORT(NMXCRL  )  ,  PIHEADER(NMXHEL  )  ,  PIBODYE (NMXBEL  )
     & ,PICMDDR1(NMXDCL  )  ,  PICMDDR2(NMXDCL  )

     & ,PIGLOCMA(NMXGRCML)

     & ,PROWCMA (NMXROCML)  ,  PGLOCMA (NMXGLOCL)  ,  POCMAREP(NMXOCMRL)

!-----------------------------------------------------------------------

      INTEGER
     & KIREPORT(NMXCRL  )  ,  KIHEADER(NMXHEL  )  ,  KIBODYE(NMXBEL  )
     & ,KICMDDR1(NMXDCL  )  ,  KICMDDR2(NMXDCL  )

     & ,KIGLOCMA(NMXGICML)

     & ,KCMPROR (NMXOCT ,NMXOTP )
     & ,KCMREPE (NMXOCT ,NMXOTP )
     & ,KCMREPR (NMXOCT ,NMXOTP )
     & ,IDUMMY  (JPMXOCT,JPMXOTP)

     & ,KROWCMA (NMXROCML)  ,  KGLOCMA (NMXGLOCL)  ,  KOCMAREP(NMXOCMRL)

     & ,KTABLE  (NMXROWS )

     & ,KOCMPROR(NMXOCT ,NMXOTP )
     & ,KOCMREPE(NMXOCT ,NMXOTP )

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             PRESET/INITIALISE
!                       -----------------

!*
!-----------------------------------------------------------------------

!        2.             INITIALISE INPUT/OUTPUT OBS. FILES PROCESSING
!                       ---------------------------------------------


!*          2.1         PRESET

      DO J0 = 1 , NMXROWS
        KTABLE  (J0) = 0
      ENDDO

!*          2.2         INPUT CMA FILE

      ILENDDR = JPMXICDL
      INOICMAR= 0
      IIGLCMAP= 0
      DO JSLOT = 1 , NOCMA
        ISLOT = JSLOT
        CALL INICMAIO(CDRUN,ISLOT,
     &   PICMDDR1,KICMDDR1,PICMDDR2,KICMDDR2,ILENDDR,
     &   PIREPORT,KIREPORT,PIGLOCMA,KIGLOCMA,
     &   IIGLCMAP,INOICMAR)
      ENDDO

!*          2.3         OUTPUT OLD CMA FILES

      INOCMAR= 0
      IF(LOCMAF)           THEN
        DO JSLOT = 1 , NOCMA
          ISLOT = JSLOT
          CALL INIOOCMF(CDRUN,ISLOT)
        ENDDO
      ENDIF
!*
!-----------------------------------------------------------------------

!        3.             OLD CMA  FEEDBACK CREATION
!                       --------------------------


!*          3.1         PRESET CMA SCAN


!*          3.1.1       PRE SET CMA ACCUMULATION ARRAYS
!                       1. KCMPROR = NO. OF PROCESSED REPORTS  
!                       2. KCMREPE = NO. OF EXTRACTED REPORTS  
!                       3. KCMREPR = NO. OF RETREIVED REPORTS  

      DO JCOT = 1 , NMXOTP
        DO JCCT = 1 , NMXOCT
          KCMPROR (JCCT,JCOT) = 0
          KCMREPE (JCCT,JCOT) = 0
          KCMREPR (JCCT,JCOT) = 0
          IDUMMY  (JCCT,JCOT) = 0
        ENDDO
      ENDDO

!*          3.1.2       PRE SET OLD CMA ACCUMULATION ARRAYS
!                       1. KOCMPROR = NO. OF PROCESSED REPORTS  
!                       2. KOCMREPE = NO. OF EXTRACTED REPORTS  

      DO JCOT = 1 , NMXOTP
        DO JCCT = 1 , NMXOCT
          KOCMPROR(JCCT,JCOT) = 0
          KOCMREPE(JCCT,JCOT) = 0
        ENDDO
      ENDDO

!*          3.1.3       INPUT CMA/OUTPUT OLD CMA GLOBAL ARRAY LENGTH

      IICMAARL = IIGLCMAP
      ICMAARL  = 0

!*          3.1.4       INPUT CMA/OUTPUT OLD CMA GLOBAL ARRAY INITIAL
!                       POSITION

      IIGLCMAP = 0
      IGLCMAP  = 0

!*          3.1.5       UNIQUE CMA REPORTS  NOS. FROM TO

      ICMMUQNF = 1
      ICMMUQNT = INOICMAR

!*          3.2         SCAN CMA REPORTS

      IF(LOCMAF)            THEN
        CALL SCANCMA1(CDRUN   ,
     &   PGLOCMA ,KGLOCMA ,ICMAARL ,IGLCMAP ,INOCMAR ,
     &   KOCMAREP,POCMAREP,
     &   KOCMPROR,KOCMREPE,
     &   PIREPORT,KIREPORT,
     &   PIGLOCMA,KIGLOCMA,IICMAARL,IIGLCMAP,
     &   INOICMAR,ICMMUQNF,ICMMUQNT,
     &   KCMPROR ,KCMREPE ,KCMREPR                    )
      ENDIF

!*          3.3         OLD CMA DDRs

      IF(LOCMAF)            THEN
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
        LLPRINT = .FALSE.
        DO JSLOT = 1 , NO6HTSL
          ISLOT = JSLOT
          CALL OCMDDR(ISLOT  ,KTABLE ,LLPRINT,
     &     ITOTOB ,INONTOV,ISCAOB ,ITOTLN,
     &     INODATR,IMXDARL,IMXREPL,
     &     INOAA10,INOAA11,INOAA12,INOAA14)
        ENDDO
      ENDIF

!*          3.4         OUTPUT OLD CMA FILES

      IF(LOCMAF)      THEN
        DO JSLOT = 1 , NO6HTSL
          ISLOT = JSLOT
          CALL COA2COO(POCMAREP,KOCMAREP,ISLOT ,
     &     PROWCMA ,KROWCMA ,
     &     PGLOCMA ,KGLOCMA ,ICMAARL,INOCMAR,KTABLE)
        ENDDO
      ENDIF

!*          3.5         PRINT STATISTICS ETC.


!*          3.5.1       NO. OF CMA  PROCESSED/EXTRACTED/RETREIVED REP.

      CALL CMASTA (CDRUN,KCMPROR,KCMREPE,KCMREPR,IDUMMY )

!*          3.5.2       NO. OF OLD CMA PROCESSED/EXTRACTED REP.

      IF(LOCMAF)     THEN
        CALL OCMASTA(CDRUN,KOCMPROR,KOCMREPE)
      ENDIF
!*
!-----------------------------------------------------------------------

!        4.             FINISH OFF INPUT/OUTPUT FILES PROCESSING
!                       ----------------------------------------


!*          4.1         INPUT CMA FILES

      DO JSLOT = 1 , NOCMA
        ISLOT = JSLOT
        CALL FINCMAIO(CDRUN,ISLOT)
      ENDDO

!*          4.2         OUTPUT OLD CMA FILES

      IF(LOCMAF)          THEN
        DO JSLOT = 1 , NOCMA
          ISLOT = JSLOT
          CALL FINOOCMF(CDRUN,ISLOT)
        ENDDO
      ENDIF
!*
!-----------------------------------------------------------------------

!        5.             RETURN
!                       ------

      RETURN
      END SUBROUTINE CFDBASIN
