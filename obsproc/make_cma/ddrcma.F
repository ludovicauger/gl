      SUBROUTINE DDRCMA

!**** SUBROUTINE DDRCMA - PROCESS CMA DDRS

!        D. VASILJEVIC     ECMWF     27/10/94

!     PURPOSE
!     -------

!        FIND DATE, TIME ETC. FROM CMA FILE

!**   INTERFACE
!     ---------

!        DDRCMA IS CALLED BY SUBROUTINES

!     METHOD
!     ------

!        THE ANALYSIS DATE, TIME ETC. ARE EXTRACTED FROM THE CMA
!     DDRS.

!     EXTERNALS
!     ---------

!        INICMAIO  - INITIALISE CMA PROCESSING
!        FINCMAIO  - FINISH CMA PROCESSING
!        GETIINF   - GET INITIAL INFO. FROM CMA DDRS

!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NBFDATE  ,NBFTIME
      USE PARCMA   , ONLY : JPMXICDL
      USE YOMCMA   , ONLY : NDEPLIST ,NODEPT   ,NRESUPD  ,NUSDUPD  ,
     &            NOSIMUL  ,NO1DVLV  ,NO1DVVA  ,NO1DVSLV ,NOMODLV  ,
     &            NOMODUV  ,NOMODSV  ,LMODPRF  ,LMPSYNOP ,LMPAIREP ,
     &            LMPSATOB ,LMPDRIBU ,LMPTEMP  ,LMPPILOT ,LMPSATEM ,
     &            LMPPAOB  ,LMPSCAT  ,LMPRRAWR
      USE YOMOCMA  , ONLY : NOCLESTL ,NOCLOSTL ,NOMICSTL
      USE YOMGLP   , ONLY : L3DVAR   ,LINCREM  ,LCANARI  ,NANDAT   ,
     &            NANTIM   ,NANCDY   ,NOBF
      USE COMRUN   , ONLY : LMPP     ,LSPREAD  ,NPPROCV1 ,NPPROCV2
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMLVLY  , ONLY : NOTHLAY
      USE YOMIOD   , ONLY : NOUT
#ifdef PARAL
      USE YOMMPP   , ONLY : MYPROC   ,NPROC
#endif

#include "implic.h"
      REAL
     & ZCMDDR1(JPMXICDL) , ZCMDDR2(JPMXICDL)

     & ,ZREPORT(       1) , ZGLOCMA(       1)

!-----------------------------------------------------------------------

      INTEGER
     & ICMDDR1(JPMXICDL) , ICMDDR2(JPMXICDL)

     & ,IREPORT(       1) , IGLOCMA(       1)

     & ,IPPROCV(       8)

!-----------------------------------------------------------------------

!                            EQUIVALENCE
!    1 (ZCMDDR1(1),ICMDDR1(1))
!    2,(ZCMDDR2(1),ICMDDR2(1))
!    3,(ZREPORT(1),IREPORT(1))
!    4 (ZGLOCMA(1),IGLOCMA(1))

!-----------------------------------------------------------------------

#ifdef PARAL

      real zddrs(size(ZCMDDR1) + size(ZCMDDR2))

      INTERFACE GLOBAL
#include "real_global.h"
      END INTERFACE
#endif
#include "stmfun.h"

!        0.       GET CMA DDRS         
!                 ------------

      WRITE(NOUT,'(''0CMA DDRS PRELIMINARY INFORMATION EXTRACTION'')')
#ifdef PARAL
      IPROCNO = 1
      INOPROC = 1
      IF(LMPP)    THEN
        IPROCNO = myproc
        INOPROC = nproc
      ENDIF
#endif

      ILENDDR = JPMXICDL
      ISLOT   = 1
      IGLCMAP = 0
      INOCMAR = 0
#ifdef PARAL
      IF(IPROCNO.EQ.1.OR.
     &   (LMPP.AND..NOT.LSPREAD))    THEN
        CALL INICMAIO('GET IINF',ISLOT,
     &   ZCMDDR1,ICMDDR1,ZCMDDR2,ICMDDR2,ILENDDR,
     &   ZREPORT,IREPORT,ZGLOCMA,IGLOCMA,
     &   IGLCMAP,INOCMAR)
      ELSE
        DO J0 = 1 , ILENDDR
          ZCMDDR1(J0)=0.
          ZCMDDR2(J0)=0.
        ENDDO
      ENDIF
      if (LMPP.and.LSPREAD) then
        zddrs(              1:              size(ZCMDDR1))=ZCMDDR1(:)
        zddrs(size(ZCMDDR1)+1:size(ZCMDDR1)+size(ZCMDDR2))=ZCMDDR2(:)
!         call real_global_sum(NOUT,ZCMDDR1,ILENDDR,INOPROC,IPROCNO)
!         call real_global_sum(NOUT,ZCMDDR2,ILENDDR,INOPROC,IPROCNO)
        call GLOBAL('SUM',NOUT,zddrs,size(zddrs),-1)
        ZCMDDR1(:)=zddrs(              1:              size(ZCMDDR1))
        ZCMDDR2(:)=zddrs(size(ZCMDDR1)+1:size(ZCMDDR1)+size(ZCMDDR2))
      endif
#else
      CALL INICMAIO('GET IINF',ISLOT,
     &              ZCMDDR1,ICMDDR1,ZCMDDR2,ICMDDR2,ILENDDR,
     &              ZREPORT,IREPORT,ZGLOCMA,IGLOCMA,
     &              IGLCMAP,INOCMAR)
#endif
!*
!-----------------------------------------------------------------------

!        1.       GET INITIAL INFO. FROM CMA DDRS
!                 -------------------------------

      CALL GETIINF(NOUT    ,
     &             ZCMDDR1 ,ICMDDR1 ,ZCMDDR2 ,ICMDDR2,
     &             NPPROCV1,NPPROCV2,L3DVAR  ,LINCREM ,LCANARI ,
     &             NANDAT  ,NANTIM  ,NANCDY  ,
     &             NRESUPD ,NUSDUPD ,NODEPT  ,
     &             NO1DVLV ,NO1DVVA ,NO1DVSLV,
     &             NOMODSV ,NOMODLV ,NOMODUV ,
     &             LMODPRF ,LMPSYNOP,LMPAIREP,LMPSATOB,LMPDRIBU,
     &                      LMPTEMP ,LMPPILOT,LMPSATEM,LMPPAOB ,
     &                      LMPSCAT ,LMPRRAWR,
     &             NOSIMUL ,NDEPLIST,
     &             NOCLESTL,NOCLOSTL,NOMICSTL,NOTHLAY ,
     &             NOBF    ,NBFDATE ,NBFTIME                    )
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE DDRCMA
