      SUBROUTINE DJINN(KULN1,KULN2)

!**** *DJINN*  - Doubling Jump Into New Namelist

!     Purpose.
!     --------
!           Djinn reads the copy of originally set up namelist and
!       overwrites all the necessary variables in order that job
!       NOEUD 1 is in coherency with *FA1* geometry.

!**   Interface.
!     ----------
!        *CALL* *DJINN(KULN1,KULN2)

!        Explicit arguments :
!        --------------------

!        KULN1         ...   Logical unit - input namelist
!        KULN2         ...   Logical unit - output namelist
!   -------------------------------------------------------------------

!        Implicit arguments :
!        --------------------
!        NAMCT0
!        NAMDIM
!        NAMGEM
!        NAM926
!        NAMVV1
!        YOMCT0
!        YOMPHY
!        YOMDIM
!        YOMGEM
!        YOMVV1
!        YOM926
!        YOMRGRI

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ARPEGE/ALADIN Documentation.

!     Author.
!     -------
!        Radmila Bubnova *GMAP/COMPAS - stage MICECO*

!     Remark.
!     -------

!     Modifications.
!     --------------
!        Original : 92-03-12
!        Modified : 92-09-17 R. El Khatib (file identificator in option)
!        Modified : 92-09-17 R. El Khatib (file identificator in option)
!        Modified : 92-11-20 R. El Khatib (Cleanings)
!        Modified : 92-12-07 M. Hortal (KHTYP=2)
!     ------------------------------------------------------------------

      USE YOMCT0   , ONLY : NPOSTS   ,NHISTS   ,NPISPS   ,NGDITS   ,
     &            NSDITS   ,NDHFGTS  ,NDHFZTS  ,NDHFDTS  ,NDHPTS   ,
     &            NMASSCONS,CNMEXP   ,CFPNCF   ,CFCLASS  ,CTYPE    ,
     &            CNPPATH  ,CFDIRLST ,CNDISPP  ,NFRPLT   ,NCONF    ,
     &            NTASKS   ,NSPACE   ,NCYCLE   ,NFFTCR   ,NSTART   ,
     &            NSTOP    ,NTSPL    ,NQUAD    ,N2DINI   ,NSPPR    ,
     &            NFRPOS   ,NFRISP   ,NFRHIS   ,N3DINI   ,NFRGDI   ,
     &            NFRSDI   ,NCNTVAR  ,NFRDHFG  ,NFRDHFZ  ,NFRDHFD  ,
     &            NFRDHP   ,NFRCO    ,NOPGMR   ,NPRINTLEV,NI0      ,
     &            NI1      ,NFRMASSCON,LCRAYPVP ,LMLTSK   ,LNOR     ,
     &            LFDBOP   ,LMPLOT   ,LGRBOP   ,LIOLPOL  ,LIOFOU1  ,
     &            LIOFOU2  ,LIOTMDT  ,LIODTND  ,LIOFOU15 ,LIOGPP   ,
     &            LIOGP5   ,LIOCFU   ,LIOXFU   ,LIOHOU   ,LIOPIN   ,
     &            LIOGPUA  ,LCOORD   ,LARPEGEF ,LSMSSIG  ,LMULC2   ,
     &            LSEPPH   ,LFROG    ,LSLAG    ,LRPOLE   ,LAPRXPK  ,
     &            LMLTTH   ,LTWOTL   ,LFPOS    ,LAGHIS   ,LIOGAUX  ,
     &            LOPDIS   ,LVENIN   ,LREGETA  ,LSPRT    ,LNHDYN   ,
     &            LCANARI  ,LOLDPP   ,LADJORO  ,LTRAJ    ,LTRAJGG  ,
     &            LGUESS   ,LCVROSS  ,LOBS     ,LOBSC1   ,LOBSREF  ,
     &            LOBSIO   ,LSIMOB   ,LSIMUL   ,LMDYPP   ,LELAM    ,
     &            LRPLANE  ,LFBDAP   ,LSIDG    ,LCUD     ,LIOSPEC  ,
     &            LIOSPBUF ,LBACKG   ,LMINIM   ,LSCREEN  ,LCOMTIM  ,
     &            LREFOUT  ,LIOSSU   ,LIOSCF   ,LIOSXF   ,LIOSUA   ,
     &            LGPOROG  ,LRFRIC   ,LALLOPR  ,LSITRIC  ,LNOBGON  ,
     &            LBLEND   ,LRETC    ,LWRTC    ,LCASIG
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMOP    , ONLY : CFPATH
      USE YOM926   , ONLY : CFNORO   ,CIDEN    ,NJOB     ,NSEGM    ,
     &            NCLIMA   ,NOROG    ,NDOM     ,RCORD    ,WSMAX2   ,
     &            WDMAX2   ,WCMAX2   ,LSPCH    ,LNEIG1   ,LNEIG2   ,
     &            LANISO   ,LTPREC
      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NDGUN    ,NDGUX    ,
     &            NDLUN    ,NDLUX    ,NFLEVG   ,NFTHER   ,NFPASS   ,
     &            NFAUX    ,NFD2D    ,NFC2D    ,NPROMA   ,NFPP3M   ,
     &            NPROMB   ,NPROMC   ,NMSMAX   ,NSMAX    ,NSMIN    ,
     &            NPMAX    ,NCMAX    ,NTCMAX   ,NXMAX    ,NTMAX    ,
     &            NRLEVX   ,NRLATX   ,NUMP     ,LGPQ     ,LGPL     ,
     &            LGPI     ,LGPA     ,LGPO3    ,LSPQ     ,LSPL     ,
     &            LSPI     ,LSPA     ,LGPQIN   ,LCLDPIN
      USE YOMGEM   , ONLY : NSTTYP   ,NHTYP    ,RMUCEN   ,RLOCEN   ,
     &            RSTRET   ,TEQREF   ,RNLGINC
      USE YOMVV1   , ONLY : VVP00    ,DVALH    ,DVBH
      USE YOMRGRI  , ONLY : NRGRI    ,RALIAS
      USE YOMPHY   , ONLY : NBITER   ,NDPSFI   ,LMPHYS   ,LREASUR  ,
     &            LCONDWT  ,LCVPP    ,LHUNEG   ,LNECPP   ,LNEIGE   ,
     &            LRNUMX   ,L2PHYS   ,LANALYS  ,LCVRA    ,LGWD     ,
     &            LGWDC    ,LHMTO    ,LNEBCO   ,LNEBN    ,LNEBR    ,
     &            LNEBT    ,LOZONE   ,LRAY     ,LRAYFM   ,LRAYFM15 ,
     &            LRRMES   ,LSFHYD   ,LSNV     ,LSOLV    ,LSTRA    ,
     &            LSTRAS   ,LSUCV    ,LSUST    ,LTHERMO  ,LVDIF    ,
     &            LTCOEFK  ,LTCVIMP  ,LTDIFUS  ,LTDRAC   ,LTDRAG   ,
     &            LTDRME   ,LTDRO    ,LTDROV   ,LTHMT    ,LTNEBC   ,
     &            LTNEBR   ,LTNEBT   ,LTOZONE  ,LTPLUIE  ,LTPLUIS  ,
     &            LTRANEB  ,LTRADIN  ,LTSOL    ,LTSUP    ,LTTQSAT  ,
     &            LTVEG    ,LFGEL

      IMPLICIT LOGICAL(L)
#include "namct0.h"
#include "nam926.h"
#include "namdim.h"
#include "namgem.h"
#include "namvv1.h"
#include "namrgri.h"
#include "namphy.h"

      CHARACTER*80 CLINE
!     ------------------------------------------------------------------

!*       1.    Open files
!              ----------


      OPEN(KULN1,DELIM="QUOTE")
      OPEN(KULN2,DELIM="QUOTE")

!*       2.    copy modified namelists
!              -----------------------

      REWIND(KULN2)
      WRITE(KULN2,NML=NAMCT0)
      WRITE(KULN2,NML=NAMDIM)
      WRITE(KULN2,NML=NAMGEM)
      WRITE(KULN2,NML=NAMVV1)
      WRITE(KULN2,NML=NAMPHY)
      WRITE(KULN2,NML=NAM926)
      WRITE(KULN2,NML=NAMRGRI)

!*       3.    Copy other namelists
!              --------------------

      REWIND(KULN1)
      CLINE='  '
      LLWOUT=.TRUE.
 310  CONTINUE
      READ (KULN1,FMT='(A)',END=330) CLINE
      IF ( (INDEX(CLINE,'&NAMCT0').NE.0).OR.
     &     (INDEX(CLINE,'&NAMDIM').NE.0).OR.
     &     (INDEX(CLINE,'&NAMGEM').NE.0).OR.
     &     (INDEX(CLINE,'&NAMVV1').NE.0).OR.
     &     (INDEX(CLINE,'&NAMPHY ').NE.0).OR.
     &     (INDEX(CLINE,'&NAMRGRI').NE.0).OR.
     &     (INDEX(CLINE,'&NAM926').NE.0) ) THEN
        LLWOUT=.FALSE.
      ENDIF
      IF ( LLWOUT ) THEN
        WRITE(KULN2,FMT='(A)') CLINE
      ENDIF
      IF ((CLINE(1:2).EQ.' /').OR.(INDEX(CLINE,'&END').NE.0)) THEN
        LLWOUT=.TRUE.
      ENDIF
      GO TO 310
 330  CONTINUE


!*       4.    Close files
!              -----------


      CLOSE(KULN1)
      CLOSE(KULN2)

!------------------------------------------------------------------------------
      RETURN
      END SUBROUTINE DJINN
