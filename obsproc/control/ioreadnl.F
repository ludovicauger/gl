      SUBROUTINE IOREADNL(CDNAMELI,KUNIT,CDUNIT)

!**** SUBROUTINE IOREADNL - READ IN A NAMELIST

!        D. VASILJEVIC     ECMWF    14/02/1992

!**   PURPOSE
!     -------

!        NAMELIST READ IN

!**   INTERFACE
!     ---------

!        CALL IOREADNL(CDNAMELI,KUNIT,CDUNIT)
!     WHERE:
!           CDNAMELI   = IF NAMELIST TYPE ITS NAME
!           KUNIT    = UNIT NO.
!           CDUNIT   = UNIT NAME

!        IOREADNL IS CALLED BY IOREQ

!**   METHOD
!     ------

!        AN APPROPIRIATE IO READ ACTION IS TAKEN.

!**   EXTERNALS
!     ---------

!        ENDRUN - ABORT

!**   MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NMXGIBUL ,NMXGRBUL ,NMXBR    ,NPBFLI   ,
     &            NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,NPSEC3   ,
     &            NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS   ,NPDREP   ,
     &            NPCVALS  ,NPPLELM  ,NPPLPKT  ,NPPLPFM  ,NPTSELM  ,
     &            NPTSPKT  ,NPTSPFM  ,NPSCELM  ,NPSCPKT  ,NPSCPFM  ,
     &            NBFDATE  ,NBFTIME  ,LCONVF   ,LTOVSF   ,LSCATF   ,
     &            LSSMIF   ,LAUXBF   ,LFDBBF   ,LBUFRFC  ,LBIGVALU ,
     &            LSPEEDUP ,LBOPRPRO ,LIBUFMER ,LOBUFMER ,LBSSPLIT ,
     &            LBSCOMPR ,LHATBUEN
      USE YOMCMA   , ONLY : NMXGICML ,NMXGRCML ,NMXNVO   ,NMXCRL   ,
     &            NODEPT   ,NRESUPD  ,NUSDUPD  ,NO1DVLV  ,NO1DVVA  ,
     &            NOMODLV  ,NOMODUV  ,NOMODSV  ,LICMAMER ,LOCMAMER ,
     &            LMODPRF  ,LMPSYNOP ,LMPAIREP ,LMPSATOB ,LMPDRIBU ,
     &            LMPTEMP  ,LMPPILOT ,LMPSATEM ,LMPPAOB  ,LMPSCAT  ,
     &            LMPRRAWR
      USE COMRUN   , ONLY : LMPP     ,LCOLLECT ,LSPREAD  ,LMATCHUP ,
     &            LADJMER  ,LCMASORT ,LFREACMA ,LFWRICMA ,LMKCMA   ,
     &            LCMAMERG ,LFEEDBAC ,LBFDBACK ,LCFDBACK ,LTOOLS   ,
     &            LOBSSTAT ,LOBSPLOT
      USE YOMMKCMA , ONLY : LNOEDGES ,LSURPR   ,LZTCONS  ,LSPEHUM  ,
     &            LQERRFRH ,LQERRFT  ,LQERRFP  ,LTENDCOR ,LERRPERS ,
     &            LIFDBACK ,LIFSCOMM ,LSCATINT ,LSINOSOL ,LSCATTHI ,
     &            LTOTSCTH ,NMKCMVSE ,NBUFRVSE ,NTHINSCA ,NOSORTSL
      USE COMDIA   , ONLY : LOPRCMA  ,LOPRCMD  ,LOPRBUFR ,LDATCO   ,
     &            LCONVER  ,LRMS     ,LPREXT   ,RDINLAT  ,RDISLAT  ,
     &            RDIWLON  ,RDIELON  ,NOCTRQ   ,NOBNUM   ,NBURAN1  ,
     &            NBURAN2  ,NSKIPBR
      USE COMTOOLS , ONLY : LBUFTOOL ,LSPLITR  ,LBUGDE   ,LBUGEN   ,
     &            LBUGKY   ,LBUGRE   ,LCMATOOL ,LCMAFD   ,LSIMTOOL ,
     &            LSIMCONV ,NOTIBFTL
      USE YOMIOD   , ONLY : LBUFERIO ,LIEEEIN  ,LIEEEOUT ,LOBUFSIN ,
     &            LOCMASIN ,NOUT
      USE YOMSSMI  , ONLY : NMXSMLI  ,NMXSMEL  ,NSSMISKI ,LSSMITHI
      USE YOMNUMC  , ONLY : NOBITS   ,NOBYTES
      USE YOMFDBAC , ONLY : LFDBKPR  ,LFBREVST ,LFBREVE1 ,LFBRBLEV ,
     &            LFBREVE2 ,LFBRSTAT ,LFBDFLAG ,LFBDFGFL ,LFBDANFL ,
     &            LFBDBLFL ,LFBDDEFL ,LFBDFIFL ,LFBDEVST ,LFBDEVE1 ,
     &            LFBDBLEV ,LFBDEVE2 ,LFBDSTAT ,LFBDQCCO ,LNEWQCCO ,
     &            LFBDDEPT ,LFBDFGDE ,LFBDANDE ,LFBDUIDE ,LFBDUHDE ,
     &            LFBDULID ,LFBDULFD ,LFBDSIDE ,LFBDFIDE ,LEMULDEP ,
     &            LFEEDTPR ,LFEEDTP  ,LTHPWTOG ,LFEEDRA  ,LPRESAFB ,
     &            LSTO1DVT ,LPRESSFB ,LPRESCFB ,LSINGFBF ,LNEWSFES ,
     &            LNEWFLST ,LNBUFRTB ,LBITSHIF ,LBUFRCOM ,LTOVSCOM ,
     &            LSSMICOM ,LSCATCOM ,LFDBKMUP ,LFDBKOCC ,LFDBKDTC ,
     &            LFDBKPOC ,LFDBKSIC ,LFBDERRS ,LFBDFIER ,LFBDOBER ,
     &            LFBDPEER ,LFBDREER ,LFBDFGER
      USE YOMGLP   , ONLY : L3DVAR   ,L3DFGAT  ,LINCREM  ,LCANARI  ,
     &            LSYNOP   ,LCD011   ,LCD014   ,LCD021   ,LCD022   ,
     &            LCD023   ,LCD024   ,LAIREP   ,LCD041   ,LCD141   ,
     &            LCD142   ,LCD144   ,LCD145   ,LCD241   ,LSATOB   ,
     &            LCD088   ,LCD089   ,LCD188   ,LODRIBU  ,LCD063   ,
     &            LCD064   ,LCD165   ,LCD160   ,LTEMP    ,LCD035   ,
     &            LCD036   ,LCD037   ,LCD135   ,LCD137   ,LCD039   ,
     &            LCD040   ,LOPILOT  ,LCD032   ,LCD033   ,LCD034   ,
     &            LSATEM   ,LCD086   ,LCD186   ,LCD185   ,LCD184   ,
     &            LCD200   ,LCD201   ,LCD202   ,LCD210   ,LCD211   ,
     &            LCD212   ,LCD215   ,LOPAOB   ,LCD180   ,LSCATT   ,
     &            LCD008   ,LCD122   ,LCD210SC ,LRARAD   ,LCD001   ,
     &            LBOTLSUR ,LBLSSTSY ,LBLSSTH1 ,LBLSSTSA ,LBLSSTH2 ,
     &            LBLSSTAS ,LBLSSTH3 ,LBOTSSUR ,LBSSSTD1 ,LBSSSTAS ,
     &            LBSSSTRS ,LBSSSTS1 ,LBSSSTS2 ,LBSSSTD2 ,LBSSSTD3 ,
     &            LBOTUPAS ,LBUSSTPI ,LBUSSTPS ,LBUSSTWP ,LBUSSTTS ,
     &            LBUSSTTD ,LBUSSTTM ,LBUSSTTE ,LBOTSATS ,LBSSTHT1 ,
     &            LBSSTHT2 ,LBSSTHT3 ,LBSSTPAO ,LBSSTSLT ,LBSSTSPW ,
     &            LBSSTSHT ,LBSSTSME ,LBSSTTLT ,LBSSTTPW ,LBSSTTHT ,
     &            LBSSTTME ,LBOTAIRE ,LBAISTAI ,LBAISTCO ,LBAISTAM ,
     &            LBAISTAC ,LBOTSATO ,LBSOSTTW ,LBSOSTWO ,LBSOSTT1 ,
     &            LBSOSTT2 ,LBSOST86 ,LBOTERS1 ,LBERST01 ,LBERST02 ,
     &            LBERST03 ,LBOTPAOB ,LBPAST01 ,NANDAT   ,NANTIM   ,
     &            NANCDY   ,NANHOU   ,NANMIN   ,NTBMAR   ,NTFMAR   ,
     &            N4DMIN   ,NMX6HTSL ,NMXBFPTS ,NMXSFPTS ,NMXTSL   ,
     &            NMXCMA   ,NMXBF    ,NO6HTSL  ,NOBFPTS  ,NOSFPTS  ,
     &            NOCFPTS  ,NOTSL    ,NOCMA    ,NOBF     ,NTIMSL   ,
     &            NCENDA   ,NCENHO   ,OBNLAT   ,OBSLAT   ,OBWLON   ,
     &            OBELON   ,EXNLAT   ,EXSLAT   ,EXWLON   ,EXELON
      USE YOMSIM   , ONLY : LSIMULF  ,LISIMMER ,NMXGISML ,NMXGRSML ,
     &            NMXSRL
      USE YOMOCMA  , ONLY : LOCMAF   ,LIOCMMER ,LOOCMMER ,LOCM2NCM ,
     &            LNCM2OCM
      USE YOMLVLY  , ONLY : LOBTHLAY ,LOBPWLAY ,NOTHLAY  ,NOPWLAY  ,
     &            TTHLAY   ,BTHLAY   ,TPWLAY   ,BPWLAY
      USE YOMERR   , ONLY : LERRTHI  ,LERRPWC  ,LHEAREAD ,LRHERRMO ,
     &            LPERERCO ,LFINERCO

#include "implic.h"
#include "namrun.h"
#include "nammkcma.h"
#include "namdia.h"
#include "namtools.h"
#include "nambufr.h"
#include "namcma.h"
#include "namio.h"
#include "namnumc.h"
#include "namfdbac.h"
#include "namglp.h"
#include "namsim.h"
#include "namocma.h"
#include "namlvly.h"
#include "namerr.h"
#include "namssmi.h"
      CHARACTER*(*)
     & CDNAMELI,CDUNIT
!*
!-----------------------------------------------------------------------

!        1.       READ IN A NAMELIST
!                 ------------------


!*          1.1   RUN DESCRIPTION NAMELIST (NAMRUN)

      IF(CDNAMELI.EQ.'NAMRUN')                  THEN
        READ(KUNIT,NAMRUN)

!*          1.2    MAKE CMA NAMELIST (NAMMKCMA)

      ELSEIF(CDNAMELI.EQ.'NAMMKCMA')           THEN
        READ(KUNIT,NAMMKCMA)

!*          1.3    TOOLS NAMELIST (NAMTOOLS)

      ELSEIF(CDNAMELI.EQ.'NAMTOOLS')           THEN
        READ(KUNIT,NAMTOOLS)

!*          1.4    DIAGNOSTICS NAMELIST (NAMDIA)

      ELSEIF(CDNAMELI.EQ.'NAMDIA')             THEN
        READ(KUNIT,NAMDIA)

!*          1.5    BUFR NAMELIST (NAMBUFR)

      ELSEIF(CDNAMELI.EQ.'NAMBUFR')            THEN
        READ(KUNIT,NAMBUFR)

!*          1.6    CMA NAMELIST (NAMCMA)

      ELSEIF(CDNAMELI.EQ.'NAMCMA')             THEN
        READ(KUNIT,NAMCMA)

!*          1.7    I/O NAMELIST (NAMIO)

      ELSEIF(CDNAMELI.EQ.'NAMIO')              THEN
        READ(KUNIT,NAMIO)

!*          1.8    NUMERICAL PARAMETERS NAMELIST (NAMNUMC)

      ELSEIF(CDNAMELI.EQ.'NAMNUMC')            THEN
        READ(KUNIT,NAMNUMC)

!*          1.9    FEEDBACK PARAMETERS NAMELIST (NAMFDBAC)

      ELSEIF(CDNAMELI.EQ.'NAMFDBAC')           THEN
        READ(KUNIT,NAMFDBAC)

!*          1.10   RUN GLOBAL PARAMETERS NAMELIST (NAMGLP)

      ELSEIF(CDNAMELI.EQ.'NAMGLP')             THEN
        READ(KUNIT,NAMGLP)

!*          1.11   SIM. OBS. NAMELIST (NAMSIM)

      ELSEIF(CDNAMELI.EQ.'NAMSIM')             THEN
        READ(KUNIT,NAMSIM)

!*          1.12   OLD CMA NAMELIST (NAMOCMA)

      ELSEIF(CDNAMELI.EQ.'NAMOCMA')            THEN
        READ(KUNIT,NAMOCMA)

!*          1.13   OLD CMA NAMELIST (NAMOCMA)

      ELSEIF(CDNAMELI.EQ.'NAMLVLY')            THEN
        READ(KUNIT,NAMLVLY)

!*          1.14   ERRORS NAMELIST (NAMERR)

      ELSEIF(CDNAMELI.EQ.'NAMERR')             THEN
        READ(KUNIT,NAMERR)

!*          1.15   SSMI NAMELIST (NAMSSMI)

      ELSEIF(CDNAMELI.EQ.'NAMSSMI')            THEN
        READ(KUNIT,NAMSSMI)

!*          1.16   NOT KNOWN NAMELIST NAME

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOREADNL'')')  
        WRITE(NOUT,'('' NOT KNOWN NAMELIST:'',A)') CDNAMELI
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE IOREADNL
