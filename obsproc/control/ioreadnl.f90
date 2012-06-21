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


      USE COMBUFR
      USE YOMCMA
      USE COMRUN
      USE YOMMKCMA
      USE COMDIA
      USE COMTOOLS
      USE YOMIOD
      USE YOMSSMI
      USE YOMNUMC
      USE YOMFDBAC
      USE YOMGLP
      USE YOMSIM
      USE YOMOCMA
      USE YOMLVLY
      USE YOMERR

      CHARACTER*(*)
     & CDNAMELI,CDUNIT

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
