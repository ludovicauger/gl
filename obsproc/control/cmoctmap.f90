      SUBROUTINE CMOCTMAP(CDMAP  ,KOUT   ,
     &                    KOBTYP ,KCDTYP ,
     &                    KOTSQNO,KCDSQNO )

!**** SUBROUTINE CMOCTMAP - MAP CMA OBSERVATION AND CODE TYPES

!        D. VASILJEVIC    ECMWF    01/09/1994

!     PURPOSE
!     -------

!        MAP CMA OBSERVATION AND CODE TYPE INTO SEQUENCE NOS.

!**   INTERFACE
!     ---------

!        CALL CMOCTMAP(CDMAP  ,KOUT   ,
!                      KOBTYP ,KCDTYP ,
!                      KOTSQNO,KCDSQNO )
!     WHERE:
!           CDMAP   = MAP EITHER CMA/BUFR INTO SEQUENCE NO. OR THE
!                     OTHER WAY ROUND
!           KOUT    = OUTPUT UNIT
!           KOBTYP  = OBS. TYPE
!           KCDTYP  = OBS. CODE TYPE
!           KOTSQNO = OBS. TYPE SEQUENCE NO.
!           KCDSQNO = OBS. CODE TYPE SEQUENCE NO.

!        CMOCTMAP IS CALLED BY

!**   METHOD
!     ------

!        FOR EACH OBS. AND CODE TYPE WITHIN AN OBS. TYPE A SIMPLE 
!     SEQUENCE NO. IS ASSIGNED.

!**   EXTERNALS
!     ---------

!        ENDRUN - ABORT

!**   MODIFICATIONS
!     -------------

!-----------------------------------------------------------------------


      USE YOMCOCTP , ONLY : NSYNOP   ,NSYNOPSQ ,NSRSCD   ,NSRSCDSQ ,
     &            NATSCD   ,NATSCDSQ ,NSHSCD   ,NSHSCDSQ ,NABSCD   ,
     &            NABSCDSQ ,NSHRED   ,NSHREDSQ ,NATSHS   ,NATSHSSQ ,
     &            NAIREP   ,NAIREPSQ ,NAIRCD   ,NAIRCDSQ ,NCODAR   ,
     &            NCODARSQ ,NCOLBA   ,NCOLBASQ ,NAMDAR   ,NAMDARSQ ,
     &            NACARS   ,NACARSSQ ,NSIMAI   ,NSIMAISQ ,NSATOB   ,
     &            NSATOBSQ ,NSTBCD   ,NSTBCDSQ ,NSTB86   ,NSTB86SQ ,
     &            NSTB87   ,NSTB87SQ ,
     &            NSST     ,NSSTSQ   ,NDRIBU   ,NDRIBUSQ ,NDRBCD   ,
     &            NDRBCDSQ ,NBATHY   ,NBATHYSQ ,NTESAC   ,NTESACSQ ,
     &            NDERS1   ,NDERS1SQ ,NTEMP    ,NTEMPSQ  ,NLDTCD   ,
     &            NLDTCDSQ ,NSHTCD   ,NSHTCDSQ ,NTDROP   ,NTDROPSQ ,
     &            NROCOB   ,NROCOBSQ ,NROCSH   ,NROCSHSQ ,NMBTMP   ,
     &            NMBTMPSQ ,NSIMTE   ,NSIMTESQ ,NPILOT   ,NPILOTSQ ,
     &            NLDPCD   ,NLDPCDSQ ,NSHPCD   ,NSHPCDSQ ,NWPPCD   ,
     &            NWPPCDSQ ,NSATEM   ,NSATEMSQ ,NSTMCD   ,NSTMCDSQ ,
     &            NSTOVS   ,NSTOVSSQ ,NSTDWL   ,NSTDWLSQ ,NSTTOV   ,
     &            NSTTOVSQ ,NGTSTB   ,NGTSTBSQ ,NGTST1   ,NGTST1SQ ,
     &            NGTST2   ,NGTST2SQ ,NGTHRB   ,NGTHRBSQ ,NGTHR1   ,
     &            NGTHR1SQ ,NGTHR2   ,NGTHR2SQ ,NSSMI    ,NSSMISQ
      USE YOMCOCTP , ONLY :
     &            NPAOB    ,NPAOBSQ  ,NPABCD   ,NPABCDSQ ,NSCATT   ,
     &            NSCATTSQ ,NSCAT1   ,NSCAT1SQ ,NSCAT2   ,NSCAT2SQ ,
     &            NSCAT3   ,NSCAT3SQ ,NRARAD   ,NRARADSQ ,NRARA1   ,
     &            NRARA1SQ ,NSYRCD   ,NSYRCDSQ

#include "implic.h"
      CHARACTER*(*)
     & CDMAP
!*
!-----------------------------------------------------------------------

!        1.        MAP CMA OBS. AND CODE TYPE INTO SEQUENCE NO.
!                  --------------------------------------------

      IF(CDMAP.EQ.'CODETOSQ' )       THEN

!*          1.1    SYNOP

        IF(KOBTYP.EQ.NSYNOP)           THEN
          KOTSQNO = NSYNOPSQ

!*          1.1.1  SYNOP LAND REPORT

          IF(KCDTYP.EQ.NSRSCD)           THEN
            KCDSQNO = NSRSCDSQ

!*          1.1.2  SYNOP LAND AUTOMATIC REPORT

          ELSEIF(KCDTYP.EQ.NATSCD)      THEN
            KCDSQNO = NATSCDSQ

!*          1.1.3  SYNOP-SHIP REPORT

          ELSEIF(KCDTYP.EQ.NSHSCD)      THEN
            KCDSQNO = NSHSCDSQ

!*          1.1.4  SYNOP-SHIP ABBREVIATED REPORT

          ELSEIF(KCDTYP.EQ.NABSCD)      THEN
            KCDSQNO = NABSCDSQ

!*          1.1.5  SYNOP SHRED REPORT

          ELSEIF(KCDTYP.EQ.NSHRED)      THEN
            KCDSQNO = NSHREDSQ

!*          1.1.6  SYNOP AUTOMATIC SHIP REPORT

          ELSEIF(KCDTYP.EQ.NATSHS)      THEN
            KCDSQNO = NATSHSSQ

!*          1.1.7  FRENCH SYNOP AUTOMATIC LAND REPORT

          ELSEIF(KCDTYP.EQ.NSYRCD)      THEN
            KCDSQNO = NSYRCDSQ

!*          1.1.9  UNKNOWN CMA CODE TYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN CMA CODE TYPE'')')
            WRITE(KOUT,'('' CMA OBS. TYPE:'',I10)') KOBTYP
            WRITE(KOUT,'('' CMA CODE TYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          1.2    AIREP

        ELSEIF(KOBTYP.EQ.NAIREP)      THEN
          KOTSQNO = NAIREPSQ

!*          1.2.1  AIRCRAFT REPORT

          IF(KCDTYP.EQ.NAIRCD)           THEN
            KCDSQNO = NAIRCDSQ

!*          1.2.2  CODAR REPORT

          ELSEIF(KCDTYP.EQ.NCODAR)       THEN
            KCDSQNO = NCODARSQ

!*          1.2.3  COLBA REPORT

          ELSEIF(KCDTYP.EQ.NCOLBA)       THEN
            KCDSQNO = NCOLBASQ

!*          1.2.4  AMDAR AIRCRAFT REPORT

          ELSEIF(KCDTYP.EQ.NAMDAR)       THEN
            KCDSQNO = NAMDARSQ

!*          1.2.5  ACARS AIRCRAFT REPORT

          ELSEIF(KCDTYP.EQ.NACARS)       THEN
            KCDSQNO = NACARSSQ

!*          1.2.6  SIMULATED AIREP REPORT

          ELSEIF(KCDTYP.EQ.NSIMAI)       THEN
            KCDSQNO = NSIMAISQ

!*          1.2.9  UNKNOWN CMA CODE TYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN CMA CODE TYPE'')')
            WRITE(KOUT,'('' CMA OBS. TYPE:'',I10)') KOBTYP
            WRITE(KOUT,'('' CMA CODE TYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          1.3    SATOB

        ELSEIF(KOBTYP.EQ.NSATOB)       THEN
          KOTSQNO = NSATOBSQ

!*          1.3.1  SATOB REPORT

          IF(KCDTYP.EQ.NSTBCD)            THEN
            KCDSQNO = NSTBCDSQ

!*          1.3.2  HIGH RES. VIS WIND SATOB REPORT

          ELSEIF(KCDTYP.EQ.NSTB86)            THEN
            KCDSQNO = NSTB86SQ

!*          1.3.3  SST REPORT

          ELSEIF(KCDTYP.EQ.NSST  )       THEN
            KCDSQNO = NSSTSQ

!*          1.3.4  AMV SATOB REPORT

          ELSEIF(KCDTYP.EQ.NSTB87)            THEN
            KCDSQNO = NSTB87SQ

!*          1.3.9  UNKNOWN CMA CODE TYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN CMA CODE TYPE'')')
            WRITE(KOUT,'('' CMA OBS. TYPE:'',I10)') KOBTYP
            WRITE(KOUT,'('' CMA CODE TYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          1.4    DRIBU

        ELSEIF(KOBTYP.EQ.NDRIBU)       THEN
          KOTSQNO = NDRIBUSQ

!*          1.4.1  DRIBU REPORT

          IF(KCDTYP.EQ.NDRBCD)            THEN
            KCDSQNO = NDRBCDSQ

!*          1.4.2  BATHY REPORT

          ELSEIF(KCDTYP.EQ.NBATHY)       THEN
            KCDSQNO = NBATHYSQ

!*          1.4.3  TESAC REPORT

          ELSEIF(KCDTYP.EQ.NTESAC)       THEN
            KCDSQNO = NTESACSQ

!*          1.4.4  ERS1 AS DRIBU

          ELSEIF(KCDTYP.EQ.NDERS1)       THEN
            KCDSQNO = NDERS1SQ

!*          1.4.9  UNKNOWN CMA CODE TYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN CMA CODE TYPE:'')')
            WRITE(KOUT,'('' CMA OBS. TYPE:'',I10)') KOBTYP
            WRITE(KOUT,'('' CMA CODE TYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          1.5    TEMP

        ELSEIF(KOBTYP.EQ.NTEMP )       THEN
          KOTSQNO = NTEMPSQ

!*          1.5.1  LAND TEMP REPORT

          IF(KCDTYP.EQ.NLDTCD)            THEN
            KCDSQNO = NLDTCDSQ

!*          1.5.2  TEMP SHIP REPORT

          ELSEIF(KCDTYP.EQ.NSHTCD)       THEN
            KCDSQNO = NSHTCDSQ

!*          1.5.3  TEMP-DROP REPORT

          ELSEIF(KCDTYP.EQ.NTDROP)       THEN
            KCDSQNO = NTDROPSQ

!*          1.5.4  ROCOB REPORT

          ELSEIF(KCDTYP.EQ.NROCOB)       THEN
            KCDSQNO = NROCOBSQ

!*          1.5.5  ROCOB SHIP REPORT

          ELSEIF(KCDTYP.EQ.NROCSH)       THEN
            KCDSQNO = NROCSHSQ

!*          1.5.6  MOBILE TEMP REPORT

          ELSEIF(KCDTYP.EQ.NMBTMP)       THEN
            KCDSQNO = NMBTMPSQ

!*          1.5.7  SIMULATED TEMP STATION CODE TYPE

          ELSEIF(KCDTYP.EQ.NSIMTE)       THEN
            KCDSQNO = NSIMTESQ

!*          1.5.9  UNKNOWN CMA CODE TYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN CMA CODE TYPE:'')')
            WRITE(KOUT,'('' CMA OBS. TYPE:'',I10)') KOBTYP
            WRITE(KOUT,'('' CMA CODE TYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          1.6    PILOT

        ELSEIF(KOBTYP.EQ.NPILOT)       THEN
          KOTSQNO = NPILOTSQ

!*          1.6.1  LAND PILOT REPORT

          IF(KCDTYP.EQ.NLDPCD)            THEN
            KCDSQNO = NLDPCDSQ

!*          1.6.2  SHIP PILOT REPORT

          ELSEIF(KCDTYP.EQ.NSHPCD)       THEN
            KCDSQNO = NSHPCDSQ

!*          1.6.3  WIND PROFILERS

          ELSEIF(KCDTYP.EQ.NWPPCD)       THEN
            KCDSQNO = NWPPCDSQ

!*          1.6.9  UNKNOWN CMA CODE TYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN CMA CODE TYPE'')')
            WRITE(KOUT,'('' CMA OBS. TYPE:'',I10)') KOBTYP
            WRITE(KOUT,'('' CMA CODE TYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF  

!*          1.7    SATEM

        ELSEIF(KOBTYP.EQ.NSATEM)       THEN
          KOTSQNO = NSATEMSQ

!*          1.7.1  SATEM REPORT

          IF(KCDTYP.EQ.NSTMCD)            THEN
            KCDSQNO = NSTMCDSQ

!*          1.7.2  HIGH RESOLUTION SATTELITE REPORT

          ELSEIF(KCDTYP.EQ.NSTOVS)       THEN
            KCDSQNO = NSTOVSSQ

!*          1.7.3  HIGH RESOLUTION SIMULATED DWL SATELLITE REPORT

          ELSEIF(KCDTYP.EQ.NSTDWL)       THEN
            KCDSQNO = NSTDWLSQ

!*          1.7.4  HIGH RESOLUTION SIMULATED TOVS SATELLITE REPORT

          ELSEIF(KCDTYP.EQ.NSTTOV)       THEN
            KCDSQNO = NSTTOVSQ

!*          1.7.5  GTS BUFR SATEM REPORT
!                  (250 KM TEMP AND HUM PROFILES)

          ELSEIF(KCDTYP.EQ.NGTSTB)       THEN
            KCDSQNO = NGTSTBSQ

!*          1.7.6  GTS BUFR SATEM CLEAR RADIANCE REPORT

          ELSEIF(KCDTYP.EQ.NGTST1)       THEN
            KCDSQNO = NGTST1SQ

!*          1.7.7  GTS BUFR SATEM RETR PROFILES AND
!                  CLEAR RADIANCES REPORT

          ELSEIF(KCDTYP.EQ.NGTST2)       THEN
            KCDSQNO = NGTST2SQ

!*          1.7.8  HIGH RES 80 KM BUFR NON GTS SATEM RETR PROFILES

          ELSEIF(KCDTYP.EQ.NGTHRB)       THEN
            KCDSQNO = NGTHRBSQ

!*          1.7.9  HIGH RES 80 KM BUFR NON GTS SATEM CLEAR
!                  RADIANCE REPORT

          ELSEIF(KCDTYP.EQ.NGTHR1)       THEN
            KCDSQNO = NGTHR1SQ

!*          1.7.10 HIGH RES 80 KM BUFR NON GTS SATEM PROFILES AND
!                  CLEAR RADIANCE REPORT

          ELSEIF(KCDTYP.EQ.NGTHR2)       THEN
            KCDSQNO = NGTHR2SQ

!*          1.7.11 SSMI/TRMM REPORT

          ELSEIF(KCDTYP.EQ.NSSMI )       THEN
            KCDSQNO = NSSMISQ

!*          1.6.12 UNKNOWN CMA CODE TYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN CMA CODE TYPE'')')
            WRITE(KOUT,'('' CMA OBS. TYPE:'',I10)') KOBTYP
            WRITE(KOUT,'('' CMA CODE TYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF  

!*          1.8    PAOB

        ELSEIF(KOBTYP.EQ.NPAOB )       THEN
          KOTSQNO = NPAOBSQ

!*          1.8.1  PAOB REPORT

          IF(KCDTYP.EQ.NPABCD)            THEN
            KCDSQNO = NPABCDSQ

!*          1.8.9  UNKNOWN CMA CODE TYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN CMA CODE TYPE'')')
            WRITE(KOUT,'('' CMA OBS. TYPE:'',I10)') KOBTYP
            WRITE(KOUT,'('' CMA CODE TYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          1.9    SCATTEROMETER

        ELSEIF(KOBTYP.EQ.NSCATT)       THEN
          KOTSQNO = NSCATTSQ

!*          1.9.1  SCATTEROMETER CODE 1

          IF(KCDTYP.EQ.NSCAT1)            THEN
            KCDSQNO = NSCAT1SQ

!*          1.9.2  SCATTEROMETER CODE 2

          ELSEIF(KCDTYP.EQ.NSCAT2)            THEN
            KCDSQNO = NSCAT2SQ

!*          1.9.3  SCATTEROMETER CODE 3

          ELSEIF(KCDTYP.EQ.NSCAT3)            THEN
            KCDSQNO = NSCAT3SQ

!*          1.9.9  UNKNOWN CMA CODE TYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN CMA CODE TYPE'')')
            WRITE(KOUT,'('' CMA OBS. TYPE:'',I10)') KOBTYP
            WRITE(KOUT,'('' CMA CODE TYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          1.10   RAW RADIANCES

        ELSEIF(KOBTYP.EQ.NRARAD)       THEN
          KOTSQNO = NRARADSQ

!*          1.10.1 RAW RADIANCES CODE 1

          IF(KCDTYP.EQ.NRARA1)            THEN
            KCDSQNO = NRARA1SQ

!*          1.10.9 UNKNOWN CMA CODE TYPE

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN CMA CODE TYPE'')')
            WRITE(KOUT,'('' CMA OBS. TYPE:'',I10)') KOBTYP
            WRITE(KOUT,'('' CMA CODE TYPE:'',I10)') KCDTYP
            CALL ENDRUN
          ENDIF

!*          1.11   UNKNOWN CMA TYPE

        ELSE
          WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
          WRITE(KOUT,'('' UNKNOWN CMA OBS. TYPE'')')
          WRITE(KOUT,'('' CMA OBS. TYPE:'',I10)') KOBTYP
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        3.        MAP CMA SEQUENCE NO. INTO OBS. AND CODE TYPE
!                  --------------------------------------------

      ELSEIF(CDMAP.EQ.'SQTOCODE' )     THEN

!*          3.1    SYNOP

        IF(KOTSQNO.EQ.NSYNOPSQ)           THEN
          KOBTYP  = NSYNOP

!*          3.1.1  SYNOP LAND REPORT

          IF(KCDSQNO.EQ.NSRSCDSQ)           THEN
            KCDTYP  = NSRSCD

!*          3.1.2  SYNOP LAND AUTOMATIC REPORT

          ELSEIF(KCDSQNO.EQ.NATSCDSQ)      THEN
            KCDTYP  = NATSCD

!*          3.1.3  SYNOP-SHIP REPORT

          ELSEIF(KCDSQNO.EQ.NSHSCDSQ)      THEN
            KCDTYP  = NSHSCD

!*          3.1.4  SYNOP-SHIP ABBREVIATED REPORT

          ELSEIF(KCDSQNO.EQ.NABSCDSQ)      THEN
            KCDTYP  = NABSCD

!*          3.1.5  SYNOP SHRED REPORT

          ELSEIF(KCDSQNO.EQ.NSHREDSQ)      THEN
            KCDTYP  = NSHRED

!*          3.1.6  SYNOP AUTOMATIC SHIP REPORT

          ELSEIF(KCDSQNO.EQ.NATSHSSQ)      THEN
            KCDTYP  = NATSHS

!*          3.1.7  FRENCH SYNOP AUTOMATIC LAND REPORT

          ELSEIF(KCDSQNO.EQ.NSYRCDSQ)      THEN
            KCDTYP  = NSYRCD

!*          3.1.9  UNKNOWN CMA CODE TYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN SYNOP CMA CODE TYPE'',
     &       '' SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' CMA CODE TYPE SEQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          3.2    AIREP

        ELSEIF(KOTSQNO.EQ.NAIREPSQ)      THEN
          KOBTYP  = NAIREP

!*          3.2.1  AIRCRAFT REPORT

          IF(KCDSQNO.EQ.NAIRCDSQ)           THEN
            KCDTYP  = NAIRCD

!*          3.2.2  CODAR REPORT

          ELSEIF(KCDSQNO.EQ.NCODARSQ)       THEN
            KCDTYP  = NCODAR

!*          3.2.3  COLBA REPORT

          ELSEIF(KCDSQNO.EQ.NCOLBASQ)       THEN
            KCDTYP  = NCOLBA

!*          3.2.4  AMDAR AIRCRAFT REPORT

          ELSEIF(KCDSQNO.EQ.NAMDARSQ)       THEN
            KCDTYP  = NAMDAR

!*          3.2.5  ACARS AIRCRAFT REPORT

          ELSEIF(KCDSQNO.EQ.NACARSSQ)       THEN
            KCDTYP  = NACARS

!*          3.2.6  SIMULATED AIREP REPORT

          ELSEIF(KCDSQNO.EQ.NSIMAISQ)       THEN
            KCDTYP  = NSIMAI

!*          3.2.9  UNKNOWN CMA CODE TYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN AIREP CMA CODE TYPE'',
     &       '' SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' CMA CODE TYPE SEQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          3.3    SATOB

        ELSEIF(KOTSQNO.EQ.NSATOBSQ)       THEN
          KOBTYP  = NSATOB

!*          3.3.1  SATOB REPORT

          IF(KCDSQNO.EQ.NSTBCDSQ)            THEN
            KCDTYP  = NSTBCD

!*          3.3.2  HIGH RES. VIS WIND SATOB REPORT

          ELSEIF(KCDSQNO.EQ.NSTB86SQ)            THEN
            KCDTYP  = NSTB86

!*          3.3.3  SST REPORT

          ELSEIF(KCDSQNO.EQ.NSSTSQ  )       THEN
            KCDTYP  = NSST

!*          3.3.4  AMV SATOB REPORT

          ELSEIF(KCDSQNO.EQ.NSTB87SQ)            THEN
            KCDTYP  = NSTB87

!*          3.3.9  UNKNOWN CMA CODE TYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN SATOB CMA CODE TYPE'',
     &       '' SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' CMA CODE TYPE SEQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          3.4    DRIBU

        ELSEIF(KOTSQNO.EQ.NDRIBUSQ)       THEN
          KOBTYP  = NDRIBU

!*          3.4.1  DRIBU REPORT

          IF(KCDSQNO.EQ.NDRBCDSQ)            THEN
            KCDTYP  = NDRBCD

!*          3.4.2  BATHY REPORT

          ELSEIF(KCDSQNO.EQ.NBATHYSQ)       THEN
            KCDTYP  = NBATHY

!*          3.4.3  TESAC REPORT

          ELSEIF(KCDSQNO.EQ.NTESACSQ)       THEN
            KCDTYP  = NTESAC

!*          3.4.4  ERS1 AS DRIBU

          ELSEIF(KCDSQNO.EQ.NDERS1SQ)       THEN
            KCDTYP  = NDERS1

!*          3.4.9  UNKNOWN CMA CODE TYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN DRIBU CMA CODE TYPE'',
     &       '' SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' CMA CODE TYPE SEQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          3.5    TEMP

        ELSEIF(KOTSQNO.EQ.NTEMPSQ )       THEN
          KOBTYP  = NTEMP

!*          3.5.1  LAND TEMP REPORT

          IF(KCDSQNO.EQ.NLDTCDSQ)            THEN
            KCDTYP  = NLDTCD

!*          3.5.2  TEMP SHIP REPORT

          ELSEIF(KCDSQNO.EQ.NSHTCDSQ)       THEN
            KCDTYP  = NSHTCD

!*          3.5.3  TEMP-DROP REPORT

          ELSEIF(KCDSQNO.EQ.NTDROPSQ)       THEN
            KCDTYP  = NTDROP

!*          3.5.4  ROCOB REPORT

          ELSEIF(KCDSQNO.EQ.NROCOBSQ)       THEN
            KCDTYP  = NROCOB

!*          3.5.5  ROCOB SHIP REPORT

          ELSEIF(KCDSQNO.EQ.NROCSHSQ)       THEN
            KCDTYP  = NROCSH

!*          3.5.6  MOBILE TEMP REPORT

          ELSEIF(KCDSQNO.EQ.NMBTMPSQ)       THEN
            KCDTYP  = NMBTMP

!*          3.5.7  SIMULATED TEMP STATION CODE TYPE

          ELSEIF(KCDSQNO.EQ.NSIMTESQ)       THEN
            KCDTYP  = NSIMTE

!*          3.5.9  UNKNOWN CMA CODE TYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN TEMP CMA CODE TYPE'',
     &       '' SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' CMA CODE TYPE SEQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          3.6    PILOT

        ELSEIF(KOTSQNO.EQ.NPILOTSQ)       THEN
          KOBTYP  = NPILOT

!*          3.6.1  LAND PILOT REPORT

          IF(KCDSQNO.EQ.NLDPCDSQ)            THEN
            KCDTYP  = NLDPCD

!*          3.6.2  SHIP PILOT REPORT

          ELSEIF(KCDSQNO.EQ.NSHPCDSQ)       THEN
            KCDTYP  = NSHPCD

!*          3.6.3  WIND PROFILERS

          ELSEIF(KCDSQNO.EQ.NWPPCDSQ)       THEN
            KCDTYP  = NWPPCD

!*          3.6.9  UNKNOWN CMA CODE TYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN PILOT CMA CODE TYPE'',
     &       '' SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' CMA CODE TYPE SEQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF  

!*          3.7    SATEM

        ELSEIF(KOTSQNO.EQ.NSATEMSQ)       THEN
          KOBTYP  = NSATEM

!*          3.7.1  SATEM REPORT

          IF(KCDSQNO.EQ.NSTMCDSQ)            THEN
            KCDTYP  = NSTMCD

!*          3.7.2  HIGH RESOLUTION SATTELITE REPORT

          ELSEIF(KCDSQNO.EQ.NSTOVSSQ)       THEN
            KCDTYP  = NSTOVS

!*          3.7.3  HIGH RESOLUTION SIMULATED DWL SATELLITE REPORT

          ELSEIF(KCDSQNO.EQ.NSTDWLSQ)       THEN
            KCDTYP  = NSTDWL

!*          3.7.4  HIGH RESOLUTION SIMULATED TOVS SATELLITE REPORT

          ELSEIF(KCDSQNO.EQ.NSTTOVSQ)       THEN
            KCDTYP  = NSTTOV

!*          3.7.5  GTS BUFR SATEM REPORT
!                  (250 KM TEMP AND HUM PROFILES)

          ELSEIF(KCDSQNO.EQ.NGTSTBSQ)       THEN
            KCDTYP  = NGTSTB

!*          3.7.6  GTS BUFR SATEM CLEAR RADIANCE REPORT

          ELSEIF(KCDSQNO.EQ.NGTST1SQ)       THEN
            KCDTYP  = NGTST1

!*          3.7.7  GTS BUFR SATEM RETR PROFILES AND
!                  CLEAR RADIANCES REPORT

          ELSEIF(KCDSQNO.EQ.NGTST2SQ)       THEN
            KCDTYP  = NGTST2

!*          3.7.8  HIGH RES 80 KM BUFR NON GTS SATEM RETR PROFILES

          ELSEIF(KCDSQNO.EQ.NGTHRBSQ)       THEN
            KCDTYP  = NGTHRB

!*          3.7.9  HIGH RES 80 KM BUFR NON GTS SATEM CLEAR
!                  RADIANCE REPORT

          ELSEIF(KCDSQNO.EQ.NGTHR1SQ)       THEN
            KCDTYP  = NGTHR1

!*          3.7.10 HIGH RES 80 KM BUFR NON GTS SATEM PROFILES AND
!                  CLEAR RADIANCE REPORT

          ELSEIF(KCDSQNO.EQ.NGTHR2SQ)       THEN
            KCDTYP  = NGTHR2

!*          3.7.11 SSMI/TRMM REPORT

          ELSEIF(KCDSQNO.EQ.NSSMISQ )       THEN
            KCDTYP  = NSSMI

!*          3.6.12 UNKNOWN CMA CODE TYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN SATEM CMA CODE TYPE'',
     &       '' SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' CMA CODE TYPE SEQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF  

!*          3.8    PAOB

        ELSEIF(KOTSQNO.EQ.NPAOBSQ )       THEN
          KOBTYP  = NPAOB

!*          3.8.1  PAOB REPORT

          IF(KCDSQNO.EQ.NPABCDSQ)            THEN
            KCDTYP  = NPABCD

!*          3.8.9  UNKNOWN CMA CODE TYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN PAOB CMA CODE TYPE'',
     &       '' SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' CMA CODE TYPE SEQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          3.9    SCATTEROMETER

        ELSEIF(KOTSQNO.EQ.NSCATTSQ)       THEN
          KOBTYP  = NSCATT

!*          3.9.1  SCATT. CODE TYPE 1

          IF(KCDSQNO.EQ.NSCAT1SQ)            THEN
            KCDTYP  = NSCAT1

!*          3.9.2  SCATT. CODE TYPE 2

          ELSEIF(KCDSQNO.EQ.NSCAT2SQ)            THEN
            KCDTYP  = NSCAT2

!*          3.9.3  SCATT. CODE TYPE 3

          ELSEIF(KCDSQNO.EQ.NSCAT3SQ)            THEN
            KCDTYP  = NSCAT3

!*          3.9.9  UNKNOWN CMA CODE TYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN SCATT. CMA CODE TYPE'',
     &       '' SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' CMA CODE TYPE SEQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          3.10   RAW RADIANCES

        ELSEIF(KOTSQNO.EQ.NRARADSQ)       THEN
          KOBTYP  = NRARAD

!*          3.10.1 RAW RADIANCES CODE 1

          IF(KCDSQNO.EQ.NRARA1SQ)            THEN
            KCDTYP  = NRARA1

!*          3.10.9 UNKNOWN CMA CODE TYPE SEQUENCE NUMBER

          ELSE
            WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
            WRITE(KOUT,'('' UNKNOWN RAW RAD. CMA CODE TYPE'',
     &       '' SEQUENCE NUMBER'')')
            WRITE(KOUT,'('' CMA CODE TYPE SEQ. NO.:'',I10)') KCDSQNO
            CALL ENDRUN
          ENDIF

!*          3.11   UNKNOWN CMA OBS. TYPE SEQUENCE NO.

        ELSE
          WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
          WRITE(KOUT,'('' UNKNOWN CMA OBS. TYPE'',
     &     '' SEQUENCE NUMBER'')')
          WRITE(KOUT,'('' CMA OBS. TYPE SEQ. NO.:'',I10)') KOTSQNO
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        5.       UNKNOWN MAPPING TYPE
!                 --------------------

      ELSE
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE CMOCTMAP'')')
        WRITE(KOUT,'('' UNKNOWN MAPPING TYPE'')')
        WRITE(KOUT,'('' MAPPING TYPE:'',A)') CDMAP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        6.       RETURN
!                 ------

      RETURN
      END SUBROUTINE CMOCTMAP
