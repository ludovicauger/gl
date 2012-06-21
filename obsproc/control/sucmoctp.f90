      SUBROUTINE SUCMOCTP(KOUT)

!**** SUBROUTINE SUCMOCTP - CMA OBSERVATION AND CODE TYPE

!        D. VASILJEVIC    ECMWF    01/09/1994

!**   PURPOSE
!     -------

!        SET CMA OBSERVATION AND CODE TYPES

!**   INTERFACE
!     ---------

!        CALL SUCMOCTP(KOUT)
!     WHERE:
!            KOUT = OUTPUT UNIT

!        SUCMOCTP IS CALLED BY

!**   METHOD
!     ------

!        CMA OBS. AND CODE TYPES ARE DEFINED.

!**   EXTERNALS
!     ---------

!        NONE

!**   MODIFICATIONS
!     -------------
!     10-9-1998 : JN Thepaut : initialisation of the french SYNOR

!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXOTP   ,NMXOCT
      USE YOMCOCTP , ONLY : NOOBST   ,NOCODT   ,NSYNOP   ,NSYNOPSQ ,
     &            NSYNCT   ,NSRSCD   ,NSRSCDSQ ,NATSCD   ,NATSCDSQ ,
     &            NSHSCD   ,NSHSCDSQ ,NABSCD   ,NABSCDSQ ,NSHRED   ,
     &            NSHREDSQ ,NATSHS   ,NATSHSSQ ,NAIREP   ,NAIREPSQ ,
     &            NAIRCT   ,NAIRCD   ,NAIRCDSQ ,NCODAR   ,NCODARSQ ,
     &            NCOLBA   ,NCOLBASQ ,NAMDAR   ,NAMDARSQ ,NACARS   ,
     &            NACARSSQ ,NSIMAI   ,NSIMAISQ ,NSATOB   ,NSATOBSQ ,
     &            NSABCT   ,NSTBCD   ,NSTBCDSQ ,NSTB86   ,NSTB86SQ ,
     &            NSTB87   ,NSTB87SQ ,NSYRCD   ,NSYRCDSQ ,
     &            NSST     ,NSSTSQ   ,NDRIBU   ,NDRIBUSQ ,NDRICT   ,
     &            NDRBCD   ,NDRBCDSQ ,NBATHY   ,NBATHYSQ ,NTESAC   ,
     &            NTESACSQ ,NDERS1   ,NDERS1SQ ,NTEMP    ,NTEMPSQ  ,
     &            NTEMCT   ,NLDTCD   ,NLDTCDSQ ,NSHTCD   ,NSHTCDSQ ,
     &            NTDROP   ,NTDROPSQ ,NROCOB   ,NROCOBSQ ,NROCSH   ,
     &            NROCSHSQ ,NMBTMP   ,NMBTMPSQ ,NSIMTE   ,NSIMTESQ ,
     &            NPILOT   ,NPILOTSQ ,NPILCT   ,NLDPCD   ,NLDPCDSQ ,
     &            NSHPCD   ,NSHPCDSQ ,NWPPCD   ,NWPPCDSQ ,NSATEM   ,
     &            NSATEMSQ ,NSAMCT   ,NSTMCD   ,NSTMCDSQ ,NSTOVS   ,
     &            NSTOVSSQ ,NSTDWL   ,NSTDWLSQ ,NSTTOV   ,NSTTOVSQ ,
     &            NGTSTB   ,NGTSTBSQ ,NGTST1   ,NGTST1SQ ,NGTST2
      USE YOMCOCTP , ONLY :
     &            NGTST2SQ ,NGTHRB   ,NGTHRBSQ ,NGTHR1   ,NGTHR1SQ ,
     &            NGTHR2   ,NGTHR2SQ ,NSSMI    ,NSSMISQ  ,NPAOB    ,
     &            NPAOBSQ  ,NPAOCT   ,NPABCD   ,NPABCDSQ ,NSCATT   ,
     &            NSCATTSQ ,NSCACT   ,NSCAT1   ,NSCAT1SQ ,NSCAT2   ,
     &            NSCAT2SQ ,NSCAT3   ,NSCAT3SQ ,NRARAD   ,NRARADSQ ,
     &            NRARCT   ,NRARA1   ,NRARA1SQ

#include "implic.h"
!*

!        1.        CMA OBSERVATION AND CODE TYPES AND ASSOCIATED
!                  ---------------------------------------------
!                  SEQUENCE NO.
!                  ------------


!*          0.1    PRESET


!*          0.1.1  NO. OF CMA OBS. TYPES

      NOOBST   =  10
      IF(NOOBST.GT.NMXOTP)           THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE SUCMOCTP'')')
        WRITE(KOUT,'('' NO. OF CMA OBS. TYPES TOO LARGE'')')
        WRITE(KOUT,'('' NO. OF CMA OBS. TYPES    :'',I10)') NOOBST
        WRITE(KOUT,'('' MAX NO. OF CMA OBS. TYPES:'',I10)') NMXOTP
        CALL ENDRUN
      ENDIF

!*          0.1.2  NO. OF CMA OBS. CODE TYPES

      NOCODT   =  11
      IF(NOCODT.GT.NMXOCT)           THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE SUCMOCTP'')')
        WRITE(KOUT,'('' NO. OF CMA CODE TYPES TOO LARGE'')')
        WRITE(KOUT,'('' NO. OF CMA CODE TYPES    :'',I10)') NOCODT
        WRITE(KOUT,'('' MAX NO. OF CMA CODE TYPES:'',I10)') NMXOCT
        CALL ENDRUN
      ENDIF

!*          1.1    SYNOP

      NSYNOP   =   1
      NSYNOPSQ =   1
      NSYNCT   =   7

!*          1.1.1  SYNOP LAND REPORT

      NSRSCD   =  11
      NSRSCDSQ =   1

!*          1.1.2  SYNOP LAND AUTOMATIC REPORT

      NATSCD   =  14
      NATSCDSQ =   2

!*          1.1.3  SYNOP-SHIP REPORT

      NSHSCD   =  21
      NSHSCDSQ =   3

!*          1.1.4  SYNOP-SHIP ABBREVIATED REPORT

      NABSCD   =  22
      NABSCDSQ =   4

!*          1.1.5  SYNOP SHRED REPORT

      NSHRED   =  23
      NSHREDSQ =   5

!*          1.1.6  SYNOP AUTOMATIC SHIP REPORT

      NATSHS   =  24
      NATSHSSQ =   6

!*          1.1.7  FRENCH SYNOP AUTOMATIC LAND REPORT

      NSYRCD   =  15
      NSYRCDSQ =  7

!*          1.2    AIREP

      NAIREP   =   2
      NAIREPSQ =   2
      NAIRCT   =   6

!*          1.2.1  AIRCRAFT REPORT

      NAIRCD   = 141
      NAIRCDSQ =   1

!*          1.2.2  CODAR REPORT

      NCODAR   =  41
      NCODARSQ =   2

!*          1.2.3  COLBA REPORT

      NCOLBA   = 241
      NCOLBASQ =   3

!*          1.2.4  AMDAR AIRCRAFT REPORT

      NAMDAR   = 144
      NAMDARSQ =   4

!*          1.2.5  ACARS AIRCRAFT REPORT

      NACARS   = 145
      NACARSSQ =   5

!*          1.2.6  SIMULATED AIREP REPORT

      NSIMAI   = 142
      NSIMAISQ =   6

!*          1.3    SATOB

      NSATOB   =   3
      NSATOBSQ =   3
      NSABCT   =   4

!*          1.3.1  SATOB REPORT

      NSTBCD   =  88
      NSTBCDSQ =   1

!*          1.3.2  HIGH RES. VIS WIND SATOB REPORT

      NSTB86   =  89
      NSTB86SQ =   2

!*          1.3.3  SST REPORT

      NSST     = 188
      NSSTSQ   =   3

!*          1.3.4  AMV SATOB REPORT

      NSTB87   =  90
      NSTB87SQ =   4

!*          1.4    DRIBU

      NDRIBU   =   4
      NDRIBUSQ =   4
      NDRICT   =   4

!*          1.4.1  DRIBU REPORT

      NDRBCD   = 165
      NDRBCDSQ =   1

!*          1.4.2  BATHY REPORT

      NBATHY   =  63
      NBATHYSQ =   2

!*          1.4.3  TESAC REPORT

      NTESAC   =  64
      NTESACSQ =   3

!*          1.4.4  ERS1 AS DRIBU

      NDERS1   = 160
      NDERS1SQ =   4

!*          1.5    TEMP

      NTEMP    =   5
      NTEMPSQ  =   5
      NTEMCT   =   7

!*          1.5.1  LAND TEMP REPORT

      NLDTCD   =  35
      NLDTCDSQ =   1

!*          1.5.2  TEMP SHIP REPORT

      NSHTCD   =  36
      NSHTCDSQ =   2

!*          1.5.3  TEMP-DROP REPORT

      NTDROP   = 135
      NTDROPSQ =   3

!*          1.5.4  ROCOB REPORT

      NROCOB   =  39
      NROCOBSQ =   4

!*          1.5.5  ROCOB SHIP REPORT

      NROCSH   =  40
      NROCSHSQ =   5

!*          1.5.6  MOBILE TEMP REPORT

      NMBTMP   =  37
      NMBTMPSQ =   6

!*          1.5.7  SIMULATED TEMP STATION CODE TYPE

      NSIMTE   = 137
      NSIMTESQ =   7

!*          1.6    PILOT

      NPILOT   =   6
      NPILOTSQ =   6
      NPILCT   =   3

!*          1.6.1  LAND PILOT REPORT

      NLDPCD   =  32
      NLDPCDSQ =   1

!*          1.6.2  SHIP PILOT REPORT

      NSHPCD   =  33
      NSHPCDSQ =   2

!*          1.6.3  WIND PROFILERS

      NWPPCD   =  34
      NWPPCDSQ =   3

!*          1.7    SATEM

      NSATEM   =   7
      NSATEMSQ =   7
      NSAMCT   =  11

!*          1.7.1  SATEM REPORT

      NSTMCD   =  86
      NSTMCDSQ =   1

!*          1.7.2  HIGH RESOLUTION SATTELITE REPORT

      NSTOVS   = 186
      NSTOVSSQ =   2

!*          1.7.3  HIGH RESOLUTION SIMULATED DWL SATELLITE REPORT

      NSTDWL   = 185
      NSTDWLSQ =   3

!*          1.7.4  HIGH RESOLUTION SIMULATED TOVS SATELLITE REPORT

      NSTTOV   = 184
      NSTTOVSQ =   4

!*          1.7.5  GTS BUFR SATEM REPORT
!                  (250 KM TEMP AND HUM PROFILES)

      NGTSTB   = 200
      NGTSTBSQ =   5

!*          1.7.6  GTS BUFR SATEM CLEAR RADIANCE REPORT

      NGTST1   = 201
      NGTST1SQ =   6

!*          1.7.7  GTS BUFR SATEM RETR PROFILES AND
!                  CLEAR RADIANCES REPORT

      NGTST2   = 202
      NGTST2SQ =   7

!*          1.7.8  HIGH RES 80 KM BUFR NON GTS SATEM RETR PROFILES

      NGTHRB   = 210
      NGTHRBSQ =   8

!*          1.7.9  HIGH RES 80 KM BUFR NON GTS SATEM CLEAR
!                  RADIANCE REPORT

      NGTHR1   = 211
      NGTHR1SQ =   9

!*          1.7.10 HIGH RES 80 KM BUFR NON GTS SATEM PROFILES AND
!                  CLEAR RADIANCE REPORT

      NGTHR2   = 212
      NGTHR2SQ =  10

!*          1.7.11 SSMI/TRMM REPORT

      NSSMI    = 215
      NSSMISQ  =  11

!*          1.8    PAOB

      NPAOB    =   8
      NPAOBSQ  =   8
      NPAOCT   =   1

!*          1.8.1  PAOB REPORT

      NPABCD   = 180
      NPABCDSQ =   1

!*          1.9    SCATTEROMETAR

      NSCATT   =   9
      NSCATTSQ =   9
      NSCACT   =   3

!*          1.9.1  SCATTEROMETAR 1

      NSCAT1   =   8
      NSCAT1SQ =   1

!*          1.9.2  SCATTEROMETAR 2

      NSCAT2   = 122
      NSCAT2SQ =   2

!*          1.9.3  SCATTEROMETAR 3

      NSCAT3   = 210
      NSCAT3SQ =   3

!*          1.10   RAW RADIANCES

      NRARAD   =  10
      NRARADSQ =  10
      NRARCT   =   1

!*          1.10.1 RAW RADIANCES 1

      NRARA1   =   1
      NRARA1SQ =   1
!*
!-----------------------------------------------------------------------

!        2.       SETUP DONE
!                 ----------

!     WRITE(KOUT,'(''0CMA OBS./CODE TYPES SETUP'')')
!*
!-----------------------------------------------------------------------

!        3.       RETURN
!                 ------

      RETURN
      END SUBROUTINE SUCMOCTP
