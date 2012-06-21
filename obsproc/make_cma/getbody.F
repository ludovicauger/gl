      SUBROUTINE GETBODY(KOBTYP ,KCDTYP ,KOTSQNO,KCDSQNO,
     &                   KBODYE ,PBODYE ,
     &                   KBODYFL,KBODYRL,KBODYTL,KBODYEL )  

!**** SUBROUTINE GETBODY - FILL UP CMA REPORT BODY ENTRY WITH DEFAULTS

!        D. VASILJEVIC     ECMWF     04/07/94

!     PURPOSE
!     -------

!        PRESET CMA REPORT BODY ENTRY DEFAULTS

!**   INTERFACE
!     ---------

!        CALL GETBODY(KOBTYP,KCDTYP,
!                     KBODYE,PBODYE,
!                     KBODYFL,KBODYRL,KBODYTL,KBODYEL)  
!     WHERE:
!           KOBTYP  = OBSERVATION TYPE IN QUESTION
!           KCDTYP  = OBSERVATION CODE TYPE IN QUESTION
!           KBODYE  = OBSERVATION BODY ENTRY ARRAY
!           PBODYE  = OBSERVATION BODY ENTRY ARRAY
!           KBODYFL = FIXED PART BODY ENTRY LEN.
!           KBODYRL = RUN DEPENDENT PART BODY ENTRY LEN.
!           KBODYTL = TYPE DEPENDENT PART BODY ENTRY LEN.
!           KBODYEL = OBSERVATION BODY ENTRY ARRAY LENGTH

!        GETBODY IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        ALL PARTS (FIXED, RUN AND OBSERVATION TYPE DEPENDENT OF A
!     BODY ENTRY ARE FILLED  WITH DEFAULTS.

!     EXTERNALS
!     ---------

!        GETBODYL - GET THE CMA REPORT BODY ENTRY LENGTH

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMCMA   , ONLY : NMXBEL   ,NODEPT   ,NRESUPD
      USE YOMGLP   , ONLY : LINCREM  ,LCANARI
      USE YOMNUMC  , ONLY : NMDI     ,RADIANS  ,RTT      ,R2ES     ,
     &            R3LES    ,R3IES    ,R4LES    ,R4IES    ,RTWAT    ,
     &            RTICE    ,RMDI     ,EPSMAC
      USE YOMCOCTP , ONLY : NSYNOP   ,NAIREP   ,NSATOB   ,NDRIBU   ,
     &            NTEMP    ,NPILOT   ,NSATEM   ,NGTHRB   ,NGTHR1   ,
     &            NGTHR2   ,NSSMI    ,NPAOB    ,NSCATT   ,NRARAD
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMVCO   ,NCMRDFL  ,NCMFLG   ,
     &            NCMDSTA  ,NCMDEV1  ,NCMDBLE  ,NCMESQN  ,NCMPPP   ,
     &            NCMPRL   ,NCMVAR   ,NCMOMN   ,NCMOMF   ,NCMFOE   ,
     &            NCMOER   ,NCMRER   ,NCMPER   ,NCMFGE   ,NCMFGC1  ,
     &            NCMFGC2  ,NCMIOM0  ,NCMIFC1  ,NCMIFC2  ,NCMIOMN  ,
     &            NCMIOMSN ,NCMRBVC  ,NCMRBPIO ,NCMRBOE  ,NCMDEV2  ,
     &            NCMSYPC  ,NCMTELID ,NCMTETII ,NCMTELTI ,NCMTELNI ,
     &            NCMPILID ,NCMPITII ,NCMPILTI ,NCMPILNI ,NCMTORB  ,
     &            NCM1DVC  ,NCMTORDE ,NCMSSRB  ,NCMS1DVC ,NCMSSRDE ,
     &            NCMSCBAA ,NCMSCBIA ,NCMSCKP  ,NCMSCIRF ,NCMSCIRS ,
     &            NCMSCDIS ,NCMSSCCF ,NCMSSCBW ,NCMSSANP
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      REAL
     & PBODYE(NMXBEL)

!-----------------------------------------------------------------------

      INTEGER
     & KBODYE(NMXBEL)

!-----------------------------------------------------------------------

#include "stmfun.h"

!        1.             PRESET
!                       ------

      IF(KBODYEL.GT.NMXBEL)      THEN
        WRITE(NOUT,'(''0ERROR IN SUBROTINE GETBODY'')')
        WRITE(NOUT,'('' BODY ENTRY LONGER THAN EXPECTED'')')
        WRITE(NOUT,'('' EXPECTED BODY ENTRY LEN.:'',I10)') NMXBEL
        WRITE(NOUT,'('' ACTUAL BODY ENTRY LEN.  :'',I10)') KBODYEL
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        2.             CMA REPORT BODY ENTRY (FIXED PART)
!                       ----------------------------------


!*          2.1         VARIBLE NUBMER

      KBODYE(NCMVNM ) = NMDI

!*          2.2         TYPE OF VERTICAL COORDINATE

      KBODYE(NCMVCO ) = NMDI

!*          2.3         VERTICAL COORDINATE REFERENCE 1

      PBODYE(NCMPPP ) = RMDI

!*          2.4         VERTICAL COORDINATE REFERENCE 2

      PBODYE(NCMPRL ) = RMDI

!*          2.5         OBSERVED VARIABLE

      PBODYE(NCMVAR ) = RMDI

!*          2.6         OBSERVED VALUE MINUS ANALYSED

      PBODYE(NCMOMN ) = RMDI

!*          2.7         OBSERVED VALUE MINUS FIRST GUESS

      PBODYE(NCMOMF ) = RMDI

!*          2.8         FINAL OBSERVATION ERROR

      PBODYE(NCMFOE ) = RMDI

!*          2.9         OBSERVATION ERROR

      PBODYE(NCMOER ) = RMDI

!*          2.10        REPRESENTATIVNESS ERROR

      PBODYE(NCMRER ) = RMDI

!*          2.11        PRESISTENCE ERROR

      PBODYE(NCMPER ) = RMDI

!*          2.12        FIRST GUESS ERROR

      PBODYE(NCMFGE ) = RMDI

!*          2.13        OBSERVATION (RDB) FLAGS

      KBODYE(NCMRDFL) = 0

!*          2.14        OBSERVATION (NON-RDB) FLAGS

      KBODYE(NCMFLG ) = 0

!*          2.15        OBSERVATION STATUS

      KBODYE(NCMDSTA) = 0

!*          2.16        OBSERVATION EVENTS (PART 1)

      KBODYE(NCMDEV1) = 0

!*          2.17        OBSERVATION BLACKLIST EVENTS

      KBODYE(NCMDBLE) = 0

!*          2.18        FIRST GUESS CHECK CONSTANT 1

      PBODYE(NCMFGC1) = RMDI

!*          2.19        FIRST GUESS CHECK CONSTANT 2

      PBODYE(NCMFGC2) = RMDI

!*          2.20  BODY ENTRY SEQUENCE NO.

      KBODYE(NCMESQN) = NMDI
!*
!-----------------------------------------------------------------------


!        3.             CMA REPORT BODY ENTRY (RUN DEPENDENT PART)
!                       ------------------------------------------

      IOFFSET = KBODYFL

!*          3.1         INCREMENTAL RUN

      IF(LINCREM)        THEN
        DO JUADD =  1,NRESUPD

!*          3.1.1       OBSERVED MINUS UPDATE U INITIAL VALUE

          PBODYE(IOFFSET+NCMIOM0(JUADD)) = RMDI

!*          3.1.2       OBSERVED MINUS UPDATE U HIGHER RES. VALUE

          PBODYE(IOFFSET+NCMIFC1(JUADD)) = RMDI

!*          3.1.3       OBSERVED MINUS UPDATE U LOWER RES. VALUE

          PBODYE(IOFFSET+NCMIFC2(JUADD)) = RMDI

!*          3.1.4       OBSERVED MINUS UPDATE U FINAL VALUE

          PBODYE(IOFFSET+NCMIOMN(JUADD)) = RMDI

!*          3.1.5       ADDITIONAL DEPARTURES

          DO JAD =  1,NODEPT
            PBODYE(IOFFSET+NCMIOMSN(JAD,JUADD)) = RMDI
          ENDDO
        ENDDO

!*          3.1.6       CANARI (FRANCH OI) CASE

        IF(LCANARI)             THEN
          KBODYE(IOFFSET+NCMRBVC            ) = NMDI

          PBODYE(IOFFSET+NCMRBPIO           ) = RMDI
          PBODYE(IOFFSET+NCMRBOE            ) = RMDI
        ENDIF

!*          3.2         NON-INCREMENTAL RUN

      ELSE

!*          3.2.1       ADDITIONAL DEPARTURES

        DO JAD =  1,NODEPT
          PBODYE(IOFFSET+NCMIOMSN(JAD,    1)) = RMDI
        ENDDO

!*          3.2.2       CANARI (FRANCH OI) CASE

        IF(LCANARI)             THEN
          KBODYE(IOFFSET+NCMRBVC            ) = NMDI

          PBODYE(IOFFSET+NCMRBPIO           ) = RMDI
          PBODYE(IOFFSET+NCMRBOE            ) = RMDI
        ENDIF
      ENDIF
!*
!-----------------------------------------------------------------------


!        4.             CMA REPORT BODY ENTRY (OBS. TYPE 
!                       --------------------------------
!                       DEPENDENT PART)
!                       ---------------

      IOFFSET = KBODYFL + KBODYRL

!*          4.0         COMMON PART

      IDEV2WR = NCMDEV2(KCDSQNO,KOTSQNO)
      KBODYE(IOFFSET+IDEV2WR) = 0

!*          4.1         SYNOP

      IF(KOBTYP.EQ.NSYNOP)            THEN

!*          4.1.1       PRESSURE CODE

        KBODYE(IOFFSET+NCMSYPC) = NMDI

!*          4.2         AIREP

      ELSEIF(KOBTYP.EQ.NAIREP)       THEN

!*          4.3         SATOB

      ELSEIF(KOBTYP.EQ.NSATOB)       THEN

!*          4.4         DRIBU

      ELSEIF(KOBTYP.EQ.NDRIBU)       THEN

!*          4.5         TEMP

      ELSEIF(KOBTYP.EQ.NTEMP )       THEN

!*          4.5.2       LEVEL ID

        KBODYE(IOFFSET+NCMTELID) = 0

!*          4.5.3       TIME INCREMENT

        PBODYE(IOFFSET+NCMTETII) = RMDI

!*          4.5.4       LAT. INCREMENT

        PBODYE(IOFFSET+NCMTELTI) = RMDI

!*          4.5.5       LON. INCREMENT

        PBODYE(IOFFSET+NCMTELNI) = RMDI

!*          4.6         PILOT

      ELSEIF(KOBTYP.EQ.NPILOT)       THEN

!*          4.6.2       LEVEL ID

        KBODYE(IOFFSET+NCMPILID) = 0

!*          4.6.3       TIME INCREMENT

        PBODYE(IOFFSET+NCMPITII) = RMDI

!*          4.6.4       LAT. INCREMENT

        PBODYE(IOFFSET+NCMPILTI) = RMDI

!*          4.6.5       LON. INCREMENT

        PBODYE(IOFFSET+NCMPILNI) = RMDI

!*          4.7         SATEM (RADIANCE/SSMI/TRMM)

      ELSEIF(KOBTYP.EQ.NSATEM)      THEN

!*          4.7.1       SATEM (TOVS RADIANCE)

        IF(KCDTYP.EQ.NGTHR2.OR.
     &   KCDTYP.EQ.NGTHR1    )       THEN

!*          4.7.1.1     RADIANCE BIAS

          PBODYE(IOFFSET+NCMTORB ) = RMDI

!*          4.7.1.2     1D VAR RADIANCE COST

          PBODYE(IOFFSET+NCM1DVC ) = RMDI

!*          4.7.1.3     RADIANCE DEPARTURE

          PBODYE(IOFFSET+NCMTORDE) = RMDI

!*          4.7.2       SATEM (LEVE-1C RADIANCE)

        ELSEIF(KCDTYP.EQ.NGTHRB)       THEN

!*          4.7.2.1     RADIANCE BIAS

          PBODYE(IOFFSET+NCMTORB ) = RMDI

!*          4.7.2.2     1D VAR RADIANCE COST

          PBODYE(IOFFSET+NCM1DVC ) = RMDI

!*          4.7.2.3     RADIANCE DEPARTURE

          PBODYE(IOFFSET+NCMTORDE) = RMDI

!*          4.7.3       SATEM (SSMI/TRMM)

        ELSEIF(KCDTYP.EQ.NSSMI   )   THEN

!*          4.7.3.1     RADIANCE BIAS

          PBODYE(IOFFSET+NCMSSRB ) = RMDI

!*          4.7.3.2     1D VAR RADIANCE COST

          PBODYE(IOFFSET+NCMS1DVC) = RMDI

!*          4.7.3.3     RADIANCE DEPARTURE

          PBODYE(IOFFSET+NCMSSRDE) = RMDI

!*          4.7.3.4     CHANNEL CENTRE FREQUENCY

          PBODYE(IOFFSET+NCMSSCCF) = RMDI

!*          4.7.3.5     CHANNEL BAND WIDTH

          PBODYE(IOFFSET+NCMSSCBW) = RMDI

!*          4.7.3.6     ANTENNA POLARISATION

          PBODYE(IOFFSET+NCMSSANP) = RMDI
        ENDIF

!*          4.8         PAOB

      ELSEIF(KOBTYP.EQ.NPAOB )       THEN

!*          4.8.2       NOTHING YET


!*          4.9         SCATTEROMETR

      ELSEIF(KOBTYP.EQ.NSCATT)       THEN

!*          4.9.2       BEAM AZIMUTH ANGLE

        PBODYE(IOFFSET+NCMSCBAA) = RMDI

!*          4.9.3       BEAM INCIDENCE ANGLE

        PBODYE(IOFFSET+NCMSCBIA) = RMDI

!*          4.9.4       Kp (INSTRUMENT NOISE)

        PBODYE(IOFFSET+NCMSCKP ) = RMDI

!*          4.9.5       INVERSION RESIDUAL OF FIRST SOLUTION

        PBODYE(IOFFSET+NCMSCIRF) = RMDI

!*          4.9.6       INVERSION RESIDUAL OF SECOND SOLUTION

        PBODYE(IOFFSET+NCMSCIRS) = RMDI

!*          4.9.7       DIRECTIONAL SKILL

        PBODYE(IOFFSET+NCMSCDIS) = RMDI

!*          4.10        RAW RADIANCE

      ELSEIF(KOBTYP.EQ.NRARAD)       THEN

!*          4.10.2       NOTHING YET


!*          4.11        UNKNOWN OBS. TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE GETBODY'')')
        WRITE(NOUT,'('' OBS. TYPE NOT KNOWN:'',I10)') KOBTYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        5.             RETURN
!                       ------

      RETURN
      END SUBROUTINE GETBODY
