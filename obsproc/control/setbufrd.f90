      SUBROUTINE SETBUFRD(KOUT)

!**** SUBROUTINE SETBUFRD - DEFINE EXPECTED EXPANDED BUFR FORMAT FOR
!                           DIFFERENT OBSERVATION TYPES AS WELL AS A
!                           NUMBER OF LOOKUP TABLES

!        D. VASILJEVIC     ECMWF     01/07/94

!     PURPOSE
!     -------

!        DEFINE THE EXPECTED EXPANDED BUFR FORMAT FOR DIFFERENT
!     OBSERVATION TYPES AS WELL AS A NUMBER OF LOOKUP TABLES

!**   INTERFACE
!     ---------


!        CALL SETBUFRD(KOUT)
!     WHERE:
!           KOUT = OUTPUT UNIT

!        SETBUFRD IS CALLED BY

!     METHOD
!     ------

!        EXPECTED EXPANDED BUFR FORMAT IS STORE IN ARRAYS CBNAMES,
!     CBUNITS AND NBDESCR.

!     EXTERNALS
!     ---------

!        ENDRUN        - ABORT
!        CALL SETBAIRE - BUFR AIREP DEFINITION
!        CALL SETBSATO - BUFR SATOB DEFINITION
!        CALL SETBSEAS - BUFR SEA SURFACE DEFINITION
!        CALL SETBLANS - BUFR LAND SURFACE DEFINITION
!        CALL SETBUPPA - BUFR UPPERAIR DEFINITION
!        CALL SETBSATS - BUFR SATELLITE SOUNDING DEFINITION
!        CALL SETBSCAT - BUFR SCAT. DEFINITION
!        CALL SETBSSMI - BUFR SSMI
!        CALL SETBPAOB - BUFR PAOB DEFINITION

!     MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMBUFR  , ONLY : NMXBOT   ,NMXBST   ,NMXBUEL  ,NBUFRLN  ,
     &            NBUFRQC  ,NBYEAPOS ,NBMONPOS ,NBDAYPOS ,NBHOUPOS ,
     &            NBMINPOS ,NBSECPOS ,NBLATPOS ,NBLONPOS ,NBALTPOS ,
     &            NBSIDPOS ,NBWBLPOS ,NBDRFPOS ,NBPAFPOS ,NBSDIPOS ,
     &            NBSSPPOS ,NBSATPOS ,NBUFRSL  ,NBMSLPOS ,NBREPPOS ,
     &            NBSNOPOS ,NBRAIPOS ,NBPREPOS ,NBRLPPOS ,NBPRTPOS ,
     &            NBHAIPOS ,NBWDIPOS ,NBWSPPOS ,NBTEMPOS ,NBDEWPOS ,
     &            NBPWCPOS ,NBRADPOS ,NBSG0POS ,NBRIAPOS ,NBRBAPOS ,
     &            NBNFPOS  ,NBMPCPOS ,NBSCDASP ,NBSCRASP ,NBSCNORS ,
     &            NBSCRASL ,NBSCRIAP ,NBSCRLAP ,NBSCRBSP ,NBSCRNFP ,
     &            NBSCRMPP ,NBSCESSP ,NBSCNOES ,NBSCESSL ,NBSCEWSP ,
     &            NBSCEWDP ,NBSCEUWP ,NBUWIPOS ,NBCHUPOS ,NBDPTPOS ,
     &            NBINSPOS ,NBTOVTSP ,NBTONOVS ,NBTOVTSL ,NBTPTPOS ,
     &            NBRPTPOS ,NBVTEPOS ,NBTOPWSP ,NBTONOWS ,NBTOPWSL ,
     &            NBTPWPOS ,NBRPWPOS ,NBPWPOS  ,NBTORASP ,NBTONORS ,
     &            NBTORASL ,NBEBTPOS ,NBCCMPOS ,NBSIPPOS ,NBSPTPOS ,
     &            NSCLINOP ,NPONOASP ,NTYOSURP
      USE COMBUFRN , ONLY : NBDESCR
      USE COMBUFRC , ONLY : CBNAMES  ,CBUNITS
      USE YOMNUMC  , ONLY : NMDI

#include "implic.h"
!*
!-----------------------------------------------------------------------

!        1.             PRESET
!                       ------


!*          1.1         LIST OF ACCEPTABLE BUFR EDITION NUMBERS

!     DO 1111 JSBE = 1 , JPBUFRE
!     NBUFRED(JSBE) = -1
!1111 CONTINUE

!*          1.1.2       ONLY BUFR EDITION 2 IS ACCEPTABLE

!     NBUFRED( 1) =  2

!*          1.2         LEN. OF EXPECTED BUFR STRING

      NBUFRSL = 156
      IF(NBUFRSL.GT.NMXBUEL)          THEN
        WRITE(KOUT,'(''0ERROR IN SUBROUTINE SETBUFRD'')')
        WRITE(KOUT,'('' MAX. NO. OF BUFR ELEMENTS'',
     &   '' IS SMALLER THEN LOCALLY DEFINED'')')
        WRITE(KOUT,'('' LOCALLY DEFINED NO.:'',I10)') NBUFRSL
        WRITE(KOUT,'('' MAX. NO. DEFINED  :'',I10)')  NMXBUEL
        CALL ENDRUN
      ENDIF

!*          1.3         SET:
!                       1. LENGTHS

      DO JOTSET = 1 , NMXBOT
        DO JSTSET = 1 , NMXBST
          NBUFRLN (JSTSET,JOTSET) = NMDI
          NBUFRQC (JSTSET,JOTSET) = NMDI
          NBYEAPOS(JSTSET,JOTSET) = NMDI
          NBMONPOS(JSTSET,JOTSET) = NMDI
          NBDAYPOS(JSTSET,JOTSET) = NMDI
          NBHOUPOS(JSTSET,JOTSET) = NMDI
          NBMINPOS(JSTSET,JOTSET) = NMDI
          NBSECPOS(JSTSET,JOTSET) = NMDI
          NBLATPOS(JSTSET,JOTSET) = NMDI
          NBLONPOS(JSTSET,JOTSET) = NMDI
          NBALTPOS(JSTSET,JOTSET) = NMDI
          NBSIDPOS(JSTSET,JOTSET) = NMDI
          NBWBLPOS(JSTSET,JOTSET) = NMDI
          NBDRFPOS(JSTSET,JOTSET) = NMDI
        ENDDO
      ENDDO

      DO JOTSET = 1 , NMXBOT
        DO JSTSET = 1 , NMXBST
          NBPREPOS(JSTSET,JOTSET) = NMDI
          NBMSLPOS(JSTSET,JOTSET) = NMDI
          NBRLPPOS(JSTSET,JOTSET) = NMDI
          NBPRTPOS(JSTSET,JOTSET) = NMDI
          NBHAIPOS(JSTSET,JOTSET) = NMDI
          NBWDIPOS(JSTSET,JOTSET) = NMDI
          NBWSPPOS(JSTSET,JOTSET) = NMDI
          NBTEMPOS(JSTSET,JOTSET) = NMDI
          NBDEWPOS(JSTSET,JOTSET) = NMDI
          NBPWCPOS(JSTSET,JOTSET) = NMDI
          NBRADPOS(JSTSET,JOTSET) = NMDI
          NBSG0POS(JSTSET,JOTSET) = NMDI
          NBRIAPOS(JSTSET,JOTSET) = NMDI
          NBRBAPOS(JSTSET,JOTSET) = NMDI
          NBNFPOS (JSTSET,JOTSET) = NMDI
          NBMPCPOS(JSTSET,JOTSET) = NMDI

          NBTORASP(JSTSET,JOTSET) = NMDI
          NBTONORS(JSTSET,JOTSET) = NMDI
          NBTORASL(JSTSET,JOTSET) = NMDI
          NBEBTPOS(JSTSET,JOTSET) = NMDI

          NSCLINOP(JSTSET,JOTSET) = NMDI
          NPONOASP(JSTSET,JOTSET) = NMDI
          NTYOSURP(JSTSET,JOTSET) = NMDI

        ENDDO
      ENDDO

      DO JSTSET = 1 , NMXBST
        NBPAFPOS(JSTSET       ) = NMDI
        NBSDIPOS(JSTSET       ) = NMDI
        NBSSPPOS(JSTSET       ) = NMDI
        NBSATPOS(JSTSET       ) = NMDI
        NBCHUPOS(JSTSET       ) = NMDI
        NBDPTPOS(JSTSET       ) = NMDI
        NBINSPOS(JSTSET       ) = NMDI
      ENDDO

      DO JSTSET = 1 , NMXBST
        NBREPPOS(JSTSET       ) = NMDI
        NBSNOPOS(JSTSET       ) = NMDI
        NBRAIPOS(JSTSET       ) = NMDI
      ENDDO

      DO JSTSET = 1 , NMXBST
        NBSCDASP(JSTSET       ) = NMDI
        NBSCRASP(JSTSET       ) = NMDI
        NBSCNORS(JSTSET       ) = NMDI
        NBSCRASL(JSTSET       ) = NMDI
        NBSCRIAP(JSTSET       ) = NMDI
        NBSCRLAP(JSTSET       ) = NMDI
        NBSCRBSP(JSTSET       ) = NMDI
        NBSCRNFP(JSTSET       ) = NMDI
        NBSCRMPP(JSTSET       ) = NMDI
        NBSCESSP(JSTSET       ) = NMDI
        NBSCNOES(JSTSET       ) = NMDI
        NBSCESSL(JSTSET       ) = NMDI
        NBSCEWSP(JSTSET       ) = NMDI
        NBSCEWDP(JSTSET       ) = NMDI
        NBSCEUWP(JSTSET       ) = NMDI
        NBUWIPOS(JSTSET       ) = NMDI
      ENDDO

      DO JSTSET = 1 , NMXBST
        NBTOVTSP(JSTSET       ) = NMDI
        NBTONOVS(JSTSET       ) = NMDI
        NBTOVTSL(JSTSET       ) = NMDI
        NBTPTPOS(JSTSET       ) = NMDI
        NBRPTPOS(JSTSET       ) = NMDI
        NBVTEPOS(JSTSET       ) = NMDI
        NBTOPWSP(JSTSET       ) = NMDI
        NBTONOWS(JSTSET       ) = NMDI
        NBTOPWSL(JSTSET       ) = NMDI
        NBTPWPOS(JSTSET       ) = NMDI
        NBRPWPOS(JSTSET       ) = NMDI
        NBPWPOS (JSTSET       ) = NMDI
      ENDDO

      DO JSTSET = 1 , NMXBST
        NBCCMPOS(JSTSET       ) = NMDI
        NBSIPPOS(JSTSET       ) = NMDI
        NBSPTPOS(JSTSET       ) = NMDI
      ENDDO

!-----------------------------------------------------------------------


!*          1.4         SET NAMES AND UNITS STRINGS TO EMPTY

      DO JOTSET = 1 , NMXBOT
        DO JSTSET = 1 , NMXBST
          DO JELSET = 1 , NMXBUEL
            CBNAMES(JELSET,JSTSET,JOTSET) = '  '
            CBUNITS(JELSET,JSTSET,JOTSET) = '  '
            NBDESCR(JELSET,JSTSET,JOTSET) = NMDI
          ENDDO
        ENDDO
      ENDDO
!*
!-----------------------------------------------------------------------

!        2.             DEFINE EXPANDED BUFR FORMAT FOR AIREPS
!                       --------------------------------------

      CALL SETBAIRE(KOUT)
!*
!-----------------------------------------------------------------------

!        3.             DEFINE EXPANDED BUFR FORMAT FOR UPPER-AIR SOUND.
!                       ------------------------------------------------

      CALL SETBUPPA(KOUT)
!*
!-----------------------------------------------------------------------

!        4.             DEFINE EXPANDED BUFR FORMAT FOR SATOBS
!                       --------------------------------------

      CALL SETBSATO(KOUT)
!*
!-----------------------------------------------------------------------

!        5.             DEFINE EXPANDED BUFR FORMAT FOR SEA SURFACE
!                       -------------------------------------------

      CALL SETBSEAS(KOUT)
!*
!-----------------------------------------------------------------------

!        6.             DEFINE EXPANDED BUFR FORMAT FOR LAND SURFACE
!                       -------------------------------------------

      CALL SETBLANS(KOUT)
!*
!-----------------------------------------------------------------------

!        7.             DEFINE EXPANDED BUFR FORMAT FOR SAT. SOUND.
!                       -------------------------------------------

      CALL SETBSATS(KOUT)
!*
!-----------------------------------------------------------------------

!        8.             DEFINE EXPANDED BUFR FORMAT FOR SCAT./SSMI
!                       -----------------------------------------------

      CALL SETBSCAT(KOUT)
      CALL SETBSSMI(KOUT)
!*
!-----------------------------------------------------------------------

!        9.             DEFINE EXPANDED BUFR FORMAT FOR NEW PAOBS
!                       -----------------------------------------

      CALL SETBPAOB(KOUT)
!*
!-----------------------------------------------------------------------

!        10.            SETUP DONE
!                       ----------

!     WRITE(KOUT,'(''0SUBROUTINE SETBUFRD; BUFR DESCRIPTIONS DONE'')')
!*
!-----------------------------------------------------------------------

!        11.            RETURN
!                       ------

      RETURN
      END SUBROUTINE SETBUFRD
