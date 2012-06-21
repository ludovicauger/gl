      SUBROUTINE PRESPLIT(KREPUQN,KDATA,
     &                    KPLAT,KPLON,
     &                    KPYEAR,KPMON,KPDAY,KPHOUR,KPMIN,KPSEC,
     &                    KPSTID,KPSTID2,KSTY,
     &                    KSUPI,KSEC0I,KSEC1I,KSEC2I,KSEC3I,KSEC4I,KEYI, 
     &                    KSUPO,KSEC0O,KSEC1O,KSEC2O,KSEC3O,KSEC4O,KEYO, 
     &                    KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
     &                    KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
     &                    CDNAMES,KDIM1,KDIM2                          )

!**** SUBROUTINE PRESPLIT - CHECK COMPRESSED BUFR BEFORE SPLITTING IT
!                           INTO INDIVIDUAL REPORTS

!        D. VASILJEVIC   ECMWF     27/09/93

!     PURPOSE
!     -------

!        FORM INDIVIDUAL BUFR REPORTS FROM THOSE PARTS OF A COMPRESSED
!     REPORT WHICH LIE WITHIN THE CURRENT REGION

!**   INTERFACE
!     ---------

!        CALL PRESPLIT(KREPUQN,KDATA,
!                      KSUPI,KSEC0I,KSEC1I,KSEC2I,KSEC3I,KSEC4I,KEYI, 
!                      KSUPO,KSEC0O,KSEC1O,KSEC2O,KSEC3O,KSEC4O,KEYO, 
!                      KTDLSTI,KTDLENI,KTDEXPI,KTDEXLI,
!                      KTDLSTO,KTDLENO,KTDEXPO,KTDEXLO,
!                      CDNAMES,KDIM1,KDIM2                          )

!     WHERE:
!            KREPUQN = BUFR MESSAGE NO.
!            KDATA   =
!            KSUPI   = INPUT BUFR SUP. ARRAY
!            KSEC0I  = INPUT BUFR SECTION 0
!            KSEC1I  = INPUT BUFR SECTION 1
!            KSEC2I  = INPUT BUFR SECTION 2
!            KSEC3I  = INPUT BUFR SECTION 3
!            KSEC4I  = INPUT BUFR SECTION 4
!            KEYI    = INPUT BUFR KEY
!            KSUPO   = OUTPUT BUFR SUP. ARRAY
!            KSEC0O  = OUTPUT BUFR SECTION 0
!            KSEC1O  = OUTPUT BUFR SECTION 1
!            KSEC2O  = OUTPUT BUFR SECTION 2
!            KSEC3O  = OUTPUT BUFR SECTION 3
!            KSEC4O  = OUTPUT BUFR SECTION 4
!            KEYO    = OUTPUT BUFR KEY
!            KTDLSTI = INPUT NON EXPANDED DESCRIPTORS
!            KTDLENI = LEN. OF KTDLSTI
!            KTDEXPI = INPUT EXPANDED DESCRIPTORS
!            KTDEXLI = LEN. OF KTDEXPI
!            KTDLSTO = OUTPUT NON EXPANDED DESCRIPTORS
!            KTDLENO = LEN. OF KTDLSTO
!            KTDEXPO = OUTPUT EXPANDED DESCRIPTORS
!            KTDEXLO = LEN. OF KTDEXPO
!            CDNAMES = EXPANDED NAMES

!        PRESPLIT IS CALLED BY SUBROUTINES:

!     METHOD
!     ------

!        THE COMPRESSED REPORT IS CHECKED BEFRORE SPLITTING.

!     EXTERNALS
!     ---------

!        ENDRUN - ERROR EXIT ROUTINE

!-----------------------------------------------------------------------



      USE COMBUFR  , ONLY : NPSUP    ,NPSEC0   ,NPSEC1   ,NPSEC2   ,
     &            NPSEC3   ,NPSEC4   ,NPKEY    ,NPELEM   ,NPVALS
      USE COMSUP   , ONLY : NSP005   ,NSP006
      USE COMSEC1  , ONLY : NS1006   ,NS1007
      USE COMKEY   , ONLY : NKYTYP
      USE YOMNUMC  , ONLY : RADIANS  ,RTT      ,R2ES     ,R3LES    ,
     &            R3IES    ,R4LES    ,R4IES    ,RTWAT    ,RTICE    ,
     &            EPSMAC
      USE YOMBOCTP , ONLY : NBOTPAOB ,NBPAST01 ,NBOTSATS ,NBSSTHT4 ,
     &            NBSSTHT5 ,NBOTSATO ,NBOTERS1
      USE YOMIOD   , ONLY : NOUT

#include "implic.h"
      CHARACTER*(*)
     & CDNAMES (NPELEM )

!-----------------------------------------------------------------------

      CHARACTER*9
     & CLSTAT


!-----------------------------------------------------------------------

      INTEGER
     & KDATA  (NPELEM)

     & ,KSUPI  (NPSUP )   ,   KSEC0I (NPSEC0)    ,    KSEC1I (NPSEC1)
     & ,KSEC2I (NPSEC2)   ,   KSEC3I (NPSEC3)    ,    KSEC4I (NPSEC4)
     & ,KEYI   (NPKEY )

     & ,KSUPO  (NPSUP )   ,   KSEC0O (NPSEC0)    ,    KSEC1O (NPSEC1)
     & ,KSEC2O (NPSEC2)   ,   KSEC3O (NPSEC3)    ,    KSEC4O (NPSEC4)
     & ,KEYO   (NPKEY )

     & ,KTDLSTI(NPELEM)   ,   KTDEXPI(NPELEM)

     & ,KTDLSTO(NPELEM)   ,   KTDEXPO(NPELEM)

!-----------------------------------------------------------------------

#include "stmfun.h"
!*
!-----------------------------------------------------------------------

!        1.             PREPARE SPLIT OF COMPRESSED BUFR REPORT
!                       ---------------------------------------


!*          1.0          PREST

      DO JSET = 1 , NPELEM
        KDATA (JSET) = 0
      ENDDO

!*          1.1          EXPAND (SHOULD HAVE ALREADY BEEN DONE)


!*          1.2          CHECK FORMAT (SHOULD HAVE ALREADY BEEN DONE)


!*          1.3         CROSS-CHECKING DIMENSIONS

      IDIM2 = KSUPI(NSP006)
      IDIM1 = NPVALS/IDIM2
      IF(IDIM1.LT.KSUPI(NSP005).OR.
     &   IDIM1.NE.KDIM1       .OR.
     &   IDIM2.NE.KDIM2           )     THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRESPLIT'')')
        WRITE(NOUT,'('' COMPRESSED BUFR RECORD TOO BIG'')')
        WRITE(NOUT,'('' IDIM2    ='',I10)') IDIM2
        WRITE(NOUT,'('' IDIM1    ='',I10)') IDIM1
        WRITE(NOUT,'('' KDIM2    ='',I10)') KDIM2
        WRITE(NOUT,'('' KDIM1    ='',I10)') KDIM1
        WRITE(NOUT,'('' NPVALS   ='',I10)') NPVALS
        WRITE(NOUT,'('' NPELEM   ='',I10)') NPELEM
        WRITE(NOUT,'('' KSUPI(5) ='',I10)') KSUPI(NSP005)
        WRITE(NOUT,'('' KSUPI(6) ='',I10)') KSUPI(NSP006)
        WRITE(NOUT,'('' BUFR M.N.='',I10)') KREPUQN
        CALL ENDRUN
      ENDIF

      IF(KTDLENI.GT.NPELEM.OR.
     &   KTDEXLI.GT.NPELEM    ) THEN
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRESPLIT'')')
        WRITE(NOUT,'('' TOO MANY BUFR DESCRIPTORS'')')
        WRITE(NOUT,'('' NPELEM   ='',I10)') NPELEM
        WRITE(NOUT,'('' KTDLENI   ='',I10)') KTDLENI
        WRITE(NOUT,'('' KTDEXLI   ='',I10)') KTDEXLI
        WRITE(NOUT,'('' BUFR M.N.='',I10)') KREPUQN
        CALL ENDRUN
      ENDIF

!*          1.4         FIND THE POSITION OF LATITUDE, LONGITUDE,
!                       YEAR, MONTH, DAY, HOUR, MINUTE AND SECOND.
!                       (SECOND WILL BE MISSING FOR SOME OBSERVATION
!                       TYPES.)

      ITOTEL=8
      ITOTM1=7
      ICOUNT=0
      KPLAT =0
      KPLON =0
      KPYEAR=0
      KPMON =0
      KPDAY =0
      KPHOUR=0
      KPMIN =0
      KPSEC =0

      DO JM=1,KSUPI(NSP005)
        IF(CDNAMES(JM)(1:8).EQ.'LATITUDE') THEN
          KPLAT=JM
          ICOUNT=ICOUNT+1
        ELSEIF(CDNAMES(JM)(1:9).EQ.'LONGITUDE') THEN
          KPLON=JM
          ICOUNT=ICOUNT+1
        ELSEIF(CDNAMES(JM).EQ.'YEAR') THEN
          KPYEAR=JM
          ICOUNT=ICOUNT+1
        ELSEIF(CDNAMES(JM).EQ.'MONTH') THEN
          KPMON=JM
          ICOUNT=ICOUNT+1
        ELSEIF(CDNAMES(JM).EQ.'DAY') THEN
          KPDAY=JM
          ICOUNT=ICOUNT+1
        ELSEIF(CDNAMES(JM).EQ.'HOUR') THEN
          KPHOUR=JM
          ICOUNT=ICOUNT+1
        ELSEIF(CDNAMES(JM).EQ.'MINUTE') THEN
          KPMIN=JM
          ICOUNT=ICOUNT+1
        ELSEIF(CDNAMES(JM).EQ.'SECOND') THEN
          KPSEC=JM
          ICOUNT=ICOUNT+1
        ENDIF

        IF(ICOUNT.EQ.ITOTEL.OR.
     &   (ICOUNT.EQ. ITOTM1.AND.
     &   KPSEC .EQ.      0.AND.
     &   JM    .GE.KPMIN+1     ))                  GO TO 150
      ENDDO

      WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRESPLIT'')')
      WRITE(NOUT,'('' FOR BUFR M.N.='',I10)') KREPUQN
      WRITE(NOUT,'('' THE FOLLOWING BUFR DESCRIPTORS WERE NOT FOUND'')')
      IF(KPLAT .EQ.0)  WRITE(NOUT,'('' LATITUDE'')')
      IF(KPLON .EQ.0)  WRITE(NOUT,'('' LONGITUDE'')')
      IF(KPYEAR.EQ.0)  WRITE(NOUT,'('' YEAR'')')
      IF(KPMON .EQ.0)  WRITE(NOUT,'('' MONTH'')')
      IF(KPDAY .EQ.0)  WRITE(NOUT,'('' DAY'')')
      IF(KPHOUR.EQ.0)  WRITE(NOUT,'('' HOUR'')')
      IF(KPMIN .EQ.0)  WRITE(NOUT,'('' MINUTE'')')
      CALL ENDRUN

!*          1.5         FIND THE POSITION AND FORM OF THE STATION
!                       IDENTIFIER. ITS BUFR DESCRIPTOR IS CLASS 01
!                       (SEE WMO MANUAL ON CODES, VOL I, PART B). WMO
!                       BLOCK NO./STATION NO. COMES AS 2 ELEMENTS, PAOBS
!                       HAVE NO IDENTIFIER, ALL OTHER OBSERVATIONS HAVE
!                       1 IDENTIFIER.

 150  CONTINUE
      KPSTID =0
      KPSTID2=0
      KSTY   =0
      IF(KSEC1I(NS1006).EQ.NBOTPAOB.AND.KSEC1I(NS1007).EQ.NBPAST01) THEN
        CLSTAT='PAOB     '

!*          1.5.1       SPECIAL CASE FOR ATOVS
!
      ELSE IF(KSEC1I(NS1006).EQ.NBOTSATS      .AND.
     &        (KSEC1I(NS1007).EQ.NBSSTHT4.OR.
     &         KSEC1I(NS1007).EQ.NBSSTHT5    )     ) THEN
        DO JM=1,KTDEXLI
          ISTX=MOD(KTDEXPI(JM)/1000,100)
          IF(KTDEXPI(JM).EQ.1007) THEN
            KPSTID=JM
            GOTO 160
          ENDIF
        ENDDO
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRESPLIT'')')
        WRITE(NOUT,'('' STATION IDENTIFIER NOT FOUND'')')
        WRITE(NOUT,'('' FOR BUFR M.N.='',I10)') KREPUQN
        CALL ENDRUN
      ELSE
        DO JM=1,KTDEXLI
          ISTX=MOD(KTDEXPI(JM)/1000,100)
          IF(ISTX.EQ.1) THEN
            KPSTID=JM
            KSTY=MOD(KTDEXPI(JM),1000)
            IF(KSTY.EQ.1) THEN
              IF(MOD(KTDEXPI(JM+1),1000).EQ.2) THEN
                KPSTID2=JM+1
              ELSE
                WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRESPLIT'')')
                WRITE(NOUT,'('' WMO BLOCK NUMBER NOT FOLLOWED BY'',
     &           '' REGION NUMBER'')')
                WRITE(NOUT,'('' FOR BUFR M.N.='',I10)') KREPUQN
                CALL ENDRUN
              ENDIF
            ENDIF
            GOTO 160
          ENDIF
        ENDDO

        WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRESPLIT'')')
        WRITE(NOUT,'('' STATION IDENTIFIER NOT FOUND'')')
        WRITE(NOUT,'('' FOR BUFR M.N.='',I10)') KREPUQN
        CALL ENDRUN
      ENDIF

!*          1.6         MAKE SURE THAT SATELLITES HAVE
!                       'SATELLITE IDENTIFIER', CODE 0 01 007

!                       OBS. TYPE IS CHECKED ON THE VALUE IN THE
!                       KEY ARRAY AND THESE NOS. ARE NOT THE SAME AS
!                       THOSE IS SECTION 1. OBS. TYPE NO. IN THE
!                       KEY ARE NOT DEFINED IN THE SETUP YET, HENCE
!                       HARDCODED

 160  CONTINUE
      IF(KSEC1I(NS1006).EQ.NBOTSATS.OR.
     &   KSEC1I(NS1006).EQ.NBOTSATO.OR.
     &   KSEC1I(NS1006).EQ.NBOTERS1          )      THEN
        IF(KTDEXPI(KPSTID).NE.001007)    THEN
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE PRESPLIT'')')
          WRITE(NOUT,'('' INVALID STATION ID FOR SATELLITE'')')
          WRITE(NOUT,'('' FOR BUFR M.N.='',I10)') KREPUQN
          WRITE(NOUT,'('' KTDEXPI(KPSTID)='',I10)') KTDEXPI(KPSTID)
          CALL ENDRUN
        ENDIF
      ENDIF

!*          1.7         COPY ORIGINAL VALUES OF
!                       1. SUPPLEMENTARY ARRAY
!                       2. SECTION 0
!                       3. SECTION 1
!                       4. SECTION 2
!                       5. SECTION 3
!                       6. SECTION 4
!                       7. KEY
!                       8. UNEXPANDED DESCRIPTOR LIST
!                       9. EXPANDED DESCRIPTOR LIST

      DO JS  = 1 , NPSUP
        KSUPO  (JS ) = KSUPI  (JS )
      ENDDO

      DO JC0 = 1 , NPSEC0
        KSEC0O (JC0) = KSEC0I (JC0)
      ENDDO

      DO JC1 = 1 , NPSEC1
        KSEC1O (JC1) = KSEC1I (JC1)
      ENDDO

      DO JC2 = 1 , NPSEC2
        KSEC2O (JC2) = KSEC2I (JC2)
      ENDDO

      DO JC3 = 1 , NPSEC3
        KSEC3O (JC3) = KSEC3I (JC3)
      ENDDO

      DO JC4 = 1 , NPSEC4
        KSEC4O (JC4) = KSEC4I (JC4)
      ENDDO

      DO JK  = 1 , NPKEY
        KEYO   (JK ) = KEYI   (JK )
      ENDDO

      KTDLENO = KTDLENI
      DO JUE = 1 , KTDLENI
        KTDLSTO(JUE) = KTDLSTI(JUE)
      ENDDO

      KTDEXLO = KTDEXLI
      DO JE  = 1 , KTDEXLI
        KTDEXPO(JE ) = KTDEXPI(JE )
      ENDDO
!*
!-----------------------------------------------------------------------

!        2.             RETURN
!                       ------

      RETURN
      END SUBROUTINE PRESPLIT
