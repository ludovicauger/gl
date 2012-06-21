       SUBROUTINE PAXDTF(IRET,TIX,NTIXDM,NOTIX)
 
***   PAXDTF  - SET UP DATE/TIME AXIS SYSTEMS (FOR NEW STYLE )
*
*        FUNCTION: TO SET UP A DATE/TIME AXIS BASED ON THE AXIS MIN
*                  AND MAX VALUES .THESE VALUES HAVE BEEN VALIDATED
*                  AND STORED AS MAGICS PARAMETERS.
*
*       INPUTS
*           TIX   ARRAY WITH TICK POSITIONS
*           NTIXDM DIMENSION OF TIX
*           NOTIX NUMBER OF TICKS
*           FROM MAGICS PARAMETERS
*
*       OUTPUTS
*           DATE/TIME AXIS DRAWN
*
*
*      CALLS
*        PENQR  - ]
*        PENQC  - ]  MAGICS ENQUIRY ROUTINES
*        PENQI  - ]
*        PAXTIX
*        PAXLIN
*        PAXDLB
*
*        PERRH2 -    MAGICS ERROR HANDLER
*
*      CALLED BY
*        PAXIS
*
*      MAGICS PARAMETERS
*        $SUBPAGE_X_LENGTH
*        $SUBPAGE_Y_LENGTH
*        $SUBPAGE_X_POSITION
*        $SUBPAGE_Y_POSITION
*        $PAGE_Y_POSITION
*        AXIS_ORIENTATION
*
**       PROGRAMMER : P O 'SULLIVAN
**          OCTOBER 1998 (FROM PAXDTE)
**
**       MODIFIED:  P O'SULLIVAN (DATE on Y axis)
**
*include <pcomv.h>
*
       CHARACTER*3 LINE,MINTIX,TITLE,TIPTIT,GRID
       CHARACTER TICPOS*13,ORIENT*10,STYL*10,LBLTYP*20,DMON*9,EMON*1
       CHARACTER*32 COL
       CHARACTER*3 HOLAB,MONLAB,YRSLAB,PIDON,TICLAB,TICFIR,TICLAS
       CHARACTER*6 DAYLAB,DUNITS,MONFOR
       CHARACTER*5 DAYCOM,MONCOM       
       CHARACTER*4 MYEAR
       CHARACTER*12 CBNUM,MANUM,AXPOS,CTEMP
       CHARACTER*30 CMIND,CMAXD
       CHARACTER CTEMP1*3,CDNUM*2,CANUM*2,CDYNUM*2,CMON*3
       DIMENSION TIX(NTIXDM),AMMON(12),MYEAR(100),CBNUM(400),XLABL(400)
       DIMENSION CDNUM(24),CANUM(400),CDYNUM(31),CMON(12),MANUM(400)
       DIMENSION JNEWDY(400),JNEWMN(400),JNEWYR(400),DMON(12),EMON(12)
       LOGICAL PIFSET
       DATA CDNUM/'01','02','03','04','05','06','07','08','09',
     X'10','11','12','13','14','15','16','17','18','19',
     X'20','21','22','23','00'/
       DATA CDYNUM/'1 ','2 ','3 ','4 ','5 ','6 ','7 ','8 ','9 ',
     X'10','11','12','13','14','15','16','17','18','19',
     X'20','21','22','23','24','25','26','27','28','29','30','31'/
       DATA CMON/'JAN','FEB','MAR','APR','MAY','JUN','JUL','AUG','SEP',
     X'OCT','NOV','DEC'/
       DATA EMON/'J','F','M','A','M','J','J','A','S',
     X'O','N','D'/
       DATA DMON/'JANUARY','FEBRUARY','MARCH','APRIL','MAY',
     X           'JUNE','JULY','AUGUST','SEPTEMBER',
     X'OCTOBER','NOVEMBER','DECEMBER'/
       DATA AMMON/31.,28.,31.,30.,31.,30.,31.,31.,30.,31.,30.,31./
       EPSS=0.00005
       EPSSS=0.0000005
       CALL PSAVR('$AXIS_MAXIMUM_OFFSET',0.0)
*
*      GET MAGICS PARAMETERS
*      ---------------------
       CALL PENQI('$AXIS_DATE_FORMAT',IDATXX)
       CALL PENQR('AXIS_MIN_VALUE',AXMIN)
       CALL PENQR('AXIS_MAX_VALUE',AXMAX)
       CALL PENQC('AXIS_TICK_LABEL_TYPE',LBLTYP)
       CALL PENQC('AXIS_TICK_LABEL_FIRST',TICFIR)
       CALL PENQC('AXIS_TICK_LABEL_LAST',TICLAS)
       CALL PENQC('AXIS_TICK_LABEL',TICLAB)
       CALL PENQC('AXIS_TICK_LABEL_POSITION',TICPOS)
       CALL PENQC('AXIS_ORIENTATION',ORIENT)          
       CALL PENQC('AXIS_LINE',LINE)
       CALL PENQC('AXIS_MINOR_TICK',MINTIX)
       CALL PENQC('AXIS_TITLE',TITLE)
       CALL PENQC('AXIS_TIP_TITLE',TIPTIT)
       CALL PENQC('AXIS_GRID',GRID)
       CALL PENQC('AXIS_HOURS_LABEL',HOLAB)
       CALL PENQC('AXIS_DAYS_LABEL',DAYLAB)
       CALL PENQC('AXIS_DAYS_LABEL_COMPOSITION',DAYCOM)
       IF(ORIENT.EQ.'VERTICAL')THEN
          CALL PSAVC('AXIS_DAYS_LABEL_COMPOSITION','ONE')
       ENDIF
       CALL PENQC('AXIS_MONTHS_LABEL_COMPOSITION',MONCOM)
       CALL PENQC('AXIS_MONTHS_LABEL',MONLAB)
       CALL PENQC('AXIS_YEARS_LABEL',YRSLAB)
       CALL PENQC('AXIS_POSITION',AXPOS)
       CALL PENQR('AXIS_TICK_LABEL_HEIGHT',ATLABH)
       CALL PENQR('AXIS_HOURS_LABEL_HEIGHT',HLABH)
       CALL PENQR('AXIS_DAYS_LABEL_HEIGHT',DLABH)
       CALL PENQR('AXIS_MONTHS_LABEL_HEIGHT',HMLABH)
       CALL PENQR('AXIS_YEARS_LABEL_HEIGHT',YRLABH)
       CALL PENQC('AXIS_DATE_TYPE',DUNITS)
       CALL PENQC('AXIS_DATE_MIN_VALUE',CMIND)
       CALL PENQC('AXIS_DATE_MAX_VALUE',CMAXD)
       IERR=0
*
*      EXTRACT YEAR, MONTH, DAY, HOUR, SECONDS FROM MIN DATE
*      -----------------------------------------------------
       CALL PEXTDT(CMIND,IYMIN,IMMIN,IDMIN,IHRMIN,ISCMIN,IERR)
       IF(IERR.GT.0.AND.IERR.LT.4)THEN
          IF(IERR.EQ.1)THEN
             CALL PERRH2(4121,'AXIS DATE INCORRECT - YEAR',
     X       'AXIS_DATE_MIN_VALUE','SERIOUS','PAXDTF',IDUMRT)
          ELSE IF(IERR.EQ.2)THEN
             CALL PERRH2(4121,'AXIS DATE INCORRECT - MONTH',
     X            'AXIS_DATE_MIN_VALUE','SERIOUS','PAXDTF',IDUMRT)
          ELSE IF(IERR.EQ.3)THEN
             CALL PERRH2(4121,'AXIS DATE INCORRECT - DAY',
     X            'AXIS_DATE_MIN_VALUE','SERIOUS','PAXDTF',IDUMRT)
          ENDIF
          RETURN
       ENDIF
*
*      EXTRACT YEAR, MONTH, DAY, HOUR, SECONDS FROM MAX DATE
*      -----------------------------------------------------
       CALL PEXTDT(CMAXD,IYMAX,IMMAX,IDMAX,IHRMAX,ISCMAX,IERR)
       IF(IERR.GT.0.AND.IERR.LT.4)THEN
          IF(IERR.EQ.1)THEN
             CALL PERRH2(4121,'AXIS DATE INCORRECT - YEAR',
     X            'AXIS_MAX_VALUE','SERIOUS','PAXDTF',IDUMRT)
          ELSE IF(IERR.EQ.2)THEN
             CALL PERRH2(4121,'AXIS DATE INCORRECT - MONTH',
     X            'AXIS_MAX_VALUE','SERIOUS','PAXDTF',IDUMRT)
          ELSE IF(IERR.EQ.3)THEN
             CALL PERRH2(4121,'AXIS DATE INCORRECT - DAY',
     X            'AXIS_MAX_VALUE','SERIOUS','PAXDTF',IDUMRT)
          ENDIF
          RETURN
       ENDIF
       IF(PIFSET('AXIS_TICK_INTERVAL'))THEN
          CALL PENQR('AXIS_TICK_INTERVAL',YYINT)
          CALL PENQR('AXIS_TICK_INTERVAL',AXINT)
          IF(AXINT.LT.1.0)THEN
             AXINT=1.0
             CALL PSAVR('AXIS_TICK_INTERVAL',AXINT)
          ENDIF
       ELSE
          CALL PENQR('AXIS_TICK_INTERVAL',YYINT)
          AXINT=1.0
          CALL PSAVR('AXIS_TICK_INTERVAL',AXINT)
       ENDIF
       RANPOS=0.0
       IF(AXPOS.EQ.'POSITIONAL')THEN
          CALL PENQR('AXIS_LINE_POSITION',RANPOS)
       ENDIF
*
*      GET CENTURY DAY FOR MAN/MAX VALUES
*      ----------------------------------
       CALL PGRLYR(ICMIN,IDMIN,IMMIN,IYMIN)
       CALL PGRLYR(ICMAX,IDMAX,IMMAX,IYMAX)
       IREVV=0
       CALL PSAVI('$AXIS_IS_REVERSE',0)         
       IF(ICMIN.GT.ICMAX)THEN
          IREVV=1
          CALL PSAVI('$AXIS_IS_REVERSE',1)         
          ICTEMP=ICMIN
          ICMIN=ICMAX
          ICMAX=ICTEMP
          ICTEMP=IDMIN
          IDMIN=IDMAX
          IDMAX=ICTEMP
          ICTEMP=IMMIN
          IMMIN=IMMAX
          IMMAX=ICTEMP
          ICTEMP=IYMIN
          IYMIN=IYMAX
          IYMAX=ICTEMP
       ENDIF
  
       IF(IABS(ICMAX-ICMIN).LT.1.AND.DUNITS.NE.'HOURS')THEN
          CALL PERRH2(4123,'AXIS MIN AND MAX VALUES ARE IDENTICAL',
     X        'AXIS_DATE_MIN_VALUE','SERIOUS','PAXDTE',IDUMRT)
          IRET=1
          RETURN
       ENDIF
*
*      SET FLAGS TO MARK IF MORE THAN ONE DAY/MONTH/YEAR
*      -------------------------------------------------
       IYDIFF=1
       IF(IYMIN.EQ.IYMAX.OR.YRSLAB.EQ.'OFF')THEN
          IYDIFF=0
       ELSE IF((IYMAX-IYMIN).EQ.1.AND.IMMAX.EQ.1.AND.IDMAX.EQ.1)THEN
          IYDIFF=0
       ENDIF
       IMDIFF=1
       IF((IMMIN.EQ.IMMAX.AND.IYMIN.EQ.IYMAX).OR.MONLAB.EQ.'OFF')THEN
          IMDIFF=0
       ELSE IF(IMMIN.GT.IMMAX.AND.IDMAX.NE.1)THEN
          IF(IMMIN.EQ.12.AND.IMMAX.EQ.1)THEN
             IF(IDMAX.EQ.1)THEN
                IMDIFF=0
             ELSE
                IMDIFF=2
             ENDIF
          ENDIF
       ELSE
          IF(IMMAX-IMMIN.EQ.1.AND.IYMIN.EQ.IYMAX.AND.IDMAX.NE.1)THEN
             IF(IDMAX.EQ.1)THEN
                IMDIFF=0
             ELSE
                IMDIFF=2
             ENDIF
          ENDIF
       ENDIF
       IDDIFF=1
       IF((IDMIN.EQ.IDMAX.AND.IMDIFF.EQ.0.AND.IYDIFF.EQ.0).OR.
     X     DAYLAB.EQ.'OFF')IDDIFF=0
*
*      CALCULATE NUMBER OF TEXT LINES REQUIRED
*      ---------------------------------------
       TOTHGT=0.0
       CALL PENQR('AXIS_HOURS_LABEL_HEIGHT',HGTHGT)
       IF(DUNITS.EQ.'HOURS'.AND.HOLAB.EQ.'ON')THEN
          TOTHGT=TOTHGT+HGTHGT
       ENDIF
       CALL PENQR('AXIS_DAYS_LABEL_HEIGHT',DHGT)
       IF(DAYLAB.NE.'OFF'.AND.
     X   (DUNITS.EQ.'DAYS'.OR.DUNITS.EQ.'HOURS'))THEN
            IF(DAYLAB.EQ.'BOTH') TOTHGT=TOTHGT+DHGT*2.0
            IF(DAYLAB.NE.'BOTH') TOTHGT=TOTHGT+DHGT
       ENDIF
       CALL PENQR('AXIS_MONTHS_LABEL_HEIGHT',AMHGT)
       IF(MONLAB.NE.'OFF'.AND.DUNITS.NE.'YEARS')THEN
          TOTHGT=TOTHGT+AMHGT
       ENDIF
       CALL PENQR('AXIS_YEARS_LABEL_HEIGHT',YHGT)
       IF(YRSLAB.NE.'OFF')THEN
          TOTHGT=TOTHGT+YHGT
       ENDIF
       NUMTEX=0
       IF(DUNITS.EQ.'HOURS')THEN
          IF(HOLAB.EQ.'ON')THEN
              NUMTEX=NUMTEX+1
          ENDIF
          IF(DAYLAB.NE.'OFF')THEN
            IF(DAYLAB.EQ.'BOTH')THEN
               NUMTEX=NUMTEX+2
            ELSE
               NUMTEX=NUMTEX+1
            ENDIF
          ENDIF
          IF(MONLAB.NE.'OFF')THEN
            NUMTEX=NUMTEX+1
          ENDIF
       ELSE IF(DUNITS.EQ.'HOURS'.OR.DUNITS.EQ.'DAYS')THEN
          IF(DAYLAB.NE.'OFF')THEN
            IF(DAYLAB.EQ.'BOTH')THEN
               NUMTEX=NUMTEX+2
            ELSE
               NUMTEX=NUMTEX+1
            ENDIF
          ENDIF
          IF(MONLAB.NE.'OFF')THEN
            NUMTEX=NUMTEX+1
          ENDIF
       ELSE IF(DUNITS.EQ.'MONTHS')THEN
          IF(MONLAB.NE.'OFF')THEN
            NUMTEX=NUMTEX+1
          ENDIF
       ENDIF
       IF(YRSLAB.NE.'OFF')THEN
         NUMTEX=NUMTEX+1
       ENDIF
*
*      SEE IF MONTH AND YEAR WILL GO ON SAME LINE
*      ------------------------------------------
       IMYSAM=0
       IF(DUNITS.NE.'YEARS')THEN
          IF(MONLAB.EQ.'ON'.AND.YRSLAB.EQ.'ON')THEN
             IF(IMDIFF.EQ.0.AND.IYDIFF.EQ.0)THEN
               NUMTEX=NUMTEX-1
               IMYSAM=1
             ENDIF
          ENDIF
       ENDIF
       CALL PENQR('$SUBPAGE_X_POSITION',SBXPOS)
       CALL PENQR('$SUBPAGE_Y_POSITION',SBYPOS)
       CALL PENQR('$PAGE_Y_POSITION',PGYPOS)
       CALL PENQR('$PAGE_X_POSITION',PGXPOS)
       IF(ORIENT.EQ.'VERTICAL')THEN
          CALL PENQR('$SUBPAGE_Y_LENGTH',XLEN)
       ELSE
          CALL PENQR('$SUBPAGE_X_LENGTH',XLEN)
       ENDIF
*
*      ADJUST SUBPAGE Y POSITION
*      -------------------------
       SBYPOS=SBYPOS-PGYPOS
       SBXPOS=SBXPOS-PGXPOS
*
*      SEE IF ALL REQUIRED LABELS WILL FIT IN AVAILABLE SPACE
*      SPACE AVAILABLE = FROM PAGE ID LINE TO START OF SUBPAGE
*      -------------------------------------------------------
       IF(NUMTEX.EQ.0)GO TO 111
       CALL PENQR('AXIS_TICK_SIZE',ASIZ)
       DMOV=ATLABH+0.1
       PIDHGT=0.0
       CALL PENQC('PAGE_ID_LINE',PIDON)
       IF(PIDON.EQ.'ON')THEN
          CALL PENQR('PAGE_ID_LINE_HEIGHT',PIDHGT)
       ENDIF
       TEXNUM=FLOAT(NUMTEX)
       ATOT = ASIZ+TOTHGT+(TOTHGT*0.5)
       BTOT = SBYPOS -PIDHGT+RANPOS
*
*      ADJUST HEIGHT OF LABEL IF NOT ENOUGH SPACE
*      ------------------------------------------
       IF(ATOT.GT.BTOT)THEN
         ANEWT=(SBYPOS-PIDHGT-ASIZ-TEXNUM*0.1)/TEXNUM
         IF(TICLAB.EQ.'ON') THEN
		CALL PSAVR('AXIS_TICK_LABEL_HEIGHT',ANEWT)
	ENDIF
         DMOV=ANEWT+0.1
       ENDIF
*
*      ADJUST YEARLY MAX AND MINS - IF NECESSARY
*      -----------------------------------------
       JYMIN=IYMIN
       JYMAX=IYMAX
       IF(JYMIN.GE.0.AND.JYMIN.LT.30)THEN
          JYMIN=JYMIN+100
       ENDIF
       IF(JYMAX.GE.0.AND.JYMAX.LT.30)THEN
          JYMAX=JYMAX+100
       ENDIF
*
*      CLEAR ARRAYS
*      ------------
       DO 44 J=1,400
          JNEWDY(J)=0
          JNEWMN(J)=0
          JNEWYR(J)=0
 44    CONTINUE
       IAXINT=INT(AXINT+0.005)
*
*      SET UP AXIS FOR UNITS= HOURS
*      ----------------------------
 111   IF(DUNITS.EQ.'HOURS')THEN
          ITOTHR=IHRMAX +(24-IHRMIN)+(ICMAX-ICMIN-1)*24 + 1
          CALL PAXCHW(ITOTHR,DUNITS,HGTHGT)
          CALL PENQR('AXIS_TICK_INTERVAL',AXINT)
          IAXINT=INT(AXINT+0.005)
          IHSTAR=IHRMIN
          IF(ISCMIN.GT.0)THEN
             IHSTAR=IHSTAR+1
             ITOTHR=ITOTHR-1
          ENDIF
          ITRY=0
          IHSTAR=IHSTAR-1
 143      IDSTAR=IDMIN
          IMSTAR=IMMIN
          IYSTAR=IYMIN
          IHPREV=IHSTAR
          IFILL=0
          DO 144 J=1,400
             JNEWDY(J)=0
             JNEWMN(J)=0
             JNEWYR(J)=0
144       CONTINUE
*
*         LOOP FOR EACH  HOUR
*         -------------------
          DO 100 J=1,ITOTHR
             IHSTAR=IHSTAR+1
             ICOUNT=J
             CALL PAXDAD(IHSTAR,IDSTAR,IMSTAR,IYSTAR,
     X                    JNEWDY,JNEWMN,JNEWYR,IYDIFF,
     X                    400,IFILL,1,ICOUNT,IMDIFF,ITOTHR)
*
*            SEE IF THIS LABEL IS REQUIRED FOR PRINTING
*            ------------------------------------------
             IF(IAXINT.EQ.1.OR.J.EQ.1.OR.MOD(J-1,IAXINT).EQ.0)THEN
                IFILL=IFILL+1
                IF(IFILL.GT.400)THEN
                   IHSTAR=IHPREV
                   AXINT=AXINT+1.0
                   ITRY=ITRY+1
                   IF(ITRY.GE.5)THEN
                      CALL PSAVC('AXIS_HOURS_LABEL','OFF')
                      AXINT=AXINT*100.0
                   ENDIF
                   CALL PSAVR('AXIS_TICK_INTERVAL',AXINT)
                   IAXINT=INT(AXINT+0.005)
                   GO TO 143
                ENDIF
                IND=IHSTAR
                IF(IHSTAR.EQ.0)IND=24
                CANUM(IFILL)=CDNUM(IND)
             ENDIF
 100      CONTINUE
*
*         CALCULATE 'NEW' AXIS MIN AND MAX VALUES
*         ---------------------------------------
          XXMIN=FLOAT(ICMIN)*24.0 +FLOAT(IHRMIN) +(FLOAT(ISCMIN)/60.0)
          XXMAX=FLOAT(ICMAX)*24.0 +FLOAT(IHRMAX) +(FLOAT(ISCMAX)/60.0)
*
*         SET LABEL LIST
*         --------------
          CALL PSET1C('AXIS_TICK_LABEL_LIST',CANUM,IFILL)
          CALL PSAVC('$AXIS_TICK_POSITIONING','REGULAR')
*
*      SET AXIS FOR UNITS = DAYS
*      -------------------------
       ELSE IF(DUNITS.EQ.'DAYS')THEN
          ITOTDY=ICMAX-ICMIN+1
          CALL PAXCHW(ITOTDY,DUNITS,DHGT)
          CALL PENQR('AXIS_TICK_INTERVAL',AXINT)
          IAXINT=INT(AXINT+0.005)
*
*         CANNOT PLOT ANY DAY LABELS => SWITCH TO HOURS
*         ---------------------------------------------
          IF(IABS(ICMAX-ICMIN).LT.IAXINT)THEN
           CALL PERRH2(4124,'DIFFERENCE BETWEEN MIN AND MAX VALUES '//
     X     'LESS THAN TICK INTERVAL','SWITCHED TO HOURS LABELS',
     X     'WARNING','PAXDTE',IDUMRT)
           CALL PSAVC('AXIS_HOURS_LABEL','ON')
           DUNITS='HOURS'
           GO TO 111
          ENDIF
          IDSTAR=IDMIN
          IF(IHRMIN.GE.1)THEN
             IDSTAR=IDSTAR+1
             ITOTDY=ITOTDY-1
          ENDIF
          ITRY=0
          IDSTAR=IDSTAR-1
153       IFILL=0
          IMSTAR=IMMIN
          IYSTAR=IYMIN
          IDPREV=IDSTAR
          DO 154 J=1,400
             JNEWDY(J)=0
             JNEWMN(J)=0
             JNEWYR(J)=0
154       CONTINUE
*
*         LOOP FOR EACH DAY
*         -----------------
          DO 200 J=1,ITOTDY
            IDSTAR=IDSTAR+1
            ICOUNT=J
            CALL PAXDAD(IHSTAR,IDSTAR,IMSTAR,IYSTAR,
     X                    JNEWDY,JNEWMN,JNEWYR,IYDIFF,
     X                    400,IFILL,2,ICOUNT,IMDIFF,ITOTDY)
            JMSTAR=IMSTAR
            JYSTAR=IYSTAR
            JSTAR=IDSTAR
*
*           SEE IF THIS LABEL REQUIRED TO BE PRINTED
*           ----------------------------------------
            IF(IAXINT.EQ.1.OR.J.EQ.1.OR.MOD(J-1,IAXINT).EQ.0)THEN
               IFILL=IFILL+1
               IF(IFILL.GT.400)THEN
                  IDSTAR=IDPREV
                  AXINT=AXINT+1.0
                  ITRY=ITRY+1
                  IF(ITRY.GE.5)THEN
                     CALL PSAVC('AXIS_DAYS_LABEL','OFF')
                     AXINT=AXINT*100.0
                  ENDIF
                  CALL PSAVR('AXIS_TICK_INTERVAL',AXINT)
                  IAXINT=INT(AXINT+0.005)
                  GO TO 153
               ENDIF
*
*             DAY LABEL CAN BE NUMBER/DAY/BOTH
*             --------------------------------
              IF(DAYLAB.EQ.'BOTH')THEN
                 CALL PAXDAY(JYSTAR,JMSTAR,JSTAR,CBNUM(IFILL),INDX)
                 IF(INDX.EQ.0)THEN
                    JNEWDY(IFILL)=JNEWDY(IFILL)+10000000
                 ENDIF
                 CANUM(IFILL)=CDYNUM(IDSTAR)
              ELSE IF(DAYLAB.EQ.'NUMBER')THEN
                 CALL PAXDAY(JYSTAR,JMSTAR,JSTAR,CBNUM(IFILL),INDX)
                 IF(INDX.EQ.0)THEN
                    JNEWDY(IFILL)=JNEWDY(IFILL)+10000000
                 ENDIF
                 CANUM(IFILL)=CDYNUM(IDSTAR)
              ELSE IF(DAYLAB.EQ.'DAY')THEN
                 CALL PAXDAY(JYSTAR,JMSTAR,JSTAR,CBNUM(IFILL),INDX)
                 IF(INDX.EQ.0)THEN
                    JNEWDY(IFILL)=JNEWDY(IFILL)+10000000
                 ENDIF
              ENDIF
            ENDIF
 200      CONTINUE
*
*         SET UP 'NEW' AXIS MAX AND MIN VALUES
*         ------------------------------------
          XXMIN=FLOAT(ICMIN) +FLOAT(IHRMIN)/24.0
          XXMAX=FLOAT(ICMAX) +FLOAT(IHRMAX)/24.0
          IF(IREVV.EQ.1)THEN
             IFILLH=IFILL/2
             JFILL=IFILL
             DO 1543 J=1,IFILLH
                ITEMP=JNEWDY(J)
                JNEWDY(J)=JNEWDY(JFILL)
                JNEWDY(JFILL)=ITEMP
                ITEMP=JNEWMN(J)
                JNEWMN(J)=JNEWMN(JFILL)
                JNEWMN(JFILL)=ITEMP
                ITEMP=JNEWYR(J)
                JNEWYR(J)=JNEWYR(JFILL)
                JNEWYR(JFILL)=ITEMP
                CTEMP=CANUM(J)
                CANUM(J)=CANUM(JFILL)
                CANUM(JFILL)=CTEMP
                CTEMP=CBNUM(J)
                CBNUM(J)=CBNUM(JFILL)
                CBNUM(JFILL)=CTEMP
                JFILL=JFILL-1
1543         CONTINUE
          ENDIF
*
*         SET LABEL LIST
*         --------------
          IF(DAYLAB.EQ.'DAY')THEN
             CALL PSET1C('AXIS_TICK_LABEL_LIST',CBNUM,IFILL)
          ELSE IF(DAYLAB.EQ.'NUMBER')THEN
             CALL PSET1C('AXIS_TICK_LABEL_LIST',CANUM,IFILL)
          ELSE IF(DAYLAB.EQ.'BOTH')THEN
             IF(AXPOS.EQ.'TOP')THEN
                CALL PSET1C('AXIS_TICK_LABEL_LIST',CANUM,IFILL)
             ELSE
                CALL PSET1C('AXIS_TICK_LABEL_LIST',CBNUM,IFILL)
             ENDIF
          ENDIF
          CALL PSAVC('$AXIS_TICK_POSITIONING','REGULAR')
*
*      SET AXIS FOR UNITS= MONTHS
*      --------------------------
       ELSE IF(DUNITS.EQ.'MONTHS')THEN
          ITOTMN=IMMAX +(12-IMMIN)+(JYMAX-JYMIN-1)*12 + 1
          IF(JYMIN.GE.100)JYMIN=JYMIN-100
          IF(JYMAX.GE.100)JYMAX=JYMAX-100
          IF(IMDIFF.EQ.0)ITOTMN=1
          IEXTR=0
          IF(IDMAX.GT.1)THEN
             ITOTMN=ITOTMN+1
             IEXTR=1
          ENDIF
          CALL PAXCHW(ITOTMN,DUNITS,AMHGT)
          CALL PENQC('AXIS_MONTHS_LABEL_COMPOSITION',MONFOR)
          CALL PENQR('AXIS_TICK_INTERVAL',AXINT)
          IAXINT=INT(AXINT+0.005)
          IMSTAR=IMMIN
c         IF(IDMIN.GT.1)THEN
c            IMSTAR=IMSTAR+1
c            ITOTMN=ITOTMN-1
c         ENDIF
          IF(ITOTMN.LT.1)ITOTMN=1
*
*         CALCULATE 'NEW' AXIS MIN AND MAX VALUES
*         ---------------------------------------
          XXMIN=FLOAT(ICMIN)
          XXMAX=FLOAT(ICMAX)
          UULENT=XLEN/(XXMAX-XXMIN)
          IMSTAR=IMSTAR-1
          ITRY=0
163       IFILL=0
          IYSTAR=IYMIN
          IMPREV=IMSTAR
          DO 164 J=1,400
             JNEWDY(J)=0
             JNEWMN(J)=0
             JNEWYR(J)=0
164       CONTINUE
*
*         LOOP FOR EACH MONTH
*         -------------------
          DO 333 J=1,ITOTMN
            IMSTAR=IMSTAR+1
*
*           NEW YEAR?
*           ---------
            IF(IMSTAR.EQ.13)THEN
               IMSTAR=1
               IYSTAR=IYSTAR+1
*
*              NEW CENTURY?
*              ------------
               IF(IYSTAR.GT.99)IYSTAR=0
               IF(IYSTAR.NE.0)THEN
                  JNEWYR(IFILL+1)=IYSTAR
               ELSE
                  JNEWYR(IFILL+1)=2000
               ENDIF
            ELSE IF(J.EQ.1)THEN
               IF(IYSTAR.NE.0)THEN
                  JNEWYR(IFILL+1)=IYSTAR
               ELSE
                  JNEWYR(IFILL+1)=2000
               ENDIF
c              JNEWYR(IFILL+1)=IYSTAR
            ENDIF
*
*           PRINT LABEL?
*           ------------
            IF(IAXINT.EQ.1.OR.J.EQ.1.OR.MOD(J-1,IAXINT).EQ.0)THEN
               IFILL=IFILL+1
               IF(IFILL.GT.400)THEN
                  IMSTAR=IMPREV
                  AXINT=AXINT+1.0
                  ITRY=ITRY+1
                  IF(ITRY.GE.5)THEN
                     CALL PSAVC('AXIS_MONTHS_LABEL','OFF')
                     AXINT=AXINT*100.0
                  ENDIF
                  CALL PSAVR('AXIS_TICK_INTERVAL',AXINT)
                  IAXINT=INT(AXINT+0.005)
                  GO TO 163
               ENDIF
                IF(J.EQ.1)THEN
               ZDATE=FLOAT(IYSTAR*1000000)+FLOAT(IMSTAR*10000)+
     X               FLOAT(IDMIN)*100.
                ELSE IF(J.EQ.ITOTMN.AND.IEXTR.EQ.1)THEN
                  ZDATE=FLOAT(JYMAX*1000000) +FLOAT(IMMAX)*10000.
     X                  +FLOAT(IDMAX)*100.
                ELSE
               ZDATE=FLOAT(IYSTAR*1000000)+FLOAT(IMSTAR*10000)+
     X               100.0
                ENDIF
               CALL PGRDTE(ZDATE,1)
               XLABL(IFILL)=(ZDATE-XXMIN)*UULENT
               IF(XLABL(IFILL).GT.XLEN+EPSS)THEN
                 IFILL=IFILL-1
                 GO TO 333
               ENDIF
               IF(J.EQ.ITOTMN.AND.(IMSTAR.GT.IMMAX.OR.
     X            (IMSTAR.EQ.1.AND.IMMAX.EQ.12)))THEN
                    MANUM(IFILL)=' '
               ELSE
               IF(MONFOR.EQ.'ONE')THEN
                  MANUM(IFILL)=EMON(IMSTAR)
               ELSE IF(MONFOR.EQ.'THREE')THEN
                  MANUM(IFILL)=CMON(IMSTAR)
               ELSE IF(MONFOR.EQ.'FULL')THEN
                  MANUM(IFILL)=DMON(IMSTAR)
               ENDIF
               ENDIF
               IF(IFILL.EQ.1)JNEWMN(IFILL)=IMSTAR
            ENDIF
 333      CONTINUE
*
*         SET LABEL LIST
*         --------------
          IF(TICPOS.EQ.'ON_TICK')THEN
             IF(IDMIN.NE.1.OR.IMMIN.NE.1)THEN
                CALL PSAVC('AXIS_TICK_LABEL_FIRST','OFF')
                IF(JNEWYR(1).NE.0.AND.JNEWYR(2).EQ.0)THEN
                    JNEWYR(2)=JNEWYR(1)
                ENDIF
             ENDIF
             IF(IDMAX.NE.1.OR.IMMAX.NE.1)THEN
                CALL PSAVC('AXIS_TICK_LABEL_LAST','OFF')
             ENDIF
          ENDIF
          IF(IREVV.EQ.1)THEN
             DO 1544 J=1,IFILL
                XLABL(J)=XLEN-XLABL(J)
                XLABL(J)=MAX(XLABL(J),0.0)
                XLABL(J)=MIN(XLABL(J),XLEN)
1544         CONTINUE
          ENDIF
          CALL PSET1C('AXIS_TICK_LABEL_LIST',MANUM,IFILL)
          CALL PSET1R('AXIS_TICK_POSITION_LIST',XLABL,IFILL)
          CALL PSAVC('$AXIS_TICK_POSITIONING','POSITION_LIST')
*
*      SET UP AXIS FOR YEARS ONLY
*      --------------------------
       ELSE IF(DUNITS.EQ.'YEARS')THEN
          ITOTYR=JYMAX -JYMIN+1
          IF(JYMIN.GE.100)JYMIN=JYMIN-100
          IF(JYMAX.GE.100)JYMAX=JYMAX-100
          IEXTR=0
          IF(IMMAX.GT.1.OR.(IMMAX.EQ.1.AND.IDMAX.GT.1))THEN
             ITOTYR=ITOTYR+1
             IEXTR=1
          ENDIF
          ISTAR=IYMIN
          CALL PAXCHW(ITOTYR,DUNITS,YHGT)
          CALL PENQR('AXIS_TICK_INTERVAL',AXINT)
          IAXINT=INT(AXINT+0.005)
          ISTAR=ISTAR-1
          IFILL=0
          XXMIN= FLOAT(ICMIN)
          XXMAX= FLOAT(ICMAX)
          UULENT=XLEN/(XXMAX-XXMIN)

          IF(ITOTYR.LT.1)ITOTYR=1
*
*         LOOP FOR EACH YEAR
*         ------------------
          DO 444 J=1,ITOTYR
            ISTAR=ISTAR+1
*
*           NEW CENTURY?
*           ------------
            IF(ISTAR.GT.99)ISTAR=0
*
*           PRINT LABEL?
*           ------------
            IF(IAXINT.EQ.1.OR.J.EQ.1.OR.J.EQ.ITOTYR.OR.
     X         MOD(J-1,IAXINT).EQ.0)THEN
               IFILL=IFILL+1
               IF(ISTAR.GT.30.AND.ISTAR.LE.99)THEN
                IF(J.EQ.1)THEN
                  ZDATE=FLOAT(ISTAR*1000000) +FLOAT(IMMIN)*10000.
     X                  +FLOAT(IDMIN)*100.
                ELSE IF(J.EQ.ITOTYR.AND.IEXTR.EQ.1)THEN
                  ZDATE=FLOAT(JYMAX*1000000) +FLOAT(IMMAX)*10000.
     X                  +FLOAT(IDMAX)*100.
                ELSE
                  ZDATE=FLOAT(ISTAR*1000000) +10100.0
                ENDIF
                WRITE(MYEAR(IFILL),334)ISTAR
 334            FORMAT('19',I2)
               ELSE
*
*               NEW CENTURY 2000
*               ----------------
                IF(J.EQ.1)THEN
                  ZDATE=FLOAT(ISTAR*1000000) +FLOAT(IMMIN)*10000.
     X                  +FLOAT(IDMIN)*100.
                ELSE IF(J.EQ.ITOTYR.AND.IEXTR.EQ.1)THEN
                   IMUL=JYMAX
                   IF(JYMAX.GE.100)IMUL=JYMAX-100
                  ZDATE=FLOAT(IMUL*1000000) +FLOAT(IMMAX)*10000.
     X                  +FLOAT(IDMAX)*100.
                ELSE
                  ZDATE=FLOAT(ISTAR*1000000) +10100.0
                ENDIF
                IF(ISTAR.LT.10)THEN
                   WRITE(MYEAR(IFILL),335)ISTAR
 335               FORMAT('200',I1)
                ELSE
                   WRITE(MYEAR(IFILL),336)ISTAR
 336               FORMAT('20',I2)
                ENDIF
               ENDIF
               CALL PGRDTE(ZDATE,1)
               XLABL(IFILL)=(ZDATE-XXMIN)*UULENT
               IF(XLABL(IFILL).GT.XLEN+EPSS)THEN
                 IFILL=IFILL-1
                 GO TO 444
               ENDIF
               IF(IFILL.EQ.1)JNEWYR(IFILL)=ISTAR
            ENDIF
 444      CONTINUE
          IF(TICPOS.EQ.'ON_TICK')THEN
             IF(IDMIN.NE.1.OR.IMMIN.NE.1)THEN
                CALL PSAVC('AXIS_TICK_LABEL_FIRST','OFF')
             ENDIF
             IF(IDMAX.NE.1.OR.IMMAX.NE.1)THEN
                CALL PSAVC('AXIS_TICK_LABEL_LAST','OFF')
             ENDIF
          ENDIF
          IF(IREVV.EQ.1)THEN
             DO 1644 J=1,IFILL
                XLABL(J)=XLEN-XLABL(J)
                XLABL(J)=MAX(XLABL(J),0.0)
                XLABL(J)=MIN(XLABL(J),XLEN)
1644         CONTINUE
          ENDIF
*
*         SET LABEL LIST
*         --------------
          CALL PSET1C('AXIS_TICK_LABEL_LIST',MYEAR,IFILL)
          CALL PSET1R('AXIS_TICK_POSITION_LIST',XLABL,IFILL)
          CALL PSAVC('$AXIS_TICK_POSITIONING','POSITION_LIST')
       ENDIF
       IF(ORIENT.EQ.'HORIZONTAL')THEN
*
*        IF DAYS NOT MAIN LABEL - CHECK WIDTH
*        ------------------------------------
         IF(IFILL.GT.2.AND.DUNITS.EQ.'HOURS'.AND.DAYLAB.NE.'OFF')THEN
            CALL PAXCHD(JNEWDY,IFILL)
         ENDIF
*
*        IF MONTHS NOT MAIN LABEL - CHECK WIDTH
*        --------------------------------------
         IF(IFILL.GT.2.AND.DUNITS.NE.'MONTHS'.AND.DUNITS.NE.'YEARS'.AND.
     X      MONLAB.EQ.'ON')THEN
            CALL PAXCHM(JNEWMN,IFILL)
         ENDIF
*
*        IF YEARS NOT MAIN LABEL - CHECK WIDTH
*        -------------------------------------
         IF(IFILL.GT.2.AND.DUNITS.NE.'YEARS'.AND.YRSLAB.EQ.'ON')THEN
            CALL PAXCHY(JNEWYR,IFILL)
         ENDIF
       ENDIF
*
*      SET UP 'NEW' AXIS SYSTEM
*      ------------------------
       CALL PSAVR('AXIS_MIN_VALUE',XXMIN)
       CALL PSAVR('AXIS_MAX_VALUE',XXMAX)
       CALL PSAVC('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
*
*      PLOT TICKS, LABELS ETC
*      ----------------------
       CALL PAXDT2(IRET,TIX,NTIXDM,NOTIX)
       IF (MINTIX .EQ. 'ON') 
     X     CALL PAXDMT(TIX,NOTIX,JYMIN,JYMAX,IDMIN,IDMAX,
     X                 IMMIN,IMMAX,DUNITS)
       IF (IRET .EQ. 1) GOTO 300
       IF (LINE .EQ. 'ON') CALL PAXLIN(TIX,NOTIX)
*
*      IF LABELS REQUIRED?
*      -------------------
       IF(TICLAB.EQ.'OFF')GO TO 222
       IF(DUNITS.EQ.'YEARS')THEN
          IF(YRSLAB.EQ.'OFF')GO TO 222
       ELSE IF(DUNITS.EQ.'MONTHS')THEN
          IF(YRSLAB.EQ.'OFF'.AND.MONLAB.EQ.'OFF')GO TO 222
       ELSE IF(DUNITS.EQ.'DAYS')THEN
          IF(DAYLAB.EQ.'OFF'.AND.YRSLAB.EQ.'OFF'.AND.
     X       MONLAB.EQ.'OFF')GO TO 222
       ENDIF
       IF (HOLAB.EQ.'ON'.OR.DAYLAB.NE.'OFF'.OR.MONLAB.EQ.'ON'.OR.
     X      YRSLAB.EQ.'ON')THEN
          IF (DUNITS.NE.'DAYS') THEN
            IF (HOLAB.EQ.'ON'.OR.MONLAB.EQ.'ON'.OR.YRSLAB.EQ.'ON')THEN
               KLOOP=0
               IMATCH=0
               CALL PAXDLB(TIX,NOTIX,DUNITS,HOLAB,DAYLAB,MONLAB,
     X         YRSLAB,JNEWDY,JNEWMN,JNEWYR,IDDIFF,
     X         IMDIFF,IYDIFF,IMYSAM,KLOOP,NUMTEX,IMATCH)
             ENDIF
          ELSE IF (DAYLAB.NE.'OFF'.OR.MONLAB.EQ.'ON'.OR.
     X             YRSLAB.EQ.'ON')THEN
*
*            UNITS = DAYS
*            => POSSIBLY TWO LABELS REQUIRED (DAY AND DATE)
*            ----------------------------------------------
             IF(DAYLAB.NE.'BOTH')THEN
                KLOOP=0
                IMATCH=1
                CALL PAXDLB(TIX,NOTIX,DUNITS,HOLAB,DAYLAB,MONLAB,
     X              YRSLAB,JNEWDY,JNEWMN,JNEWYR,IDDIFF,
     X              IMDIFF,IYDIFF,IMYSAM,KLOOP,NUMTEX,IMATCH)
             ELSE
                KLOOP=1
                IMATCH=0
                CALL PAXDLB(TIX,NOTIX,DUNITS,HOLAB,DAYLAB,MONLAB,
     X              YRSLAB,JNEWDY,JNEWMN,JNEWYR,IDDIFF,
     X              IMDIFF,IYDIFF,IMYSAM,KLOOP,NUMTEX,IMATCH)
                CALL PENQR('$BASIC_HEIGHT',AHGT)
                CALL PENQR('$BASIC_GRACE',BHGT)
                IF(AXPOS.EQ.'TOP')THEN
                   CALL PSET1C('AXIS_TICK_LABEL_LIST',CBNUM,IFILL)
                   CALL PENQR('$AXIS_SUBPAGE_TOP_OFFSET',TBOFF)
                   ANEOFF=AHGT+BHGT+TBOFF
                   CALL PSAVR('$AXIS_SUBPAGE_TOP_OFFSET',ANEOFF)
                ELSE IF(AXPOS.EQ.'BOTTOM')THEN
                   CALL PSET1C('AXIS_TICK_LABEL_LIST',CANUM,IFILL)
                   CALL PENQR('$AXIS_SUBPAGE_BOTTOM_OFFSET',SBOFF)
                   ANEOFF=AHGT+BHGT+SBOFF
                   CALL PSAVR('$AXIS_SUBPAGE_BOTTOM_OFFSET',ANEOFF)
                ELSE IF(AXPOS.EQ.'LEFT')THEN
                   CALL PSET1C('AXIS_TICK_LABEL_LIST',CANUM,IFILL)
                   CALL PENQR('$AXIS_SUBPAGE_LEFT_OFFSET',SBOFF)
                   ANEOFF=AHGT+BHGT+SBOFF
                   CALL PSAVR('$AXIS_SUBPAGE_LEFT_OFFSET',ANEOFF)
                ELSEIF(AXPOS.EQ.'RIGHT')THEN
                   CALL PSET1C('AXIS_TICK_LABEL_LIST',CANUM,IFILL)
                   CALL PENQR('$AXIS_SUBPAGE_RIGHT_OFFSET',TBOFF)
                   ANEOFF=AHGT+BHGT+TBOFF
                   CALL PSAVR('$AXIS_SUBPAGE_RIGHT_OFFSET',ANEOFF)
                ENDIF
                CALL PSAVC('AXIS_TICK_LABEL_TYPE','LABEL_LIST')
                KLOOP=0
                IMATCH=1
                CALL PAXDLB(TIX,NOTIX,DUNITS,HOLAB,DAYLAB,MONLAB,
     X                     YRSLAB,JNEWDY,JNEWMN,JNEWYR,IDDIFF,
     X                     IMDIFF,IYDIFF,IMYSAM,KLOOP,NUMTEX,IMATCH)
             ENDIF
          ENDIF
       ENDIF
       CALL PENQR('$AXIS_MAXIMUM_OFFSET',SP1)
       CALL PENQR('$AXIS_SUBPAGE_BOTTOM_OFFSET',TBOFF)
       CALL PSAVR('$AXIS_SUBPAGE_BOTTOM_OFFSET',TBOFF+SP1)
222    IF (TITLE.EQ.'ON')CALL PAXTIT
       IF (TIPTIT.EQ.'ON')CALL PAXTIP
       IF (GRID.EQ.'ON')THEN
          IF(PIFSET('AXIS_DATE_GRID_POSITION_LIST'))THEN
             CALL PAXDDR(TIX,NOTIX)
          ELSE
             CALL PAXDGR(TIX,NOTIX)
          ENDIF
       ENDIF
*
*      RESTORE ORIGINIAL AXIS VALUES
*      -----------------------------
       IF(IDATXX.EQ.2)THEN
         IF(IREVV.EQ.1)THEN
            CALL PSAVR('$GRAPH_X_MIN',XXMAX)
            CALL PSAVR('$GRAPH_X_MAX',XXMIN)
         ELSE
            CALL PSAVR('$GRAPH_X_MIN',XXMIN)
            CALL PSAVR('$GRAPH_X_MAX',XXMAX)
         ENDIF
       ELSE IF (IDATXX.EQ.3)THEN
         IF(IREVV.EQ.1)THEN
            CALL PSAVR('$GRAPH_Y_MIN',XXMAX)
            CALL PSAVR('$GRAPH_Y_MAX',XXMIN)
         ELSE
            CALL PSAVR('$GRAPH_Y_MIN',XXMIN)
            CALL PSAVR('$GRAPH_Y_MAX',XXMAX)
         ENDIF
       ENDIF
       CALL PSAVR('AXIS_MIN_VALUE',AXMIN)
       CALL PSAVR('AXIS_MAX_VALUE',AXMAX)
       CALL PSAVR('AXIS_TICK_LABEL_HEIGHT',ATLABH)
       CALL PSAVC('AXIS_TICK_LABEL_TYPE',LBLTYP)
       CALL PSAVR('AXIS_HOURS_LABEL_HEIGHT',HLABH)
       CALL PSAVR('AXIS_DAYS_LABEL_HEIGHT',DLABH)
       CALL PSAVR('AXIS_MONTHS_LABEL_HEIGHT',HMLABH)
       CALL PSAVR('AXIS_YEARS_LABEL_HEIGHT',YRLABH)
       CALL PSAVR('AXIS_TICK_INTERVAL',YYINT)
       CALL PSAVC('AXIS_TICK_LABEL_FIRST',TICFIR)
       CALL PSAVC('AXIS_TICK_LABEL_LAST',TICLAS)
       CALL PSAVC('AXIS_DAYS_LABEL_COMPOSITION',DAYCOM)
       CALL PSAVC('AXIS_MONTHS_LABEL_COMPOSITION',MONCOM)
 300   CONTINUE
       RETURN
       END

       SUBROUTINE PAXDLB(TIX,NOTIX,DUNITS,HOLAB,DAYLAB,MONLAB,
     X                     YRSLAB,JNEWDY,JNEWMN,JNEWYR,IDDIFF,
     X                     IMDIFF,IYDIFF,IMYSAM,KLOOP,NUMTEX,IMATCH)
 
***   PAXDLB  - PLOT TICK LABELS AT DATE/TIME AXIS
*
*     FUNCTION: TO PLOT TICK LABELS ON A DATE/TIME AXIS BASED ON THE USERS
*               INPUT VALUES.
*
*     INPUTS
*       TIX     ARRAY WITH TICK POSITIONS
*       NOTIX   NUMBER OF TICKS
*       FROM MAGICS PARAMETERS
*
*     OUTPUTS
*       TICK LABELS PLOTTED
*
*     CALLS
*       PENQR  - ]
*       PENQC  - ]  MAGICS ENQUIRY ROUTINES
*       PENQI  - ]
*       PENQ1C - ]
*
*       PCOLTR -    GET COLOUR INDEX
*       PNUMR  -    FORMAT NUMBER
*       PBSTXL -    GET LENGTH OF TEXT STRING
*       PAXDTX -    PLOT TEXT STRING
*       PERRH2 -    MAGICS ERROR HANDLER
*
*     CALLED BY
*       PAXDTE
*
*     MAGICS PARAMETERS
*       $SUBPAGE_X_LENGTH
*       $SUBPAGE_Y_LENGTH
*       $SUBPAGE_X_POSITION
*       $SUBPAGE_Y_POSITION
*       $PAGE_X_POSITION
*       $PAGE_Y_POSITION
*       $PAGE_X_LENGTH
*       $PAGE_Y_LENGTH
*       $BASIC_HEIGHT
*       $BASIC_GRACE
*       AXIS_TICK
*       AXIS_TICK_SIZE
*       AXIS_TICK_LABEL_POSITION
*       AXIS_TICK_LABEL_ORIENTATION
*       AXIS_TICK_LABEL_HEIGHT
*       AXIS_TICK_LABEL_FIRST
*       AXIS_TICK_LABEL_LAST
*       AXIS_TICK_LABEL_QUALITY
*       AXIS_TICK_LABEL_COLOUR
*       AXIS_TICK_LABEL_POSITIONING
*       AXIS_TICK_LABEL_TYPE
*       AXIS_TICK_LABEL_FORMAT
*       AXIS_TICK_LABEL_FREQUENCY
*       AXIS_TICK_LABEL_LIST
*       $AXIS_TICK_LABEL_MAX_LENGTH
*       AXIS_TICK_POSITIONING
*       $AXIS_TICK_INTERVAL
*       $AXIS_TICK_MIN_VALUE
*       AXIS_ORIENTATION
*       $AXIS_POSITION
*       $AXIS_THINNING_FREQUENCY
*       AXIS_LINE_COLOUR
*
**      PROGRAMMER : P O SULLIVAN
**          OCT 1991
**
**       MODIFIED: 
**         P O SULLIVAN 3-1-92 (CORRECT YEARS LABEL)
**         P O SULLIVAN 30-1-92 (ONLY PLOT LABEL IF TURNED 'ON')
**         P O SULLIVAN 20-8-92 (IMDIFF.EQ.2)
**         P O SULLIVAN 30-9-92 (USE LABPOS FOR MONTHS)
**         P O SULLIVAN  3-1-93 (USE MXLABS)
**         P O SULLIVAN  2-4-96 (YEARS > 1999)
**         P O SULLIVAN  3-4-98 (remove bundling)
**         P O SULLIVAN  12-2-99 (Correct last month label)
**         P O SULLIVAN  15-4-99 (DATE on Y axis)
**         P O SULLIVAN  36-9-00 (Tighten check on 1st/last labels)
**         P O SULLIVAN  18-1-01 (various mods)
**
*
*include <pcomv.h>
*
*     NLABDM*  INTEGER   DIMENSION OF YLABEL CONTAINING USER DEF LABELS
*     -----------------------------------------------------------------
      PARAMETER (NLABDM=400)
      DIMENSION TIX(NOTIX),LABELS(NLABDM)
      CHARACTER*(*) DUNITS,HOLAB,DAYLAB,MONLAB,YRSLAB
      CHARACTER LABPOS*10,FIRST*3,LAST*3,QUAL*6,DAYFOR*6,MONFOR*6
      CHARACTER LABORI*10,AXORI*10,TICPOS*13,LABTYP*10
      CHARACTER TICK*3,AXPOS*10
      CHARACTER TEXT*40,CDYNUM*2,CMON*3,DMON*9,EMON*1
      CHARACTER CTEMP3*3,CTEMP4*5
      CHARACTER*32 COL,LABELS,COL2,COL3
      CHARACTER*1 INSTCH
      LOGICAL PIFSET
      INTEGER PTRIM
      DIMENSION CDYNUM(31),CMON(12),DMON(12),EMON(12)
      DIMENSION JNEWDY(400),JNEWMN(400),JNEWYR(400)
      DATA CDYNUM/'1 ','2 ','3 ','4 ','5 ','6 ','7 ','8 ','9 ',
     X'10','11','12','13','14','15','16','17','18','19',
     X'20','21','22','23','24','25','26','27','28','29','30','31'/
      DATA CMON/'JAN','FEB','MAR','APR','MAY','JUN','JUL','AUG','SEP',
     X'OCT','NOV','DEC'/
       DATA EMON/'J','F','M','A','M','J','J','A','S',
     X'O','N','D'/
       DATA DMON/'JANUARY','FEBRUARY','MARCH','APRIL','MAY',
     X           'JUNE','JULY','AUGUST','SEPTEMBER',
     X'OCTOBER','NOVEMBER','DECEMBER'/
*
*     CLEAR LABEL TEXT
*     ----------------
      DO 100 I=1,NLABDM
         LABELS(I)=' '
100   CONTINUE
*
*     GET VALUES
*     ----------
      CALL PENQC('TEXT_INSTRUCTION_SHIFT_CHARACTER',INSTCH)
      CALL PENQR('$PAGE_X_POSITION',PGXPOS)
      CALL PENQR('$PAGE_Y_POSITION',PGYPOS)
      CALL PENQR('$PAGE_X_LENGTH',PGXLEN)
      CALL PENQR('$PAGE_Y_LENGTH',PGYLEN)
      CALL PENQR('$SUBPAGE_X_POSITION',SBXPOS)
      CALL PENQR('$SUBPAGE_Y_POSITION',SBYPOS)
      CALL PENQR('$SUBPAGE_X_LENGTH',XLEN)
      CALL PENQR('$SUBPAGE_Y_LENGTH',YLEN)
      CALL PENQC('$AXIS_POSITION',AXPOS)
      CALL PENQC('AXIS_ORIENTATION',AXORI)
      CALL PENQC('AXIS_TICK',TICK)
      CALL PENQC('AXIS_TICK_LABEL_POSITION',LABPOS)
      CALL PENQC('AXIS_TICK_LABEL_ORIENTATION',LABORI)
      CALL PENQC('AXIS_TICK_LABEL_FIRST',FIRST)
      CALL PENQC('AXIS_TICK_LABEL_LAST',LAST)
      CALL PENQC('AXIS_TICK_LABEL_QUALITY',QUAL)
      CALL PENQC('AXIS_TICK_LABEL_TYPE',LABTYP)
      CALL PENQC('AXIS_MONTHS_LABEL_COMPOSITION',MONFOR)
      CALL PENQI('$AXIS_IS_REVERSE',IREVV)         
      XLASLB=0.0
*
*     CHECK IF MAIN UNITS ARE TO BE PLOTTED
*     -------------------------------------
      JPLOT=1
      KPLOT=1
      IF (DUNITS.EQ.'HOURS')THEN
         IF(HOLAB.EQ.'OFF')THEN
            JPLOT=0
            NUMTEX=NUMTEX+1
         ENDIF
      ELSE IF(DUNITS.EQ.'DAYS')THEN
         IF(DAYLAB.EQ.'OFF')THEN
            JPLOT=0
            NUMTEX=NUMTEX+1
         ENDIF
      ELSE IF(DUNITS.EQ.'MONTHS')THEN
         IF(MONLAB.EQ.'OFF')THEN
            JPLOT=0
            NUMTEX=NUMTEX+1
         ENDIF
      ELSE IF(DUNITS.EQ.'YEARS')THEN
         IF(YRSLAB.EQ.'OFF')THEN
            JPLOT=0
            NUMTEX=NUMTEX+1
         ENDIF
      ENDIF
*
*     GET DIFFERENT LABEL_TYPE'S PROPERTIES
*     -------------------------------------
      IF (DUNITS.EQ.'HOURS')THEN
         IF(PIFSET('AXIS_HOURS_LABEL_COLOUR'))THEN
            CALL PENQC('AXIS_HOURS_LABEL_COLOUR',COL)
         ELSE
            CALL PENQC('AXIS_LINE_COLOUR',COL)
         ENDIF
         CALL PENQC('AXIS_HOURS_LABEL_QUALITY',QUAL)
         CALL PENQR('AXIS_HOURS_LABEL_HEIGHT',H)
      ELSE IF(DUNITS.EQ.'DAYS')THEN
         IF(PIFSET('AXIS_DAYS_LABEL_COLOUR'))THEN
            CALL PENQC('AXIS_DAYS_LABEL_COLOUR',COL)
         ELSE
            CALL PENQC('AXIS_LINE_COLOUR',COL)
         ENDIF
         CALL PENQC('AXIS_DAYS_LABEL_QUALITY',QUAL)
         CALL PENQR('AXIS_DAYS_LABEL_HEIGHT',H)
      ELSE IF(DUNITS.EQ.'MONTHS')THEN
         IF(PIFSET('AXIS_MONTHS_LABEL_COLOUR'))THEN
            CALL PENQC('AXIS_MONTHS_LABEL_COLOUR',COL)
         ELSE
            CALL PENQC('AXIS_LINE_COLOUR',COL)
         ENDIF
         CALL PENQC('AXIS_MONTHS_LABEL_QUALITY',QUAL)
         CALL PENQR('AXIS_MONTHS_LABEL_HEIGHT',H)
      ELSE IF(DUNITS.EQ.'YEARS')THEN
         IF(PIFSET('AXIS_YEARS_LABEL_COLOUR'))THEN
            CALL PENQC('AXIS_YEARS_LABEL_COLOUR',COL)
         ELSE
            CALL PENQC('AXIS_LINE_COLOUR',COL)
         ENDIF
         CALL PENQC('AXIS_YEARS_LABEL_QUALITY',QUAL)
         CALL PENQR('AXIS_YEARS_LABEL_HEIGHT',H)
      ENDIF
      NOLABS=0
      CALL MFINDCOLOUR(COL,COLRED,COLGREEN,COLBLUE)
*
*     LABEL CONSTANTS - COLOUR, THICKNESS, LINE_STYLE
*     -----------------------------------------------
      CALL MSETTEXTCOLOUR(COLRED,COLGREEN,COLBLUE)
*
*     SET LABEL CONSTANTS
*     HEIGHT, QUALITY AND ALIGNMENT
*     -----------------------------
      CALL MSETCHARACTERHEIGHT(H)
      CALL PSAVR('$BASIC_HEIGHT',H)
      GRACE=H*0.5
      CALL PSAVR('$BASIC_GRACE',GRACE)
      DMOV=H+GRACE
      IQUAL=1
      IF(QUAL.EQ.'MEDIUM')IQUAL=2
      IF(QUAL.EQ.'HIGH' )IQUAL=3
      CALL MSETTEXTINDEX(IQUAL)
      IF (TICK .EQ. 'ON') THEN
         CALL PENQR('AXIS_TICK_SIZE',TICSIZ)
      ELSE
         TICSIZ=0.
      ENDIF
      TCLABL=0.
*
*     SET FREQUENCY
*     -------------
      CALL PENQI('$AXIS_THINNING_FREQUENCY',ITFREQ)
      CALL PENQI('AXIS_TICK_LABEL_FREQUENCY',LFREQ)
      CALL PENQR('$AXIS_TICK_INTERVAL',TINT)
      INTERV=INT(TINT)
      IF (ITFREQ .EQ. 1) THEN
         IFREQ=LFREQ
      ELSE
         IFREQ=ITFREQ
          WRITE(CTEMP3,'(I3)') ITFREQ
          CALL PERRH2(4111,'MAJOR TICKS COME CLOSER THAN '//
     X        'MIN_GAP. LABELS WILL BE PLOTTED WITH FREQUENCY',
     X         CTEMP3,'WARNING','PAXDLB',IDUMRT)
      ENDIF
*
*     LABEL TYPE = LABEL LIST (DATE/TIME AXIS)
*     ----------------------------------------
      CALL PENQ1C('AXIS_TICK_LABEL_LIST',LABELS,NLABDM,NOLABS)
      IF (NOLABS .GT. NLABDM) THEN
         WRITE(CTEMP4,'(I5)') NLABDM
         CALL PERRH2(4114,'WORKING SPACE EXCEEDED. '//
     X        'AXIS_TICK_LABEL_LIST TRUNCATED AFTER ELEMENT',
     X         CTEMP4,'WARNING','PAXDLB',IDUMRT)
         NOLABS=NLABDM
      ENDIF
      ILABP=0
*
*     LOOP FOR EACH MAJOR LABEL
*     -------------------------
      MXLABS=MIN0(NOTIX,NOLABS)
      JLABL=1
      IF(IREVV.EQ.1)JLABL=MXLABS
      DO 215 I=1,MXLABS
         IF (I .EQ. 1 .AND. FIRST .EQ. 'OFF') GOTO 215
         IF (I .EQ. MXLABS .AND. LAST .EQ. 'OFF') GOTO 215
         IF (I .EQ. MXLABS .AND. LABPOS .EQ. 'INTER_TICK') GOTO 215
         IF ((I-1)/ITFREQ*ITFREQ .EQ. I-1) THEN
            ILABP=ILABP+1
            ILABB=I
            TEXT=LABELS(ILABB)
*
*           PLOT TEXT
*           ---------
            CALL PSAVR('$BASIC_HEIGHT',H)
            GRACE=H*0.5
            CALL PSAVR('$BASIC_GRACE',GRACE)
            CALL PBSTXL(TEXT,TEXLEN,HLAB)
            HOFF=HLAB
            IF(JPLOT.EQ.0)HOFF=0.0
            IF (LABPOS .EQ. 'ON_TICK') THEN
               POS=TIX(I)
            ELSE
               POS=(TIX(I)+TIX(I+1))/2.
            ENDIF
            IBANPL=0
            IF(I.EQ.1)THEN
               XLENGG=ABS((TIX(I+1)-TIX(I)))
               IF(DUNITS.EQ.'HOURS'.AND.HOLAB.EQ.'OFF')THEN
                  XLENGG=(24.0/TINT)*XLENGG
               ENDIF
               IF(AXORI.EQ.'HORIZONTAL')THEN
                  IF((TEXLEN-GRACE).GT.XLENGG)THEN
                     IF((DUNITS.EQ.'HOURS'.OR.DUNITS.EQ.'DAYS').AND.
     X                (JNEWMN(ILABB).GT.0.OR.JNEWYR(ILABB).GT.0))THEN
                        IBANPL=1
                     ELSE
                        GO TO 215
                     ENDIF
                  ENDIF
               ELSE
                  IF((HLAB-GRACE).GT.XLENGG)THEN
                     IF((DUNITS.EQ.'HOURS'.OR.DUNITS.EQ.'DAYS').AND.
     X                (JNEWMN(ILABB).GT.0.OR.JNEWYR(ILABB).GT.0))THEN
                        IBANPL=1
                     ELSE
                        GO TO 215
                     ENDIF
                  ENDIF
               ENDIF
            ENDIF
            IF(I.EQ.MXLABS-1)THEN
               XLENGG=ABS((TIX(I+1)-TIX(I)))
               IF(AXORI.EQ.'HORIZONTAL')THEN
                 IF((TEXLEN-GRACE).GT.XLENGG)THEN
                   IF(LABPOS.EQ.'INTER_TICK'.OR.
     X               LABELS(ILABB+1).NE.' ')GO TO 215
                 ENDIF
               ELSE
                 IF((HLAB-GRACE).GT.XLENGG)THEN
                   IF(LABPOS.EQ.'INTER_TICK'.OR.
     X               LABELS(ILABB+1).NE.' ')GO TO 215
                 ENDIF
               ENDIF
            ENDIF
            CALL MSETCHARACTERHEIGHT(H)
            CALL MSETTEXTINDEX(IQUAL)
*
*           PLOT SUNDAY WITH DIFFERENT COLOUR
*           ---------------------------------
            IF(JPLOT.EQ.1.AND.JNEWDY(I).GE.10000000.AND.
     X         DUNITS.EQ.'DAYS')THEN
               IF(KLOOP.EQ.0)THEN
                  JNEWDY(I)=JNEWDY(I)-10000000
               ENDIF
               IF(COL.EQ.'RED')THEN
                 COL2='BLACK'
               ELSE
                 COL2='RED'
               ENDIF
               CALL MFINDCOLOUR(COL2,COLRED2,COLGREEN2,COLBLUE2)
               CALL MSETTEXTCOLOUR(COLRED2,COLGREEN2,COLBLUE2)
            ELSE
               CALL MSETTEXTCOLOUR(COLRED,COLGREEN,COLBLUE)
            ENDIF
            ADDPOS=0.0
            IF(JPLOT.EQ.1)THEN
             IF((DUNITS.EQ.'MONTHS'.OR.DUNITS.EQ.'YEARS').AND.
     X          MXLABS.EQ.1)THEN
             ELSE
               IF(IBANPL.EQ.0)CALL PAXDTX(TEXT,POS,AXORI,AXPOS,
     X                        TICSIZ,TEXLEN,HLAB,HOFF,XLEN,YLEN,
     X                        SBXPOS,SBYPOS,PGXPOS,PGYPOS,
     X                        PGXLEN,PGYLEN,ADDPOS)
               IF(DUNITS.EQ.'MONTHS'.OR.DUNITS.EQ.'YEARS')THEN
                  KPLOT=0
               ENDIF
               IF (TEXLEN .GT. TCLABL) TCLABL=TEXLEN
             ENDIF
            ENDIF
            TEXT= ' '
*
*           TEST FOR EXTRA LABELS (UNDER MAJOR LABELS)
*           ------------------------------------------
            IF(((DUNITS.NE.'DAYS'.AND.NUMTEX.GT.1).OR.
     X         (DUNITS.NE.'DAYS'.AND.MXLABS.EQ.1).OR.
     X        (DUNITS.EQ.'DAYS'.AND.DAYLAB.EQ.'NUMBER'.AND.
     X        NUMTEX.GT.1).OR.
     X        (DUNITS.EQ.'DAYS'.AND.DAYLAB.EQ.'DAY'.AND.
     X        NUMTEX.GT.1).OR.
     X        (DUNITS.EQ.'DAYS'.AND.DAYLAB.EQ.'BOTH'.AND.
     X        NUMTEX.GT.2)).AND.KLOOP.EQ.0)THEN
              POS=TIX(I)
*
*             UNIT= HOURS (CHECK FOR 'DAY' LABELS
*             -----------------------------------
              IF(DUNITS.EQ.'HOURS'.AND.DAYLAB.NE.'OFF'.AND.
     X          JNEWDY(ILABB).NE.0)THEN
                 TEXT=' '
*
*                SET COLOUR, HEIGHT ETC FOR 'DAYS' LABEL
*                ---------------------------------------
                 IF(PIFSET('AXIS_DAYS_LABEL_COLOUR'))THEN
                    CALL PENQC('AXIS_DAYS_LABEL_COLOUR',COL2)
                 ELSE
                    CALL PENQC('AXIS_LINE_COLOUR',COL2)
                 ENDIF
                 CALL PENQC('AXIS_DAYS_LABEL_QUALITY',QUAL)
                 CALL PENQR('AXIS_DAYS_LABEL_HEIGHT',HH)
                 CALL MFINDCOLOUR(COL2,COLRED,COLGREEN,COLBLUE)
                 CALL MSETTEXTCOLOUR(COLRED,COLGREEN,COLBLUE)
                 CALL MSETCHARACTERHEIGHT(HH)
                 CALL PSAVR('$BASIC_HEIGHT',HH)
                 GRACE=HH*0.5
                 CALL PSAVR('$BASIC_GRACE',GRACE)
                 IF(GRACE.LT.0.2)GRACE=0.2
                 DMOV=HH+GRACE
                 JQUAL=1
                 IF(QUAL.EQ.'MEDIUM')JQUAL=2
                 IF(QUAL.EQ.'HIGH' )JQUAL=3
                 CALL MSETTEXTINDEX(JQUAL)
*
*                EXTRACT INDIVIDUAL MONTH,DAY,YEAR
*                ---------------------------------
                 IY=JNEWDY(ILABB)/10000
                 JM=MOD(JNEWDY(ILABB),10000)
                 IM=JM/100
                 ID=MOD(JM,100)
                 IF(IDDIFF.EQ.0.AND.(ILABP.EQ.1.OR.ILABP.EQ.MXLABS))THEN
*
*                  SAME DAY THROUGHOUT - LABEL IN MIDDLE OF AXIS
*                  ---------------------------------------------
                   IF(DAYLAB.EQ.'BOTH'.OR.DAYLAB.EQ.'DAY')THEN
*
*                    EXTRACT MONTH,DAY,YEAR FOR 1ST LABEL
*                    ------------------------------------
                     IF(DAYLAB.EQ.'BOTH'.AND.AXPOS.EQ.'TOP')THEN
                        TEXT=CDYNUM(ID)
                     ELSE
                        IY=JNEWDY(JLABL)/10000
                        JM=MOD(JNEWDY(JLABL),10000)
                        IM=JM/100
                        ID=MOD(JM,100)
                        CALL PAXDAY(IY,IM,ID,TEXT,INDX)
                     ENDIF
 
                     APOS=XLEN/2.0 - 0.2
                     ADDPOS=ADDPOS+DMOV
                     IF(INDX.EQ.0)THEN
                        IF(COL2.EQ.'RED')THEN
                          COL3='BLACK'
                        ELSE
                          COL3='RED'
                        ENDIF
                        CALL MFINDCOLOUR(COL3,COLRED,COLGREEN,COLBLUE)
                        CALL MSETTEXTCOLOUR(COLRED,COLGREEN,COLBLUE)
                     ENDIF
*
*                    PLOT 'DAY' LABEL
*                    ----------------
                     IF(IBANPL.EQ.0)CALL PAXDTX(TEXT,APOS,AXORI,AXPOS,
     X                           TICSIZ,TEXLEN,HLAB,HOFF,XLEN,YLEN,
     X                           SBXPOS,SBYPOS,PGXPOS,PGYPOS,
     X                           PGXLEN,PGYLEN,ADDPOS)
                      IF(TEXLEN.GT.TCLABL)TCLABL=TEXLEN
                   ENDIF
                   IF(DAYLAB.EQ.'BOTH'.OR.DAYLAB.EQ.'NUMBER')THEN
                     IF(DAYLAB.EQ.'BOTH'.AND.AXPOS.EQ.'TOP')THEN
                        IY=JNEWDY(JLABL)/10000
                        JM=MOD(JNEWDY(JLABL),10000)
                        IM=JM/100
                        ID=MOD(JM,100)
                        CALL PAXDAY(IY,IM,ID,TEXT,INDX)
                     ELSE
                        TEXT=CDYNUM(ID)
                     ENDIF
                     APOS=XLEN/2.0 -0.2
                     IF(DAYLAB.EQ.'BOTH')THEN
                        ADDPOS=ADDPOS+DMOV/2.0
                     ELSE
                        ADDPOS=ADDPOS+DMOV
                     ENDIF
*
*                    PLOT DAY NUMBER
*                    ---------------
                     IF(IBANPL.EQ.0)CALL PAXDTX(TEXT,APOS,AXORI,AXPOS,
     X                           TICSIZ,TEXLEN,HLAB,HOFF,XLEN,YLEN,
     X                           SBXPOS,SBYPOS,PGXPOS,PGYPOS,
     X                           PGXLEN,PGYLEN,ADDPOS)
                    IF(TEXLEN.GT.TCLABL)TCLABL=TEXLEN
                  ENDIF
*
*               MORE THAN ONE DAY ON AXIS
*               -------------------------
                ELSE IF(IDDIFF.EQ.1.AND.JNEWDY(ILABB).NE.0)THEN
                   IF(DAYLAB.EQ.'BOTH'.OR.DAYLAB.EQ.'DAY')THEN
                     CALL PAXDAY(IY,IM,ID,TEXT,INDX)
                     IF(INDX.EQ.0)THEN
                        IF(COL2.EQ.'RED')THEN
                          COL3='BLACK'
                        ELSE
                          COL3='RED'
                        ENDIF
                        CALL MFINDCOLOUR(COL3,COLRED,COLGREEN,COLBLUE)
                        CALL MSETTEXTCOLOUR(COLRED,COLGREEN,COLBLUE)
                     ENDIF
                     ADDPOS=ADDPOS+DMOV
*
*                    PLOT DAY LABEL
*                    --------------
                     IF(IBANPL.EQ.0)CALL PAXDTX(TEXT,POS,AXORI,AXPOS,
     X                           TICSIZ,TEXLEN,HLAB,HOFF,XLEN,YLEN,
     X                           SBXPOS,SBYPOS,PGXPOS,PGYPOS,
     X                           PGXLEN,PGYLEN,ADDPOS)
                      IF(TEXLEN.GT.TCLABL)TCLABL=TEXLEN
                   ENDIF
                   IF(DAYLAB.EQ.'BOTH'.OR.DAYLAB.EQ.'NUMBER')THEN
                     TEXT=CDYNUM(ID)
                     IF(DAYLAB.EQ.'BOTH')THEN
                        ADDPOS=ADDPOS+DMOV/2.0
                     ELSE
                        ADDPOS=ADDPOS+DMOV
                     ENDIF
*
*                    PLOT DAY NUMBER
*                    ---------------
                     IF(IBANPL.EQ.0)CALL PAXDTX(TEXT,POS,AXORI,AXPOS,
     X                           TICSIZ,TEXLEN,HLAB,HOFF,XLEN,YLEN,
     X                           SBXPOS,SBYPOS,PGXPOS,PGYPOS,
     X                           PGXLEN,PGYLEN,ADDPOS)
                      IF(TEXLEN.GT.TCLABL)TCLABL=TEXLEN
                  ENDIF
                ENDIF
             ENDIF
*
*            PLOT MONTHS
*            -----------
             IF((DUNITS.NE.'YEARS'.AND.MONLAB.NE.'OFF'
     X        .AND.JNEWMN(ILABB).NE.0.AND.KPLOT.EQ.1).OR.
     X          (DUNITS.NE.'YEARS'.AND.MXLABS.EQ.1))THEN
                TEXT=' '
                IF(PIFSET('AXIS_MONTHS_LABEL_COLOUR'))THEN
                   CALL PENQC('AXIS_MONTHS_LABEL_COLOUR',COL3)
                ELSE
                   CALL PENQC('AXIS_LINE_COLOUR',COL3)
                ENDIF
                CALL PENQC('AXIS_MONTHS_LABEL_QUALITY',QUAL)
                CALL PENQR('AXIS_MONTHS_LABEL_HEIGHT',HH)
                CALL MFINDCOLOUR(COL3,COLRED,COLGREEN,COLBLUE)
                CALL MSETTEXTCOLOUR(COLRED,COLGREEN,COLBLUE)
                CALL MSETCHARACTERHEIGHT(HH)
                CALL PSAVR('$BASIC_HEIGHT',HH)
                GRACE=HH*0.5
                CALL PSAVR('$BASIC_GRACE',GRACE)
                IF(GRACE.LT.0.2)GRACE=0.2
                DMOV=HH+GRACE
                JQUAL=1
                IF(QUAL.EQ.'MEDIUM')JQUAL=2
                IF(QUAL.EQ.'HIGH' )JQUAL=3
                CALL MSETTEXTINDEX(JQUAL)
                IF(IMYSAM.EQ.1.AND.(ILABP.EQ.1.OR.ILABP.EQ.MXLABS))THEN
*
*               SAME MONTH/YEAR - LABEL IN MIDDLE OF AXIS
*               ---------------------------------------------
                   IF(MONFOR.EQ.'ONE')THEN
                      TEXT(1:1)=EMON(JNEWMN(JLABL))
                      NUM=3
                   ELSE IF(MONFOR.EQ.'THREE')THEN
                      TEXT(1:3)=CMON(JNEWMN(JLABL))
                      NUM=5
                   ELSE IF(MONFOR.EQ.'FULL')THEN
                      TEXT(1:9)=DMON(JNEWMN(JLABL))
                      NUM=11
                   ENDIF
                   APOS=XLEN/2.0 - 0.4
                   IF(ADDPOS.LT.00001.AND.
     X               (DAYLAB.NE.'OFF'.OR.HOLAB.NE.'OFF'))THEN
                     SIZ=1.0
                     IF(HOLAB.NE.'OFF')SIZ=SIZ+1.0
                     IF(DAYLAB.NE.'OFF')SIZ=SIZ+1.0
                     ADDPOS=SIZ*DMOV
                   ELSE
                     ADDPOS=ADDPOS+DMOV
                   ENDIF
*
*                  VERTICAL AXIS - PLOT YEAR AND MONTH ON SEPARATE LINES
*                  -----------------------------------------------------
                   IF(AXORI.EQ.'VERTICAL')THEN
                      APOS=YLEN/2.0
                      CALL PAXDTX(TEXT,APOS,AXORI,AXPOS,
     X                         TICSIZ,TEXLEN,HLAB,HOFF,XLEN,YLEN,
     X                         SBXPOS,SBYPOS,PGXPOS,PGYPOS,
     X                         PGXLEN,PGYLEN,ADDPOS)
                       TEXT=' '
                       NUM=1
                       APOS=APOS-DMOV
                   ENDIF
                   IF(JNEWYR(JLABL).GT.30.AND.JNEWYR(JLABL).LE.99)THEN
                      WRITE(TEXT(NUM:NUM+4),111)JNEWYR(JLABL)
111                   FORMAT('19',I2)
                   ELSE
                      IF(JNEWYR(JLABL).EQ.2000)JNEWYR(JLABL)=0
                      IF(JNEWYR(JLABL).LT.10)THEN
                         WRITE(TEXT(NUM:NUM+4),116)JNEWYR(JLABL)
116                      FORMAT('200',I1)
                      ELSE
                         WRITE(TEXT(NUM:NUM+4),117)JNEWYR(JLABL)
117                      FORMAT('20',I2)
                      ENDIF
                   ENDIF
*
*                  PLOT MONTH LABEL
*                  ----------------
                   CALL PAXDTX(TEXT,APOS,AXORI,AXPOS,
     X                         TICSIZ,TEXLEN,HLAB,HOFF,XLEN,YLEN,
     X                         SBXPOS,SBYPOS,PGXPOS,PGYPOS,
     X                         PGXLEN,PGYLEN,ADDPOS)
                   IF(TEXLEN.GT.TCLABL)TCLABL=TEXLEN
                ELSE IF(IMDIFF.EQ.0.AND.(ILABP.EQ.1.OR.ILABP.EQ.MXLABS))
     X             THEN
*
*               SAME MONTH - LABEL IN MIDDLE OF AXIS
*               ------------------------------------
                   IF(MONFOR.EQ.'ONE')THEN
                      TEXT(1:1)=EMON(JNEWMN(JLABL))
                   ELSE IF(MONFOR.EQ.'THREE')THEN
                      TEXT(1:3)=CMON(JNEWMN(JLABL))
                   ELSE IF(MONFOR.EQ.'FULL')THEN
                      TEXT(1:9)=DMON(JNEWMN(JLABL))
                   ENDIF
                   APOS=XLEN/2.0 - 0.2
                   IF(ADDPOS.LT.00001.AND.
     X               (DAYLAB.NE.'OFF'.OR.HOLAB.NE.'OFF'))THEN
                     SIZ=1.0
                     IF(HOLAB.NE.'OFF')SIZ=SIZ+1.0
                     IF(DAYLAB.NE.'OFF')SIZ=SIZ+1.0
                     ADDPOS=SIZ*DMOV
                   ELSE
                      ADDPOS=ADDPOS+DMOV
                   ENDIF
*
*                  PLOT MONTH LABEL
*                  ----------------
                   CALL PAXDTX(TEXT,APOS,AXORI,AXPOS,
     X                         TICSIZ,TEXLEN,HLAB,HOFF,XLEN,YLEN,
     X                         SBXPOS,SBYPOS,PGXPOS,PGYPOS,
     X                         PGXLEN,PGYLEN,ADDPOS)
                   IF(TEXLEN.GT.TCLABL)TCLABL=TEXLEN
                ELSE IF(IMDIFF.GT.0)THEN
*
*                  CHANGE OF MONTH
*                  ---------------
                   IF(MONFOR.EQ.'ONE')THEN
                      TEXT(1:1)=EMON(JNEWMN(ILABB))
                   ELSE IF(MONFOR.EQ.'THREE')THEN
                      TEXT(1:3)=CMON(JNEWMN(ILABB))
                   ELSE IF(MONFOR.EQ.'FULL')THEN
                      TEXT(1:9)=DMON(JNEWMN(ILABB))
                   ENDIF
                   CALL PBSTXL(TEXT,TEXLEN,HLAB)
                   IF (IMDIFF.EQ.2.AND.I.NE.1.AND.
     X                LABPOS.EQ.'ON_TICK')THEN
                      POS=(TIX(I-1)+TIX(I))/2.
                   ELSE
                      IF(I.EQ.MXLABS)THEN
                         POS=(TIX(I)+TIX(I-1))/2.
                         IF(POS-XLASLB.LT.TEXLEN/2.0+0.2)THEN
                           GO TO 215
                         ENDIF
                      ELSE
                         POS=(TIX(I)+TIX(I+1))/2.
                      ENDIF
                   ENDIF
                   IF(ADDPOS.LT.00001.AND.
     X               (DAYLAB.NE.'OFF'.OR.HOLAB.NE.'OFF'))THEN
                     SIZ=1.0
                     IF(HOLAB.NE.'OFF')SIZ=SIZ+1.0
                     IF(DAYLAB.NE.'OFF')SIZ=SIZ+1.0
                     ADDPOS=SIZ*DMOV
                   ELSE
                     ADDPOS=ADDPOS+DMOV
                   ENDIF
                   IF(JNEWMN(ILABB).NE.99)
     X             CALL PAXDTX(TEXT,POS,AXORI,AXPOS,
     X                         TICSIZ,TEXLEN,HLAB,HOFF,XLEN,YLEN,
     X                         SBXPOS,SBYPOS,PGXPOS,PGYPOS,
     X                         PGXLEN,PGYLEN,ADDPOS)
                   XLASLB=POS
                   IF(TEXLEN.GT.TCLABL)TCLABL=TEXLEN
                ENDIF
             ENDIF
             ENDIF
*
*            LABEL=YEARS
*            -----------
            IF(((YRSLAB.EQ.'ON'.AND.IMYSAM.EQ.0.AND.
     X         JNEWYR(ILABB).NE.0.AND.DUNITS.NE.'YEARS').OR.
     X         (YRSLAB.EQ.'ON'.AND.MXLABS.EQ.1.AND.
     X          DUNITS.EQ.'YEARS')).AND.KLOOP.EQ.0)THEN
*
*             SET COLOUR, HEIGHT ETC FOR 'YEARS' LABELS
*             -----------------------------------------
              IF(PIFSET('AXIS_YEARS_LABEL_COLOUR'))THEN
                 CALL PENQC('AXIS_YEARS_LABEL_COLOUR',COL3)
              ELSE
                 CALL PENQC('AXIS_LINE_COLOUR',COL3)
              ENDIF
              CALL PENQC('AXIS_YEARS_LABEL_QUALITY',QUAL)
              CALL PENQR('AXIS_YEARS_LABEL_HEIGHT',HH)
              TEXT=' '
              CALL MFINDCOLOUR(COL3,COLRED,COLGREEN,COLBLUE)
              CALL MSETTEXTCOLOUR(COLRED,COLGREEN,COLBLUE)
              CALL MSETCHARACTERHEIGHT(HH)
              CALL PSAVR('$BASIC_HEIGHT',HH)
              GRACE=HH*0.5
              CALL PSAVR('$BASIC_GRACE',GRACE)
              IF(GRACE.LT.0.2)GRACE=0.2
              IF(AXORI.EQ.'HORIZONTAL')THEN
                EXTRA=0.0
              ELSE
                EXTRA=TEXLEN/3.0
              ENDIF
              DMOV=HH+GRACE+EXTRA     
              JQUAL=1
              IF(QUAL.EQ.'MEDIUM')JQUAL=2
              IF(QUAL.EQ.'HIGH' )JQUAL=3
              CALL MSETTEXTINDEX(JQUAL)
              IF(IYDIFF.EQ.0.AND.(ILABP.EQ.1.OR.ILABP.EQ.MXLABS))THEN
*
*               SAME YEAR - LABEL IN MIDDLE OF AXIS
*               -----------------------------------
                IF(JNEWYR(JLABL).EQ.2000)JNEWYR(JLABL)=0
                IF(JNEWYR(JLABL).GE.30.AND.JNEWYR(JLABL).LE.99)THEN
                   WRITE(TEXT(1:4),111)JNEWYR(JLABL)
                ELSE
                   IF(JNEWYR(JLABL).LT.10)THEN
                      WRITE(TEXT(1:4),116)JNEWYR(JLABL)
                   ELSE
                      WRITE(TEXT(1:4),117)JNEWYR(JLABL)
                   ENDIF
                ENDIF
                APOS=XLEN/2.0 - 0.2
                IF(AXORI.EQ.'VERTICAL')THEN
                   APOS=YLEN/2.0
                ENDIF
                IF(ADDPOS.LT.00001.AND.(DAYLAB.NE.'OFF'.OR.
     X             HOLAB.NE.'OFF'.OR.MONLAB.NE.'OFF'))THEN
                   SIZ=1.0
                   IF(HOLAB.NE.'OFF')SIZ=SIZ+1.0
                   IF(DAYLAB.NE.'OFF')SIZ=SIZ+1.0
                   IF(MONLAB.NE.'OFF')SIZ=SIZ+1.0
                   ADDPOS=SIZ*DMOV
                ELSE
                   ADDPOS=ADDPOS+DMOV
                ENDIF
                CALL PAXDTX(TEXT,APOS,AXORI,AXPOS,
     X                      TICSIZ,TEXLEN,HLAB,HOFF,XLEN,YLEN,
     X                      SBXPOS,SBYPOS,PGXPOS,PGYPOS,
     X                      PGXLEN,PGYLEN,ADDPOS)
                IF(TEXLEN.GT.TCLABL)TCLABL=TEXLEN
              ELSE IF(IYDIFF.EQ.1.AND.JNEWYR(ILABB).NE.0)THEN
*
*                CHANGE OF YEAR
*                --------------
                IF(JNEWYR(ILABB).EQ.2000)JNEWYR(ILABB)=0
                IF(JNEWYR(ILABB).GE.30.AND.JNEWYR(ILABB).LE.99)THEN
                   WRITE(TEXT(1:4),111)JNEWYR(ILABB)
                ELSE
                   IF(JNEWYR(ILABB).LT.10)THEN
                      WRITE(TEXT(1:4),116)JNEWYR(ILABB)
                   ELSE
                      WRITE(TEXT(1:4),117)JNEWYR(ILABB)
                   ENDIF
                ENDIF
                IF(ADDPOS.LT.00001.AND.(DAYLAB.NE.'OFF'.OR.
     X             HOLAB.NE.'OFF'.OR.MONLAB.NE.'OFF'))THEN
                   SIZ=1.0
                   IF(HOLAB.NE.'OFF')SIZ=SIZ+1.0
                   IF(DAYLAB.NE.'OFF')SIZ=SIZ+1.0
                   IF(MONLAB.NE.'OFF')SIZ=SIZ+1.0
                   ADDPOS=SIZ*DMOV
                ELSE
                   ADDPOS=ADDPOS+DMOV
                ENDIF
                CALL PAXDTX(TEXT,POS,AXORI,AXPOS,
     X                      TICSIZ,TEXLEN,HLAB,HOFF,XLEN,YLEN,
     X                      SBXPOS,SBYPOS,PGXPOS,PGYPOS,
     X                      PGXLEN,PGYLEN,ADDPOS)
                IF(TEXLEN.GT.TCLABL)TCLABL=TEXLEN
             ENDIF
            ENDIF
c          ENDIF
         ENDIF
215   CONTINUE
      CALL PSAVR('$AXIS_TICK_LABEL_MAX_LENGTH',TCLABL)
      RETURN
      END
      SUBROUTINE PAXCHW(ITOT,DUNITS,HGT)
*
*     PAXCHW - CHECK WIDTH OF DATE/AXIS CHARACTERS
*
*     INPUT:
*       ITOT:    NUMBER OF LABELS
*       DUNITS:  AXIS UNITS (HOURS, DAYS, MONTHS OR YEARS)
*       HGT:     HEIGHT OF TEXT
*
**    WRITTEN: P O SULLIVAN 27 NOV 1991
**
**    MODIFIED P O SULLIVAN 17/3/92  (CORR FOR DAYLAB= 'NUMBER '
**
*
      CHARACTER*(*) DUNITS
      CHARACTER TEST*9,TEXT*9,COMP*5,LABPOS*10,DAYLAB*6,MINTIC*3,HRLAB*3
*include <pcomv.h>
      TEST='SEPTEMBER'
*
*     CALCULATE ALLOWED WIDTH FOR ONE LABEL
*     -------------------------------------
      CALL PENQC('AXIS_MINOR_TICK',MINTIC)
      CALL PENQC('AXIS_HOURS_LABEL',HRLAB)
      CALL PENQC('AXIS_TICK_LABEL_POSITION',LABPOS)
      CALL PENQR('AXIS_TICK_INTERVAL',AINT)
      IF(ITOT.LT.2)RETURN
      IF(AINT.LT.0.00005)RETURN
50    ATOT=FLOAT(ITOT)-1.0
      IF(LABPOS.EQ.'ON_TICK')ATOT=ATOT/AINT
      IF(LABPOS.EQ.'INTER_TICK')ATOT=ATOT/AINT
      CALL PENQR('$SUBPAGE_X_LENGTH',XLEN)
      UNITLN=XLEN/ATOT
*
*     FIND MAX NUMBER OF CHARACTERS IN A LABEL
*     ----------------------------------------
      IF(DUNITS.EQ.'HOURS')THEN
        IF(HRLAB.EQ.'OFF')RETURN
        NUM=2
        MINNUM=INT(3.0*AINT +0.05)
      ELSE IF(DUNITS.EQ.'YEARS')THEN
        MINNUM=INT(11.0*AINT +0.05)
        NUM=4
      ELSE IF(DUNITS.EQ.'DAYS')THEN
        CALL PENQC('AXIS_DAYS_LABEL',DAYLAB)
        NUM=3
        MINNUM=INT(3.0*AINT +0.05)
        IF(DAYLAB.EQ.'NUMBER')THEN
           NUM=2
        ELSE
           CALL PENQC('AXIS_DAYS_LABEL_COMPOSITION',COMP)
           IF(COMP.EQ.'ONE')THEN
              NUM=1
              IF(DAYLAB.EQ.'BOTH')NUM=2
           ELSE IF(COMP.EQ.'FULL')THEN
              NUM=9
           ENDIF
        ENDIF
      ELSE IF(DUNITS.EQ.'MONTHS')THEN
        MINNUM=INT(4.0*AINT +0.05)
        NUM=3
        CALL PENQC('AXIS_MONTHS_LABEL_COMPOSITION',COMP)
        IF(COMP.EQ.'ONE')THEN
           NUM=1
        ELSE IF(COMP.EQ.'FULL')THEN
           NUM=9
        ENDIF
      ENDIF
      IF(MINTIC.EQ.'ON')THEN
         CALL PSAVI('AXIS_MINOR_TICK_COUNT',MINNUM)
      ENDIF
      TEXT=' '
      TEXT(1:NUM)=TEST(1:NUM)
      HGT1=HGT
      ICTEST=0
      IHTEST=0
*
*     CHECK WIDTH OF TEXT AGAINST ALLOWED WIDTH
*     IF NOT OK - REDUCE HEIGHT AND REPEAT
*     -----------------------------------------
100   CALL PTXL(TEXT,HGT1,WB3,HB3)
      IF(WB3.LT.UNITLN)THEN
         IF(IHTEST.EQ.1)THEN
            IF(DUNITS.EQ.'HOURS')THEN
               CALL PSAVR('AXIS_HOURS_LABEL_HEIGHT',HGT1)
            ELSE IF(DUNITS.EQ.'DAYS')THEN
               CALL PSAVR('AXIS_DAYS_LABEL_HEIGHT',HGT1)
            ELSE IF(DUNITS.EQ.'MONTHS')THEN
               CALL PSAVR('AXIS_MONTHS_LABEL_HEIGHT',HGT1)
            ELSEIF(DUNITS.EQ.'YEARS')THEN
               CALL PSAVR('AXIS_YEARS_LABEL_HEIGHT',HGT1)
            ENDIF
         ENDIF
         RETURN
      ELSE
*
*        IF HEIGHT TEST ALREADY DONE - SKIP TO REDUCING
*        ----------------------------------------------
200      IF(ICTEST.EQ.0)THEN
            HGT2=HGT1-0.1
            IF(HGT2.GE.0.2)THEN
               IHTEST=1
               ICTEST=0
               HGT1=HGT2
               GO TO 100
            ELSE
               ICTEST=1
               IHTEST=0
               HGT1=HGT
               GO TO 200
            ENDIF
*
*        DAYS LABELS - TRY TO REDUCE LENGTH
*        ----------------------------------
         ELSE IF(DUNITS.EQ.'DAYS')THEN
            ICTEST=0
            IHTEST=0
            IF(DAYLAB.EQ.'NUMBER')THEN
               NUM=2
               TEXT=' '
               TEXT(1:NUM)=TEST(1:NUM)
               HGT2=HGT1-0.1
               IF(HGT2.GE.0.2)THEN
                  IHTEST=1
                  ICTEST=1
                  HGT1=HGT2
                  GO TO 100
               ELSE
                 AINT=AINT+1.0
                 CALL PSAVR('AXIS_TICK_INTERVAL',AINT)
               ENDIF
            ELSE IF(COMP.EQ.'FULL')THEN
               COMP='THREE'
               NUM=3
               TEXT=' '
               TEXT(1:NUM)=TEST(1:NUM)
               CALL PSAVC('AXIS_DAYS_LABEL_COMPOSITION','THREE')
               GO TO 100
            ELSE IF(COMP.EQ.'THREE')THEN
               COMP='ONE'
               NUM=1
               IF(DAYLAB.EQ.'BOTH')NUM=2
               TEXT=' '
               TEXT(1:NUM)=TEST(1:NUM)
               CALL PSAVC('AXIS_DAYS_LABEL_COMPOSITION','ONE')
               GO TO 100
            ELSE
               HGT2=HGT1-0.1
               IF(HGT2.GE.0.2)THEN
                  IHTEST=1
                  ICTEST=1
                  HGT1=HGT2
                  GO TO 100
               ELSE
                 AINT=AINT+1.0
                 CALL PSAVR('AXIS_TICK_INTERVAL',AINT)
               ENDIF
            ENDIF
*
*        MONTHS - TRY REDUCING LENGTH
*        ----------------------------
         ELSE IF(DUNITS.EQ.'MONTHS')THEN
            ICTEST=0
            IHTEST=0
            IF(COMP.EQ.'FULL')THEN
              COMP='THREE'
              NUM=3
              TEXT=' '
              TEXT(1:NUM)=TEST(1:NUM)
              CALL PSAVC('AXIS_MONTHS_LABEL_COMPOSITION','THREE')
              GO TO 100
            ELSE IF(COMP.EQ.'THREE')THEN
              COMP='ONE'
              NUM=1
              TEXT=' '
              TEXT(1:NUM)=TEST(1:NUM)
 
              CALL PSAVC('AXIS_MONTHS_LABEL_COMPOSITION','ONE')
              GO TO 100
            ELSE
               HGT2=HGT1-0.1
               IF(HGT2.GE.0.2)THEN
                  IHTEST=1
                  ICTEST=1
                  HGT1=HGT2
                  GO TO 100
               ELSE
                 AINT=AINT+1.0
                 CALL PSAVR('AXIS_TICK_INTERVAL',AINT)
               ENDIF
            ENDIF
*
*        LABELS OTHER THAN MONTHS AND DAYS
*        - INCREASE TICK INTERVAL
*        ---------------------------------
         ELSE
           AINT=AINT+1.0
           CALL PSAVR('AXIS_TICK_INTERVAL',AINT)
         ENDIF
      ENDIF
*
*     SET MINIMUM HEIGHT
*     ------------------
      IF(IHTEST.EQ.1)THEN
         IF(DUNITS.EQ.'HOURS')THEN
            CALL PSAVR('AXIS_HOURS_LABEL_HEIGHT',HGT1)
         ELSE IF(DUNITS.EQ.'DAYS')THEN
            CALL PSAVR('AXIS_DAYS_LABEL_HEIGHT',HGT1)
         ELSE IF(DUNITS.EQ.'MONTHS')THEN
            CALL PSAVR('AXIS_MONTHS_LABEL_HEIGHT',HGT1)
         ELSEIF(DUNITS.EQ.'YEARS')THEN
            CALL PSAVR('AXIS_YEARS_LABEL_HEIGHT',HGT1)
         ENDIF
      ENDIF
      IF(AINT.LT.5.0)GO TO 50
         IF(DUNITS.EQ.'HOURS')THEN
            CALL PSAVC('AXIS_HOURS_LABEL','OFF')
         ELSE IF(DUNITS.EQ.'DAYS')THEN
            CALL PSAVC('AXIS_DAYS_LABEL','OFF')
         ELSE IF(DUNITS.EQ.'MONTHS')THEN
            CALL PSAVC('AXIS_MONTHS_LABEL','OFF')
         ELSEIF(DUNITS.EQ.'YEARS')THEN
            CALL PSAVC('AXIS_YEARS_LABEL','OFF')
         ENDIF
      RETURN
      END
      SUBROUTINE PAXDAD(IHSTAR,IDSTAR,IMSTAR,IYSTAR,
     X                  JNEWDY,JNEWMN,JNEWYR,IYDIFF,
     X                  IDIM,IFILL,ITYP, J,IMDIFF,ITOT)
 
***    PAXDAD - CALCULATE DAY/MONTH ETC FOR NEW DATE
*
*      INPUT :
*          IHSTAR   CURRENT HOUR
*          IDSTAR      ''   DAY
*          IMSTAR      ''   MONTH
*          IYSTAR      ''   YEAR
 
*      ITYP(UNITS):
*           1  HOURS
*           2  DAYS
*           3 MONTHS
*           4 YEARS
*           JNWDY,JNEWMN,JNEWYR - ARRAYS FOR TEXT
*           IFILL - INDEX TO ABOVE ARRAYS
*           J=1 (FIRST CALL)
*
**     PROGRAMMER: P O SULLIVAN NOV 1991
**
**     MODIFIED: P O SULLIVAN 3-1-92 (ADD 2000 FOR YEAR 2000)
**               P O SULLIVAN 20-8-92 (IMDIFF.EQ.2)
**               P O SULLIVAN 30-9-92 (USE LABPOS)
**               P O SULLIVAN  3-1-93 (USE IMDIFF CORRECTLY)
**               P O SULLIVAN  2-4-96 (YEARS > 1999)
**
*
*include <pcomv.h>
      CHARACTER*10 LABPOS
      DIMENSION JNEWDY(IDIM),JNEWMN(IDIM),JNEWYR(IDIM)
*
*     INITIALISE
*     ----------
      CALL PENQC('AXIS_TICK_LABEL_POSITION',LABPOS)
      ILEAP=0
      IF(MOD((IYSTAR+300),4).EQ.0)ILEAP=1
*
*     ITYP=1  => LABEL= HOURS
*     -----------------------
      IF(ITYP.EQ.1)THEN
*
*        > 24 HOURS +> NEW DAY
*        ---------------------
         IF(IHSTAR.EQ.24)THEN
            IHSTAR=0
            IDSTAR=IDSTAR+1
         ELSE IF(J.EQ.1)THEN
            JNEWDY(IFILL+1)=IDSTAR + IMSTAR*100 +IYSTAR*10000
            JNEWMN(IFILL+1)= IMSTAR
            JNEWYR(IFILL+1)= IYSTAR
            IF(IYSTAR.EQ.0)JNEWYR(IFILL+1)=2000
            RETURN
         ENDIF
      ENDIF
*
*     LABEL= HOURS OR DAYS
*     --------------------
      IF(ITYP.LE.2)THEN
*
*        CHECK FOR NEW MONTH, LEAP YEAR, NEW YEAR ETC
*        FIRST - FEBRUARY?
*        --------------------------------------------
         IF(IDSTAR.GT.28.AND.IMSTAR.EQ.2)THEN
            IF(IDSTAR.EQ.29.AND.ILEAP.EQ.0)THEN
               IDSTAR=1
               IMSTAR=IMSTAR+1
               IF(J.NE.ITOT.AND.IMDIFF.NE.2)THEN
                  JNEWMN(IFILL+1)= IMSTAR
               ENDIF
            ELSE IF(IDSTAR.EQ.30.AND.ILEAP.EQ.1)THEN
               IDSTAR=1
               IMSTAR=IMSTAR+1
               IF(J.NE.ITOT.AND.IMDIFF.NE.2)THEN
                  JNEWMN(IFILL+1)= IMSTAR
               ENDIF
            ENDIF
            IF(J.EQ.1.AND.(IMDIFF.EQ.0.OR.IYDIFF.EQ.0))THEN
               JNEWYR(IFILL+1)=IYSTAR
            ENDIF
*
*        30 DAY MONTHS - APRIL, JUNE, SEPTEMBER AND NOVEMBER
*        ---------------------------------------------------
         ELSE IF(IDSTAR.EQ.31.AND.(IMSTAR.EQ.4.OR.IMSTAR.EQ.6.OR.
     X          IMSTAR.EQ.9.OR.IMSTAR.EQ.11))THEN
            IDSTAR=1
            IMSTAR=IMSTAR+1
            IF(J.NE.ITOT.AND.IMDIFF.NE.2)THEN
               JNEWMN(IFILL+1)= IMSTAR
            ENDIF
            IF(J.EQ.1.AND.(IMDIFF.EQ.0.OR.IYDIFF.EQ.0))THEN
               IF(IYSTAR.NE.0)THEN
                  JNEWYR(IFILL+1)=IYSTAR
               ELSE
                  JNEWYR(IFILL+1)=2000
               ENDIF
            ENDIF
*
*        31 DAY MONTHS - JAN, MAR, MAY, JULY, AUG, OCT AND DEC
*        -----------------------------------------------------
         ELSE IF(IDSTAR.EQ.32.AND.(IMSTAR.EQ.1.OR.IMSTAR.EQ.3.OR.
     X           IMSTAR.EQ.5.OR.IMSTAR.EQ.7.OR.IMSTAR.EQ.8.OR.
     X           IMSTAR.EQ.10.OR.IMSTAR.EQ.12))THEN
            IDSTAR=1
            IMSTAR=IMSTAR+1
            IF(J.NE.ITOT.AND.IMDIFF.NE.2)THEN
               JNEWMN(IFILL+1)= IMSTAR
            ENDIF
*
*           NEW YEAR
*           --------
            IF(IMSTAR.EQ.13)THEN
              IMSTAR=1
              IYSTAR=IYSTAR+1
              IF(IYSTAR.EQ.100)IYSTAR=0
              ILEAP=0
              IF(MOD((IYSTAR+300),4).EQ.0)ILEAP=1
              IF(J.NE.ITOT.AND.IMDIFF.NE.2)THEN
                 IF(IYSTAR.NE.0)THEN
                    JNEWYR(IFILL+1)=IYSTAR
                 ELSE
                    JNEWYR(IFILL+1)=2000
                 ENDIF
                 JNEWMN(IFILL+1)= IMSTAR
              ENDIF
            ENDIF
            IF(J.EQ.1.AND.(IMDIFF.EQ.0.OR.IYDIFF.EQ.0))THEN
               JNEWYR(IFILL+1)=IYSTAR
            ENDIF
*
*        NOT NEW MONTH BUT FIRST TICK - SO LABEL WITH DATE
*        -------------------------------------------------
         ELSE IF(J.EQ.1)THEN
            JNEWDY(IFILL+1)=IDSTAR + IMSTAR*100 +IYSTAR*10000
            IF(IYSTAR.NE.0)THEN
               JNEWYR(IFILL+1)=IYSTAR
            ELSE
               JNEWYR(IFILL+1)=2000
            ENDIF
            JNEWMN(IFILL+1)= IMSTAR
*
*        LAST TICK - LABEL IT IF ONLY TWO MONTHS ON AXIS
*        -----------------------------------------------
         ELSE IF(J.EQ.ITOT)THEN
            IF(IMDIFF.EQ.2)THEN
               IF(LABPOS.EQ.'ON_TICK')THEN
                 IF(IYSTAR.NE.0)THEN
                    JNEWYR(IFILL+1)=IYSTAR
                 ELSE
                    JNEWYR(IFILL+1)=2000
                 ENDIF
                 JNEWMN(IFILL+1)= IMSTAR
               ELSE
                 IF(IYSTAR.NE.0)THEN
                    JNEWYR(IFILL)=IYSTAR
                 ELSE
                    JNEWYR(IFILL)=2000
                 ENDIF
                 JNEWMN(IFILL)= IMSTAR
               ENDIF
            ENDIF
         ENDIF
         IF(ITYP.EQ.1.AND.IHSTAR.EQ.0)THEN
            JNEWDY(IFILL+1)=IDSTAR + IMSTAR*100 +IYSTAR*10000
         ENDIF
      ENDIF
      RETURN
      END
