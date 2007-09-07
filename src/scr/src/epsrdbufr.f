      PROGRAM RDBUFR
C
      IMPLICIT   LOGICAL(L)
C
      PARAMETER (
     I  JPBFLI= 65537,
     I  JPSUP =    9, JPSEC0=    3, JPSEC1 =    40, JPSEC2=64,
     I  JPSEC3=    4, JPSEC4=    2, JPKEY  =    46,
     I  JPELEM=40000, JPVALS=350000, JPCVALS=JPVALS
     I )
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSUP - BUFR SUPPLEMENTARY ARRAY
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSUP  (JPSUP )    I   SUPPLEMENTARY ARRAY
C      NSP001           I
C      NSP002           I
C      NSP003           I
C      NSP004           I
C      NSP005           I
C      NSP006           I
C      NSP007           I
C      NSP008           I
C      NSP009           I
C
                             C O M M O N/COMSUP/
     I NSUP   (JPSUP ),
     I NSP001,  NSP002,  NSP003,  NSP004,  NSP005,  NSP006,  NSP007,
     I NSP008,  NSP009
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSEC0 - BUFR SECTION 0
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC0 (JPSEC0)    I   EXPANDED BUFR SECTION 0 ARRAY
C      NS0001           I
C      NS0002           I
C      NS0003           I
C
C
                             C O M M O N/COMSEC0/
     I NSEC0 (JPSEC0),
     I NS0001,  NS0002,  NS0003
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSEC1 - BUFR SECTION 1
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC1 (JPSEC1)    I   EXPANDED BUFR SECTION 1 ARRAY
C      NS1001           I
C      NS1002           I
C      NS1003           I
C      NS1004           I
C      NS10O5           I
C      NS1006           I
C      NS1007           I
C      NS1008           I
C      NS1009           I
C      NS1010           I
C      NS1011           I
C      NS1012           I
C      NS1013           I
C      NS1014           I
C      NS1015           I
C      NS1016           I
C      NS1017           I
C      NS1018           I
C      NS1019           I
C      NS1020           I
C      NS1021           I
C      NS1022           I
C      NS1023           I
C      NS1024           I
C      NS1025           I
C      NS1026           I
C      NS1027           I
C      NS1028           I
C      NS1029           I
C      NS1030           I
C      NS1031           I
C      NS1032           I
C      NS1033           I
C      NS1034           I
C      NS1035           I
C      NS1036           I
C      NS1037           I
C      NS1038           I
C      NS1039           I
C      NS1040           I
C
                             C O M M O N/COMSEC1/
     I NSEC1 (JPSEC1),
     I NS1001,  NS1002,  NS1003,  NS1004,  NS10O5,  NS1006,  NS1007,
     I NS1008,  NS1009,  NS1010,  NS1011,  NS1012,  NS1013,  NS1014,
     I NS1015,  NS1016,  NS1017,  NS1018,  NS1019,  NS1020,  NS1021,
     I NS1022,  NS1023,  NS1024,  NS1025,  NS1026,  NS1027,  NS1028,
     I NS1029,  NS1030,  NS1031,  NS1032,  NS1033,  NS1034,  NS1035,
     I NS1036,  NS1037,  NS1038,  NS1039,  NS1040
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSEC2 - BUFR SECTION 2
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC2 (JPSEC2)    I   EXPANDED BUFR SECTION 2 ARRAY
C      NS2001           I
C      NS2002           I
C      NS2003           I
C      NS2004           I
C      NS20O5           I
C      NS2006           I
C      NS2007           I
C      NS2008           I
C      NS2009           I
C      NS2010           I
C      NS2011           I
C      NS2012           I
C      NS2013           I
C      NS2014           I
C      NS2015           I
C      NS2016           I
C      NS2017           I
C      NS2018           I
C      NS2019           I
C      NS2020           I
C      NS2021           I
C      NS2022           I
C      NS2023           I
C      NS2024           I
C      NS2025           I
C      NS2026           I
C      NS2027           I
C      NS2028           I
C      NS2029           I
C      NS2030           I
C      NS2031           I
C      NS2032           I
C      NS2033           I
C      NS2034           I
C      NS2035           I
C      NS2036           I
C      NS2037           I
C      NS2038           I
C      NS2039           I
C      NS2040           I
C      NS2041           I
C      NS2042           I
C      NS2043           I
C      NS2044           I
C      NS2045           I
C      NS2046           I
C      NS2047           I
C      NS2048           I
C      NS2049           I
C      NS2050           I
C      NS2051           I
C      NS2052           I
C      NS2053           I
C      NS2054           I
C      NS2055           I
C      NS2056           I
C      NS2057           I
C      NS2058           I
C      NS2059           I
C      NS2060           I
C      NS2061           I
C      NS2062           I
C      NS2063           I
C      NS2064           I
C
                             C O M M O N/COMSEC2/
     I NSEC2  (JPSEC2),
     I NS2001,  NS2002,  NS2003,  NS2004,  NS20O5,  NS2006,  NS2007,
     I NS2008,  NS2009,  NS2010,  NS2011,  NS2012,  NS2013,  NS2014,
     I NS2015,  NS2016,  NS2017,  NS2018,  NS2019,  NS2020,  NS2021,
     I NS2022,  NS2023,  NS2024,  NS2025,  NS2026,  NS2027,  NS2028,
     I NS2029,  NS2030,  NS2031,  NS2032,  NS2033,  NS2034,  NS2035,
     I NS2036,  NS2037,  NS2038,  NS2039,  NS2040,  NS2041,  NS2042,
     I NS2043,  NS2044,  NS2045,  NS2046,  NS2047,  NS2048,  NS2049,
     I NS2050,  NS2051,  NS2052,  NS2053,  NS2054,  NS2055,  NS2056,
     I NS2057,  NS2058,  NS2059,  NS2060,  NS2061,  NS2062,  NS2063
C
C-----------------------------------------------------------------------
C
C*    COMMON COMKEY - BUFR KEY
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NKEY  (JPKEY )    I   EXPANDED RDB KEY
C      NKY001           I
C      NKYTYP           I   OBS. TYPE
C      NKYSBT           I   OBS. SUB-TYPE
C      NKYYR            I   YEAR
C      NKYMON           I   MONTH
C      NKYDAY           I   DAY
C      NKYHR            I   HOUR
C      NKYMIN           I   MINUTE
C      NKYSEC           I   SEC.
C      NKYLNW           I   LON. W
C      NKYLTS           I   LAT. S
C      NKYLNE           I   LON. E
C      NKYLTN           I   LAT. N
C      NKYNUM           I
C      NKYSID           I   STATION ID
C      NKY016           I
C      NKY017           I
C      NKY018           I
C      NKY019           I
C      NKY020           I
C      NKY021           I
C      NKY022           I
C      NKY023           I
C      NKY024           I
C      NKY025           I
C      NKY026           I
C      NKY027           I
C      NKY028           I
C      NKY029           I
C      NKY030           I
C      NKY031           I
C      NKY032           I
C      NKY033           I
C      NKY034           I
C      NKY035           I
C      NKY036           I
C      NKY037           I
C      NKY038           I
C      NKY039           I
C      NKY040           I
C      NKY041           I
C      NKY042           I
C      NKY043           I
C      NKY044           I
C      NKY045           I
C      NKY046           I
C
                             C O M M O N/COMKEY/
     I NKEY   (JPKEY ),
     I NKY001,  NKYTYP,  NKYSBT,  NKYYR ,  NKYMON,  NKYDAY,  NKYHR ,
     I NKYMIN,  NKYSEC,  NKYLNW,  NKYLTS,  NKYLNE,  NKYLTN,  NKYNUM,
     I NKYSID,  NKY016,  NKY017,  NKY018,  NKY019,  NKY020,  NKY021,
     I NKY022,  NKY023,  NKY024,  NKY025,  NKY026,  NKY027,  NKY028,
     I NKY029,  NKY030,  NKY031,  NKY032,  NKY033,  NKY034,  NKY035,
     I NKY036,  NKY037,  NKY038,  NKY039,  NKY040,  NKY041,  NKY042,
     I NKY043,  NKY044,  NKY045,  NKY046
C
C-----------------------------------------------------------------------
C
C*    COMMON COMXPB - EXPANDED BUFR NON-CHARACTER PARAMETERS
C
C          JAN HASELER     ECMWF     6/3/92
C
      COMMON/COMXPB/
     I NTDLST(JPELEM), NTDLEN ,
     I NTDEXP(JPELEM), NTDEXL ,
     R VALUES(JPVALS)
C
C-----------------------------------------------------------------------
C
C*    COMMON COMXPC - EXPANDED BUFR CHARACTER PARAMETERS
C
C          JAN HASELER     ECMWF     3/4/92
C
      COMMON/COMXPC/
     C CNAMES(JPELEM),     CUNITS(JPELEM),     CVALS(JPCVALS)
C
      CHARACTER*80  CVALS
      CHARACTER*64  CNAMES
      CHARACTER*24  CUNITS
C
C-----------------------------------------------------------------------
C
C
C*    COMMON COMDIA - DIAGNOSTIC PARAMETERS
C
C          D. VASILJEVIC    ECMWF     6/3/92
C
      COMMON/COMDIA/
     I NOFILES     , NCOUNLIM(10), NCOUNINT(11) , NCOUNIN (10) 
C
C-----------------------------------------------------------------------
C
      CHARACTER*1 CLMOD1
      CHARACTER*18 CLFDIN
      DIMENSION IBUFI(JPBFLI),IDDR(16)
 

      CHARACTER*40  TCNAME
      CHARACTER*8  DATE
      INTEGER  KDATE,KHOUR,KTCTYPE,N
      REAL XLAT,XLON,XPRES
C
C-----------------------------------------------------------------------
C
C*       1.        READ AND EXPAND A FEEDBACK RECORD
C                  ---------------------------------
C
 1    CONTINUE
C
      CLMOD1 ='r'
      IFDIN=1
      CLFDIN='BUFRFILE_SPLIT'
      IOUT =6
      IIN  =5
      ilenmax = 0
C
C*          1.0    PRESET
 100  CONTINUE
      IPBFLI  = JPBFLI
      INOBYTES= 4
      NOFILES = 1
C
      DO 1001  JSET = 1  ,  10
      NCOUNIN (JSET) = 0
      NCOUNINT(JSET) = 0
      NCOUNLIM(JSET) = 99999
 1001 CONTINUE
      NCOUNINT(  11) = 0

C*          1.0.2  SETUP: BUFR FORMAT/MASKING CONSTANTS
 102  CONTINUE
      CALL SETBUFRF
      CALL SETNUM
      CALL BUPRQ(0,1,0)
      IPAKET  = 0
      ISINGLE = 0
      IPAKPSIN= IPAKET+ISINGLE
      IFILNO  = 0
C
C*          1.0.3  LOOP OVER FILES
C
 103  CONTINUE
      IFILNO= IFILNO+1
      IF(IFILNO.GT.NOFILES)                    GO TO 150
      PRINT *,' FILE NO.: ',IFILNO
      IRET   = 0
      CALL PBOPEN(IFDIN  ,CLFDIN  ,CLMOD1,IRET)
      IF(IRET.NE.0)                      THEN
         WRITE(IOUT,'(''0COULD NOT OPEN INPUT BUFR FILE'')')
         WRITE(IOUT,'('' RETURN CODE: '',I10)') IRET
         WRITE(IOUT,'('' FILE UNIT  : '',I10)') IFDIN
         WRITE(IOUT,'('' FILE NAME  : '',A)')   CLDBIN
         CALL ENDRUN
      ENDIF
C
      ILENIN = 2 * INOBYTES
      ILENOUT= ILENIN
      IRET   = 0
      CALL PBREAD(IFDIN,IBUFI,ILENIN,IRET)
      IF(IRET.LT.-1)                      THEN
         WRITE(IOUT,'(''0COULD NOT READ INPUT BUFR FILE DDR'')')
         WRITE(IOUT,'('' RETURN CODE: '',I10)') IRET
         WRITE(IOUT,'('' FILE UNIT  : '',I10)') IFDIN
         WRITE(IOUT,'('' FILE NAME  : '',A)')   CLFDIN
         CALL ENDRUN
      ELSE IF(IRET.EQ.-1)                 THEN
         GO TO 140
      ENDIF
      ILENOUT  = IRET / INOBYTES
      IF(ILENOUT.EQ.2) THEN
         CALL GBYTES(IBUFI,IDDR,0,INOBYTES,0,16)
         IF(IDDR(1).EQ.16)     THEN
            WRITE(IOUT,'(''0BUFR FILE DDR PRESENT'')')
            GO TO 110
         ELSE
            WRITE(IOUT,'(''0INPUT BUFR FILE DDR NOT PRESENT'')')
            IRET   = 0
            CALL PBSEEK(IFDIN,0,0,IRET)
            IF(IRET.NE.0)                      THEN
               WRITE(IOUT,'(''0COULD NOT REPOSITION INPUT BUFR FILE'')')
               WRITE(IOUT,'('' RETURN CODE: '',I10)') IRET
               WRITE(IOUT,'('' FILE UNIT  : '',I10)') IFDIN
               WRITE(IOUT,'('' FILE NAME  : '',A)')   CLFDIN
               CALL ENDRUN
            ENDIF
         ENDIF
      ELSE
         WRITE(IOUT,'(''0INPUT BUFR FILE DDR NOT PRESENT'')')
         IRET   = 0
         CALL PBSEEK(IFDIN,0,0,IRET)
         IF(IRET.NE.0)                      THEN
            WRITE(IOUT,'(''0COULD NOT REPOSITION INPUT BUFR FILE'')')
            WRITE(IOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(IOUT,'('' FILE UNIT  : '',I10)') IFDIN
            WRITE(IOUT,'('' FILE NAME  : '',A)')   CLFDIN
            CALL ENDRUN
         ENDIF
      ENDIF
C
      IREC    = 0
      IREP    = 0
C
C*          1.1    READ NEXT RECORD
C
 110  CONTINUE
C     PRINT *,' IREC ',IREC
      ILENIN = IPBFLI * INOBYTES
      ILENOUT= ILENIN
      IRET   = 0
      CALL PBBUFR(IFDIN,IBUFI,ILENIN,ILENOUT,IRET)
      IF(IRET.LT.-1)                        THEN
         WRITE(IOUT,'(''0COULD NOT READ INPUT BUFR RECOERD'')')
         WRITE(IOUT,'('' RETURN CODE: '',I10)') IRET
         WRITE(IOUT,'('' FILE UNIT  : '',I10)') IFDIN
         WRITE(IOUT,'('' FILE NAME  : '',A)')   CLFDIN
         WRITE(IOUT,'('' REC. NO.   : '',I10)') IREC+1
         CALL ENDRUN
      ELSE IF(IRET.EQ.-1)                 THEN
         GO TO 140
      ELSE
         ILENOUT = ILENOUT / INOBYTES
         ILENOUT = ILENOUT + 1
      ENDIF
      if(ILENOUT.gt.ilenmax) ilenmax = ILENOUT
C
C*          1.2    EXPAND BUFR
 120  CONTINUE
C     IF(IREC+1.NE.3355) go to 130
      IERR=0
      CALL BUS012(ILENout,IBUFI,NSUP,NSEC0,NSEC1,NSEC2,IERR)
      IF(IERR.NE.0) THEN
         WRITE(IOUT,'('' ERROR EXPANDING BUFR SECTIONS 0 1 AND 2'')')
         WRITE(IOUT,'('' IERR = '',I10)') IERR
         DO 1201 JCON = 1,10
         WRITE(IOUT,'('' OBS. TYPE:'',I3,'' PROCESSED:'',I6)')
     1         JCON,NCOUNIN (JCON)
 1201    CONTINUE
         CALL ENDRUN
      ENDIF
      ITYPE =NSEC1(6)
      ISUBTP=NSEC1(7)

C
C*          1.2.1  MULTIPLE REPORTS
 121  CONTINUE
!     PRINT *,' NSUP(6) ',NSUP(6)
      IPAKPSIN=IPAKPSIN+1
      IREP = IREP + NSUP(6)
      IF(NSUP(6).GT.1)    THEN
         IPAKET = IPAKET + 1
!        print *,' yes ',ITYPE,ISUBTP
      ELSE
         ISINGLE = ISINGLE + 1
      ENDIF
      CALL REPBUFR(ILENout,IBUFI,IFDIN,IPAKPSIN,IPAKET,ISINGLE)
C
C*          1.3    GO FOR NEXT REPORT
 130  CONTINUE
      IREC = IREC + 1
C     print *,IREC,irep,NSUP(6),NCOUNINT(9),NCOUNIN(9),IFDIN
      GO TO 110
C
C*          1.4    END OF FILE
 140  CONTINUE
C
C*          1.4.1  GO FOR NEXT FILE
 141  CONTINUE
      PRINT *,' GO FOR NEXT FILE ',IFDIN
      GO TO 103
C
C*          1.5    PRINT
 150  CONTINUE
 1501 CONTINUE
      WRITE(IOUT,'('' UNKNOWN TYPES/SUBTYPES:'',I10)') NCOUNINT(11)
C
C***  write data for TC targeting
C
C
      open(unit=10,file='ts_list')
      write(10,*) IREC
      rewind(20)
      do i=1,irec
        read(20,*) TCNAME
        read(20,*) DATE,KHOUR
        read(20,*) KTCTYPE
        read(20,*) XLAT,XLON
        read(20,*) XPRES    
        read(20,*) N
      
        write(10,*) TCNAME
        write(10,*) DATE,KHOUR
        write(10,*) KTCTYPE
        write(10,*) XLAT,XLON
        write(10,*) XPRES
        write(10,*) N
      enddo
      
      close(10)

      STOP
      END
      SUBROUTINE SETNUM
C
C**** SUBROUTINE SETNUM - NUMERICAL CONSTANTS
C
C        D. VASILJEVIC    ECMWF   17/10/1984
C
C     PURPOSE
C     -------
C
C        SET NUMERICAL CONSTANTS
C
C**   INTERFACE
C     ---------
C
C        SETNUM IS CALLED BY PROGRAM PREOB
C
C     METHOD
C     ------
C
C        NECESSARY NUMERICAL CONSTANTS ARE KEPT IN COMMON/NUMCON/.
C
C-----------------------------------------------------------------------
C
      IMPLICIT   LOGICAL(L)
C
C*    COMMON NUMCON - NUMERICAL CONSTANTS
C*                    DEFINED IN SUBROUTINE SETNUM
C
C        D. VASILJEVIC     ECMWF    19/10/1984
C
C     NAME          TYPE           MEANING
C     ----          ----           -------
C     NOBITS          I    NO. OF BITS IN COMPUTER'S WORD
C     NBITS (60)      I    MASKING CONSTANTS
C
                             C O M M O N/NUMCON/
     1 NOBITS,   NBITS (     60)
C
C-----------------------------------------------------------------------
C
C
C*       1.       NUMERICAL CONSTANTS (FIRST ORDER)
C                 ---------------------------------
C
C
C*          1.1   NO. OF BITS IN COMPUTER WORD AND MASKING CONSTANTS
C
                             D A T A
     1 NOBITS/ 32   /
C
C*
C-----------------------------------------------------------------------
C
C        2.       RETURN
C                 ------
C
      RETURN
      END

      SUBROUTINE REPBUFR(KLEN,KBUF,KFDIN,KPAKPSIN,KPAKET,KSINGLE)
C
      IMPLICIT   LOGICAL(L)
C
      PARAMETER (
     I  JPBFLI= 65537,
     I  JPSUP =    9, JPSEC0=    3, JPSEC1 =    40, JPSEC2=64,
     I  JPSEC3=    4, JPSEC4=    2, JPKEY  =    46,
     I  JPELEM=20000, JPVALS=350000, JPCVALS=JPVALS
     I )
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSUP - BUFR SUPPLEMENTARY ARRAY
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSUP  (JPSUP )    I   SUPPLEMENTARY ARRAY
C      NSP001           I
C      NSP002           I
C      NSP003           I
C      NSP004           I
C      NSP005           I
C      NSP006           I
C      NSP007           I
C      NSP008           I
C      NSP009           I
C
                             C O M M O N/COMSUP/
     I NSUP   (JPSUP ),
     I NSP001,  NSP002,  NSP003,  NSP004,  NSP005,  NSP006,  NSP007,
     I NSP008,  NSP009
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSEC0 - BUFR SECTION 0
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC0 (JPSEC0)    I   EXPANDED BUFR SECTION 0 ARRAY
C      NS0001           I
C      NS0002           I
C      NS0003           I
C
C
                             C O M M O N/COMSEC0/
     I NSEC0 (JPSEC0),
     I NS0001,  NS0002,  NS0003
C
C-----------------------------------------------------------------------
C
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSEC1 - BUFR SECTION 1
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC1 (JPSEC1)    I   EXPANDED BUFR SECTION 1 ARRAY
C      NS1001           I
C      NS1002           I
C      NS1003           I
C      NS1004           I
C      NS10O5           I
C      NS1006           I
C      NS1007           I
C      NS1008           I
C      NS1009           I
C      NS1010           I
C      NS1011           I
C      NS1012           I
C      NS1013           I
C      NS1014           I
C      NS1015           I
C      NS1016           I
C      NS1017           I
C      NS1018           I
C      NS1019           I
C      NS1020           I
C      NS1021           I
C      NS1022           I
C      NS1023           I
C      NS1024           I
C      NS1025           I
C      NS1026           I
C      NS1027           I
C      NS1028           I
C      NS1029           I
C      NS1030           I
C      NS1031           I
C      NS1032           I
C      NS1033           I
C      NS1034           I
C      NS1035           I
C      NS1036           I
C      NS1037           I
C      NS1038           I
C      NS1039           I
C      NS1040           I
C
                             C O M M O N/COMSEC1/
     I NSEC1 (JPSEC1),
     I NS1001,  NS1002,  NS1003,  NS1004,  NS10O5,  NS1006,  NS1007,
     I NS1008,  NS1009,  NS1010,  NS1011,  NS1012,  NS1013,  NS1014,
     I NS1015,  NS1016,  NS1017,  NS1018,  NS1019,  NS1020,  NS1021,
     I NS1022,  NS1023,  NS1024,  NS1025,  NS1026,  NS1027,  NS1028,
     I NS1029,  NS1030,  NS1031,  NS1032,  NS1033,  NS1034,  NS1035,
     I NS1036,  NS1037,  NS1038,  NS1039,  NS1040
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSEC2 - BUFR SECTION 2
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC2 (JPSEC2)    I   EXPANDED BUFR SECTION 2 ARRAY
C      NS2001           I
C      NS2002           I
C      NS2003           I
C      NS2004           I
C      NS20O5           I
C      NS2006           I
C      NS2007           I
C      NS2008           I
C      NS2009           I
C      NS2010           I
C      NS2011           I
C      NS2012           I
C      NS2013           I
C      NS2014           I
C      NS2015           I
C      NS2016           I
C      NS2017           I
C      NS2018           I
C      NS2019           I
C      NS2020           I
C      NS2021           I
C      NS2022           I
C      NS2023           I
C      NS2024           I
C      NS2025           I
C      NS2026           I
C      NS2027           I
C      NS2028           I
C      NS2029           I
C      NS2030           I
C      NS2031           I
C      NS2032           I
C      NS2033           I
C      NS2034           I
C      NS2035           I
C      NS2036           I
C      NS2037           I
C      NS2038           I
C      NS2039           I
C      NS2040           I
C      NS2041           I
C      NS2042           I
C      NS2043           I
C      NS2044           I
C      NS2045           I
C      NS2046           I
C      NS2047           I
C      NS2048           I
C      NS2049           I
C      NS2050           I
C      NS2051           I
C      NS2052           I
C      NS2053           I
C      NS2054           I
C      NS2055           I
C      NS2056           I
C      NS2057           I
C      NS2058           I
C      NS2059           I
C      NS2060           I
C      NS2061           I
C      NS2062           I
C      NS2063           I
C      NS2064           I
C
                             C O M M O N/COMSEC2/
     I NSEC2  (JPSEC2),
     I NS2001,  NS2002,  NS2003,  NS2004,  NS20O5,  NS2006,  NS2007,
     I NS2008,  NS2009,  NS2010,  NS2011,  NS2012,  NS2013,  NS2014,
     I NS2015,  NS2016,  NS2017,  NS2018,  NS2019,  NS2020,  NS2021,
     I NS2022,  NS2023,  NS2024,  NS2025,  NS2026,  NS2027,  NS2028,
     I NS2029,  NS2030,  NS2031,  NS2032,  NS2033,  NS2034,  NS2035,
     I NS2036,  NS2037,  NS2038,  NS2039,  NS2040,  NS2041,  NS2042,
     I NS2043,  NS2044,  NS2045,  NS2046,  NS2047,  NS2048,  NS2049,
     I NS2050,  NS2051,  NS2052,  NS2053,  NS2054,  NS2055,  NS2056,
     I NS2057,  NS2058,  NS2059,  NS2060,  NS2061,  NS2062,  NS2063
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSEC3 - BUFR SECTION 3
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC3 (JPSEC3)    I   EXPANDED BUFR SECTION 3 ARRAY
C      NS3001           I
C      NS3002           I
C      NS3003           I
C      NS3004           I
C       NCMPBBP         I   COMPRESSION FLAG BIT POSITION
C
                             C O M M O N/COMSEC3/
     I NSEC3 (JPSEC3),
     I NS3001,  NS3002,  NS3003,  NS3004,
     I                            NCMPBBP
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSEC4 - BUFR SECTION 4
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC4 (JPSEC4)    I   EXPANDED BUFR SECTION 4 ARRAY
C      NS4001           I
C      NS4002           I
C
                             C O M M O N/COMSEC4/
     I NSEC4 (JPSEC4),
     I NS4001,  NS4002
C
C-----------------------------------------------------------------------
C
C*    COMMON COMKEY - BUFR KEY
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NKEY  (JPKEY )    I   EXPANDED RDB KEY
C      NKY001           I
C      NKYTYP           I   OBS. TYPE
C      NKYSBT           I   OBS. SUB-TYPE
C      NKYYR            I   YEAR
C      NKYMON           I   MONTH
C      NKYDAY           I   DAY
C      NKYHR            I   HOUR
C      NKYMIN           I   MINUTE
C      NKYSEC           I   SEC.
C      NKYLNW           I   LON. W
C      NKYLTS           I   LAT. S
C      NKYLNE           I   LON. E
C      NKYLTN           I   LAT. N
C      NKYNUM           I
C      NKYSID           I   STATION ID
C      NKY016           I
C      NKY017           I
C      NKY018           I
C      NKY019           I
C      NKY020           I
C      NKY021           I
C      NKY022           I
C      NKY023           I
C      NKY024           I
C      NKY025           I
C      NKY026           I
C      NKY027           I
C      NKY028           I
C      NKY029           I
C      NKY030           I
C      NKY031           I
C      NKY032           I
C      NKY033           I
C      NKY034           I
C      NKY035           I
C      NKY036           I
C      NKY037           I
C      NKY038           I
C      NKY039           I
C      NKY040           I
C      NKY041           I
C      NKY042           I
C      NKY043           I
C      NKY044           I
C      NKY045           I
C      NKY046           I
C
                             C O M M O N/COMKEY/
     I NKEY   (JPKEY ),
     I NKY001,  NKYTYP,  NKYSBT,  NKYYR ,  NKYMON,  NKYDAY,  NKYHR ,
     I NKYMIN,  NKYSEC,  NKYLNW,  NKYLTS,  NKYLNE,  NKYLTN,  NKYNUM,
     I NKYSID,  NKY016,  NKY017,  NKY018,  NKY019,  NKY020,  NKY021,
     I NKY022,  NKY023,  NKY024,  NKY025,  NKY026,  NKY027,  NKY028,
     I NKY029,  NKY030,  NKY031,  NKY032,  NKY033,  NKY034,  NKY035,
     I NKY036,  NKY037,  NKY038,  NKY039,  NKY040,  NKY041,  NKY042,
     I NKY043,  NKY044,  NKY045,  NKY046
C
C-----------------------------------------------------------------------
C
C*    COMMON COMXPB - EXPANDED BUFR NON-CHARACTER PARAMETERS
C
C          JAN HASELER     ECMWF     6/3/92
C
      COMMON/COMXPB/
     I NTDLST(JPELEM),     NTDLEN,
     I NTDEXP(JPELEM),     NTDEXL,
     R VALUES(JPVALS)
C
C-----------------------------------------------------------------------
C
C*    COMMON COMXPC - EXPANDED BUFR CHARACTER PARAMETERS
C
C          JAN HASELER     ECMWF     3/4/92
C
      COMMON/COMXPC/
     C CNAMES(JPELEM),     CUNITS(JPELEM),     CVALS(JPCVALS)
C
      CHARACTER*80  CVALS
      CHARACTER*64  CNAMES
      CHARACTER*24  CUNITS
C
C-----------------------------------------------------------------------
C
C
C*    COMMON COMDIA - DIAGNOSTIC PARAMETERS
C
C          D. VASILJEVIC    ECMWF     6/3/92
C
      COMMON/COMDIA/
     I NOFILES     , NCOUNLIM(10),  NCOUNINT(11), NCOUNIN (10)
C
C-----------------------------------------------------------------------
C
      DIMENSION KBUF(KLEN)
      DIMENSION IBOXR(80000),VALS(80000)
      CHARACTER*64 CBOXN(20000)
      CHARACTER*24 CBOXU(20000)
      
      CHARACTER*8 DATE
C
C-----------------------------------------------------------------------
C
C*       1.        EXPAND A BUFR REPORT
C                  --------------------
C
 1    CONTINUE
C
C*          1.1    PRESET
C
 110  CONTINUE
      IOUT =6
C
C*          1.2    EXPAND BUFR
 120  CONTINUE
      IERR=0
      CALL BUS012(KLEN,KBUF,NSUP,NSEC0,NSEC1,NSEC2,IERR)
C     read(36) NSUP,NSEC0,NSEC1,NSEC2 
C     rewind 36  
      IF(IERR.NE.0) THEN
         WRITE(IOUT,'('' ERROR EXPANDING BUFR SECTIONS 0 1 AND 2'')')
         WRITE(IOUT,'('' IERR = '',I10)') IERR
         DO 1201 JCON = 1,10
         WRITE(IOUT,'('' OBS. TYPE:'',I3,'' PROCESSED:'',I6)')
     1         JCON,NCOUNIN(JCON)
 1201    CONTINUE
         CALL ENDRUN
      ENDIF
C
C*          1.2.1  DIMENSIONS
 121  CONTINUE
      IDIM2=NSUP(6)
      IDIM1=JPVALS/IDIM2
      IF (IDIM1.GT.JPELEM) THEN
         IDIM1=JPELEM 
      ENDIF
C
C*          1.2.2  EXPANSION
C
 122  CONTINUE
      CALL BUFREX(KLEN,KBUF,NSUP,NSEC0,NSEC1,NSEC2,NSEC3,NSEC4,
     1            IDIM1,CNAMES,CUNITS,JPVALS,VALUES,CVALS,IERR )
      IF(IERR.NE.0) THEN
         WRITE(IOUT,'('' ERROR EXPANDING BUFR RECORD'')')
         WRITE(IOUT,'('' IDIM1= '',I10)') IDIM1
         WRITE(IOUT,'('' IERR = '',I10)') IERR
         DO 1221 JCON = 1,10
         WRITE(IOUT,'('' OBS. TYPE:'',I3,'' PROCESSED:'',I6)')
     1         JCON,NCOUNIN(JCON)
 1221    CONTINUE
         CALL ENDRUN
      ENDIF
C
C*          1.3    EXTRACT BUFR DESCRIPTORS
 130  CONTINUE
      CALL BUSEL(NTDLEN,NTDLST,NTDEXL,NTDEXP,IERR)
      IF(IERR.NE.0) THEN
         WRITE(IOUT,'('' ERROR EXTRACTING BUFR DESCRIPTORS'')')
         WRITE(IOUT,'('' IERR = '',I10)') IERR
         DO 1301 JCON = 1,10
         WRITE(IOUT,'('' OBS. TYPE:'',I3,'' PROCESSED:'',I6)')
     1         JCON,NCOUNIN(JCON)
 1301    CONTINUE
         CALL ENDRUN
      ENDIF

C
C-----------------------------------------------------------------------
C
C*       2.        ALL KNOWN BUFR TYPES
C                  --------------------
C
C*          2.1    NSEC1(6)=BUFR TYPE; NSEC1(7)=BUFR SUB-TYPE
 210  CONTINUE
      ITYPE =NSEC1(6)
      ISUBTP=NSEC1(7)

C*          2.9    TROPICAL STORM

      IF(ITYPE.EQ.7) THEN
         IF(ISUBTP.EQ.31) THEN
           GO TO 310
         ENDIF
      ENDIF
C*
C-----------------------------------------------------------------------
C
C*       3.        PRINT REPORT
C                  ------------
C
C*          3.1    PRINT SECTIONS 0 AND 1
 310  CONTINUE

C
C*          3.2    EXPAND AND PRINT REPORTS DATA BASE (RDB) KEY
 320  CONTINUE
      CALL BUUKEY(NSEC1,NSEC2,NKEY,NSUP,IERR)
      IF(IERR.NE.0) THEN
         WRITE(IOUT,'('' ERROR EXPANDING KEY'')')
         WRITE(IOUT,'('' IERR = '',I10)') IERR
         DO 3201 JCON = 1,10
         WRITE(IOUT,'('' OBS. TYPE:'',I3,'' PROCESSED:'',I6)')
     1         JCON,NCOUNIN(JCON)
 3201    CONTINUE
         CALL ENDRUN
      ENDIF
cj      IF(.NOT.LPRBOX)  THEN
         CALL BUPRS2(NSUP,NKEY)
cj      ENDIF
C
C*          3.3    PRINT BUFR DESCRIPTORS
 330  CONTINUE
cj      IF(.NOT.LPRBOX)  THEN
         CALL BUPRS3(NSEC3,NTDLEN,NTDLST,NTDEXL,NTDEXP,JPELEM,CNAMES)
cj      ENDIF
C
C*          3.4    PRINT BUFR DATA
 340  CONTINUE
      IFIRST=1
      ILAST =1

      CALL BUPRT(0,IFIRST,ILAST,IDIM1,CNAMES,CUNITS,CVALS,JPVALS,
     1              VALUES,NSUP,NSEC1,IERR)

      write(*,*) 'write relevant cyclone targeting data'

      i_008005=0
      do i=1,NTDEXL
        if(NTDEXP(i).eq.001025) i_001025=i
        if(NTDEXP(i).eq.004001) i_004001=i
        if(NTDEXP(i).eq.004002) i_004002=i
        if(NTDEXP(i).eq.004003) i_004003=i
        if(NTDEXP(i).eq.004004) i_004004=i
        if(NTDEXP(i).eq.019001) i_019001=i
        if(NTDEXP(i).eq.005002) i_005002=i
        if(NTDEXP(i).eq.006002) i_006002=i
        if((NTDEXP(i).eq.008005).and.(i_008005==0)) i_008005=i
      end do
!      date=values(4)*10000 + values(5)*100 + values(6)

      DATE(1:8)='00000000'
      
      WRITE(DATE(1:4),9997) int(values(i_004001))
      IF ( INT(VALUES(i_004002))< 10 ) THEN
        WRITE(DATE(6:6),9998) int(values(i_004002))
      ELSE
        WRITE(DATE(5:6),9999) int(values(i_004002))
      ENDIF
      IF ( INT(VALUES(i_004003))< 10 ) THEN
        WRITE(DATE(8:8),9998) int(values(i_004003))
      ELSE
        WRITE(DATE(7:8),9999) int(values(i_004003))
      ENDIF
9997  FORMAT(I4)
9998  FORMAT(I1)
9999  FORMAT(I2)

      
      write(*,*) CVALS(2) 
      write(*,*) DATE,int(values(i_004004))
      write(*,*) int(values(i_019001))
      write(*,*) values(i_005002),values(i_006002)
      write(*,*) values(i_008005 + 1)/100.
      write(*,*) 1

      write(20,*) CVALS(2) 
      write(20,*) DATE,int(values(i_004004))
      write(20,*) int(values(i_019001))
      write(20,*) values(i_005002),values(i_006002)
      write(20,*) values(i_008005 + 1)/100.
      write(20,*) 1

      IF(IERR.NE.0) THEN
          WRITE(IOUT,'('' ERROR PRINTING VALUES'')')
          WRITE(IOUT,'('' IERR = '',I10)') IERR
          DO 3401 JCON = 1,10
            WRITE(IOUT,'('' OBS. TYPE:'',I3,'' PROCESSED:'',I6)')
     1            JCON,NCOUNIN(JCON)
 3401     CONTINUE
          CALL ENDRUN
      ENDIF

      RETURN
      END
      SUBROUTINE CHAREA(KEXPL,KEXP,PVAL,LDOK)
C
C**** SUBROUTINE CHAREA - CHECK IF OBS. WITHIN A REQUIRED AREA
C
C        D. VASILJEVIC     ECMWF     21/7/92
C
C     PURPOSE
C     -------
C
C        SEE IF AN OBSERVATION IS WITHIN AN AREA
C
C**   INTERFACE
C     ---------
C
C        CALL CHAREA(KEXPL,KEXP,PVAL,LDOK) 
C
C     WHERE KTYPE         = OBS. TYPE
C           KSUBTP        = OBS. SUB-TYPE
C
C
C-----------------------------------------------------------------------
C
      IMPLICIT   LOGICAL(L)
C
      PARAMETER (
     I  JPBFLI= 65537,
     I  JPSUP =    9, JPSEC0=    3, JPSEC1 =    40, JPSEC2=64,
     I  JPSEC3=    4, JPSEC4=    2, JPKEY  =    46,
     I  JPELEM=40000, JPVALS=350000, JPCVALS=JPVALS
     I )
C
C-----------------------------------------------------------------------
C
C
C*    COMMON COMDIA - DIAGNOSTIC PARAMETERS
C
C          D. VASILJEVIC    ECMWF     6/3/92
C
      COMMON/COMDIA/
     I NOFILES     , NCOUNLIM(10),  NCOUNINT(11), NCOUNIN (10)
C
C-----------------------------------------------------------------------
C
      DIMENSION  KEXP(KEXPL),PVAL(KEXPL)
C
C-----------------------------------------------------------------------
C
C*       1.       CHECK IF OBS WITHIN AREA
C                 ------------------------
C
C*          1.1   LOOK FOR LAT/LON
 110  CONTINUE
      LLLAT = .FALSE. 
      LLLON = .FALSE. 
      DO 1101 J = 1  ,   KEXPL
      IF(KEXP(J).EQ.5001.OR.KEXP(J).EQ.5002)   THEN
         IF(PVAL(J).GT.RNLAT)          GO TO 1102
         IF(PVAL(J).LT.RSLAT)          GO TO 1102
         LLLAT = .TRUE. 
         GO TO 1102
      ENDIF
 1101 CONTINUE
 1102 CONTINUE
      DO 1103 J = 1  ,   KEXPL
      IF(KEXP(J).EQ.6001.OR.KEXP(J).EQ.6002)   THEN
         IF(RWLON.LT.RELON)         THEN
            IF(PVAL(J).LT.RWLON.or.PVAL(J).gt.RELON)    GO TO 1104
         ELSE
            IF(PVAL(J).LT.RWLON.and.PVAL(J).gt.RELON)   GO TO 1104
         ENDIF
         LLLON = .TRUE. 
         GO TO 1104
      ENDIF
 1103 CONTINUE
 1104 CONTINUE
      IF(LLLAT.AND.LLLON)    THEN
         LDOK = .TRUE.
      ENDIF
C
      RETURN
      END
      SUBROUTINE SETBUFRF
C
C**** SUBROUTINE SETBUFRF- DEFINE BUFR FORMATS
C
C        D. VASILJEVIC   ECMWF    28/9/93
C
C     PURPOSE
C     -------
C
C        DEFINE BUFR FORMATS
C
C**   INTERFACE
C     ---------
C
C        SETBUFRF IS CALLED BY SUBROUTINE PREOB
C
C     METHOD
C     ------
C
C        SOME BUFR FORMAT PARAMETERS ARE DEFINED.
C
C-----------------------------------------------------------------------
C
      IMPLICIT   LOGICAL(L)
      PARAMETER (
     I  JPBFLI= 65537,
     I  JPSUP =    9, JPSEC0=    3, JPSEC1 =    40, JPSEC2=64,
     I  JPSEC3=    4, JPSEC4=    2, JPKEY  =    46,
     I  JPELEM=40000, JPVALS=350000, JPCVALS=JPVALS
     I )
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSUP - BUFR SUPPLEMENTARY ARRAY
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSUP  (JPSUP )    I   SUPPLEMENTARY ARRAY
C      NSP001           I
C      NSP002           I
C      NSP003           I
C      NSP004           I
C      NSP005           I
C      NSP006           I
C      NSP007           I
C      NSP008           I
C      NSP009           I
C
                             C O M M O N/COMSUP/
     I NSUP   (JPSUP ),
     I NSP001,  NSP002,  NSP003,  NSP004,  NSP005,  NSP006,  NSP007,
     I NSP008,  NSP009
C
C-----------------------------------------------------------------------
C

C*    COMMON COMSEC0 - BUFR SECTION 0
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC0 (JPSEC0)    I   EXPANDED BUFR SECTION 0 ARRAY
C      NS0001           I
C      NS0002           I
C      NS0003           I
C
C
                             C O M M O N/COMSEC0/
     I NSEC0 (JPSEC0),
     I NS0001,  NS0002,  NS0003
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSEC1 - BUFR SECTION 1
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC1 (JPSEC1)    I   EXPANDED BUFR SECTION 1 ARRAY
C      NS1001           I
C      NS1002           I
C      NS1003           I
C      NS1004           I
C      NS10O5           I
C      NS1006           I
C      NS1007           I
C      NS1008           I
C      NS1009           I
C      NS1010           I
C      NS1011           I
C      NS1012           I
C      NS1013           I
C      NS1014           I
C      NS1015           I
C      NS1016           I
C      NS1017           I
C      NS1018           I
C      NS1019           I
C      NS1020           I
C      NS1021           I
C      NS1022           I
C      NS1023           I
C      NS1024           I
C      NS1025           I
C      NS1026           I
C      NS1027           I
C      NS1028           I
C      NS1029           I
C      NS1030           I
C      NS1031           I
C      NS1032           I
C      NS1033           I
C      NS1034           I
C      NS1035           I
C      NS1036           I
C      NS1037           I
C      NS1038           I
C      NS1039           I
C      NS1040           I
C
                             C O M M O N/COMSEC1/
     I NSEC1 (JPSEC1),
     I NS1001,  NS1002,  NS1003,  NS1004,  NS10O5,  NS1006,  NS1007,
     I NS1008,  NS1009,  NS1010,  NS1011,  NS1012,  NS1013,  NS1014,
     I NS1015,  NS1016,  NS1017,  NS1018,  NS1019,  NS1020,  NS1021,
     I NS1022,  NS1023,  NS1024,  NS1025,  NS1026,  NS1027,  NS1028,
     I NS1029,  NS1030,  NS1031,  NS1032,  NS1033,  NS1034,  NS1035,
     I NS1036,  NS1037,  NS1038,  NS1039,  NS1040
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSEC2 - BUFR SECTION 2
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC2 (JPSEC2)    I   EXPANDED BUFR SECTION 2 ARRAY
C      NS2001           I
C      NS2002           I
C      NS2003           I
C      NS2004           I
C      NS20O5           I
C      NS2006           I
C      NS2007           I
C      NS2008           I
C      NS2009           I
C      NS2010           I
C      NS2011           I
C      NS2012           I
C      NS2013           I
C      NS2014           I
C      NS2015           I
C      NS2016           I
C      NS2017           I
C      NS2018           I
C      NS2019           I
C      NS2020           I
C      NS2021           I
C      NS2022           I
C      NS2023           I
C      NS2024           I
C      NS2025           I
C      NS2026           I
C      NS2027           I
C      NS2028           I
C      NS2029           I
C      NS2030           I
C      NS2031           I
C      NS2032           I
C      NS2033           I
C      NS2034           I
C      NS2035           I
C      NS2036           I
C      NS2037           I
C      NS2038           I
C      NS2039           I
C      NS2040           I
C      NS2041           I
C      NS2042           I
C      NS2043           I
C      NS2044           I
C      NS2045           I
C      NS2046           I
C      NS2047           I
C      NS2048           I
C      NS2049           I
C      NS2050           I
C      NS2051           I
C      NS2052           I
C      NS2053           I
C      NS2054           I
C      NS2055           I
C      NS2056           I
C      NS2057           I
C      NS2058           I
C      NS2059           I
C      NS2060           I
C      NS2061           I
C      NS2062           I
C      NS2063           I
C      NS2064           I
C
                             C O M M O N/COMSEC2/
     I NSEC2  (JPSEC2),
     I NS2001,  NS2002,  NS2003,  NS2004,  NS20O5,  NS2006,  NS2007,
     I NS2008,  NS2009,  NS2010,  NS2011,  NS2012,  NS2013,  NS2014,
     I NS2015,  NS2016,  NS2017,  NS2018,  NS2019,  NS2020,  NS2021,
     I NS2022,  NS2023,  NS2024,  NS2025,  NS2026,  NS2027,  NS2028,
     I NS2029,  NS2030,  NS2031,  NS2032,  NS2033,  NS2034,  NS2035,
     I NS2036,  NS2037,  NS2038,  NS2039,  NS2040,  NS2041,  NS2042,
     I NS2043,  NS2044,  NS2045,  NS2046,  NS2047,  NS2048,  NS2049,
     I NS2050,  NS2051,  NS2052,  NS2053,  NS2054,  NS2055,  NS2056,
     I NS2057,  NS2058,  NS2059,  NS2060,  NS2061,  NS2062,  NS2063
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSEC3 - BUFR SECTION 3
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC3 (JPSEC3)    I   EXPANDED BUFR SECTION 3 ARRAY
C      NS3001           I
C      NS3002           I
C      NS3003           I
C      NS3004           I
C       NCMPBBP         I   COMPRESSION FLAG BIT POSITION
C
                             C O M M O N/COMSEC3/
     I NSEC3 (JPSEC3),
     I NS3001,  NS3002,  NS3003,  NS3004,
     I                            NCMPBBP
C
C-----------------------------------------------------------------------
C
C*    COMMON COMSEC4 - BUFR SECTION 4
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NSEC4 (JPSEC4)    I   EXPANDED BUFR SECTION 4 ARRAY
C      NS4001           I
C      NS4002           I
C
                             C O M M O N/COMSEC4/
     I NSEC4 (JPSEC4),
     I NS4001,  NS4002
C
C-----------------------------------------------------------------------
C
C*    COMMON COMKEY - BUFR KEY
C
C          D. VASILJEVIC   ECMWF    27/9/93
C
C
C      NAME            TYPE             MEANING
C      ----            ----             -------
C
C     NKEY  (JPKEY )    I   EXPANDED RDB KEY
C      NKY001           I
C      NKYTYP           I   OBS. TYPE
C      NKYSBT           I   OBS. SUB-TYPE
C      NKYYR            I   YEAR
C      NKYMON           I   MONTH
C      NKYDAY           I   DAY
C      NKYHR            I   HOUR
C      NKYMIN           I   MINUTE
C      NKYSEC           I   SEC.
C      NKYLNW           I   LON. W
C      NKYLTS           I   LAT. S
C      NKYLNE           I   LON. E
C      NKYLTN           I   LAT. N
C      NKYNUM           I
C      NKYSID           I   STATION ID
C      NKY016           I
C      NKY017           I
C      NKY018           I
C      NKY019           I
C      NKY020           I
C      NKY021           I
C      NKY022           I
C      NKY023           I
C      NKY024           I
C      NKY025           I
C      NKY026           I
C      NKY027           I
C      NKY028           I
C      NKY029           I
C      NKY030           I
C      NKY031           I
C      NKY032           I
C      NKY033           I
C      NKY034           I
C      NKY035           I
C      NKY036           I
C      NKY037           I
C      NKY038           I
C      NKY039           I
C      NKY040           I
C      NKY041           I
C      NKY042           I
C      NKY043           I
C      NKY044           I
C      NKY045           I
C      NKY046           I
C
                             C O M M O N/COMKEY/
     I NKEY   (JPKEY ),
     I NKY001,  NKYTYP,  NKYSBT,  NKYYR ,  NKYMON,  NKYDAY,  NKYHR ,
     I NKYMIN,  NKYSEC,  NKYLNW,  NKYLTS,  NKYLNE,  NKYLTN,  NKYNUM,
     I NKYSID,  NKY016,  NKY017,  NKY018,  NKY019,  NKY020,  NKY021,
     I NKY022,  NKY023,  NKY024,  NKY025,  NKY026,  NKY027,  NKY028,
     I NKY029,  NKY030,  NKY031,  NKY032,  NKY033,  NKY034,  NKY035,
     I NKY036,  NKY037,  NKY038,  NKY039,  NKY040,  NKY041,  NKY042,
     I NKY043,  NKY044,  NKY045,  NKY046
C
C-----------------------------------------------------------------------
C
C*       1.             DEFINE BUFR CODE TABLE FORMATS
C                       ------------------------------
C
 1    CONTINUE
C
C*          1.1         SUPPLEMETARY ARRAY - COMSUP
C
 110  CONTINUE
      NSP001 =  1
      NSP002 =  2
      NSP003 =  3
      NSP004 =  4
      NSP005 =  5
      NSP006 =  6
      NSP007 =  7
      NSP008 =  8
      NSP009 =  9
C
C*          1.2         SECTION 0 - COMSEC0
C
 120  CONTINUE
      NS0001 =  1
      NS0002 =  2
      NS0003 =  3
C
C*          1.3         SECTION 1 - COMSEC1
C
 130  CONTINUE
      NS1001 =  1
      NS1002 =  2
      NS1003 =  3
      NS1004 =  4
      NS10O5 =  5
      NS1006 =  6
      NS1007 =  7
      NS1008 =  8
      NS1009 =  9
      NS1010 = 10
      NS1011 = 11
      NS1012 = 12
      NS1013 = 13
      NS1014 = 14
      NS1015 = 15
      NS1016 = 16
      NS1017 = 17
      NS1018 = 18
      NS1019 = 19
      NS1020 = 20
      NS1021 = 21
      NS1022 = 22
      NS1023 = 23
      NS1024 = 24
      NS1025 = 25
      NS1026 = 26
      NS1027 = 27
      NS1028 = 28
      NS1029 = 29
      NS1030 = 30
      NS1031 = 31
      NS1032 = 32
      NS1033 = 33
      NS1034 = 34
      NS1035 = 35
      NS1036 = 36
      NS1037 = 37
      NS1038 = 38
      NS1039 = 39
      NS1040 = 40
C
C*          1.4         SECTION 2 - COMSEC2
C
 140  CONTINUE
      NS2001 =  1
      NS2002 =  2
      NS2003 =  3
      NS2004 =  4
      NS20O5 =  5
      NS2006 =  6
      NS2007 =  7
      NS2008 =  8
      NS2009 =  9
      NS2010 = 10
      NS2011 = 11
      NS2012 = 12
      NS2013 = 13
      NS2014 = 14
      NS2015 = 15
      NS2016 = 16
      NS2017 = 17
      NS2018 = 18
      NS2019 = 19
      NS2020 = 20
      NS2021 = 21
      NS2022 = 22
      NS2023 = 23
      NS2024 = 24
      NS2025 = 25
      NS2026 = 26
      NS2027 = 27
      NS2028 = 28
      NS2029 = 29
      NS2030 = 30
      NS2031 = 31
      NS2032 = 32
      NS2033 = 33
      NS2034 = 34
      NS2035 = 35
      NS2036 = 36
      NS2037 = 37
      NS2038 = 38
      NS2039 = 39
      NS2040 = 40
      NS2041 = 41
      NS2042 = 42
      NS2043 = 43
      NS2044 = 44
      NS2045 = 45
      NS2046 = 46
      NS2047 = 47
      NS2048 = 48
      NS2049 = 49
      NS2050 = 50
      NS2051 = 51
      NS2052 = 52
      NS2053 = 53
      NS2054 = 54
      NS2055 = 55
      NS2056 = 56
      NS2057 = 57
      NS2058 = 58
      NS2059 = 59
      NS2060 = 60
      NS2061 = 61
      NS2062 = 62
      NS2063 = 63
      NS2064 = 64
C
C*          1.5         SECTION 3 - COMSEC3
C
 150  CONTINUE
      NS3001 =  1
      NS3002 =  2
      NS3003 =  3
      NS3004 =  4
      NCMPBBP=  6
C
C*          1.6         SECTION 4 - COMSEC4
C
 160  CONTINUE
      NS4001 =  1
      NS4002 =  2
C
C*          1.7         KEY DEFINITION - COMKEY
C
 170  CONTINUE
      NKY001 =  1
      NKYTYP =  2
      NKYSBT =  3
      NKYYR  =  4
      NKYMON =  5
      NKYDAY =  6
      NKYHR  =  7
      NKYMIN =  8
      NKYSEC =  9
      NKYLNW = 10
      NKYLTS = 11
      NKYLNE = 12
      NKYLTN = 13
      NKYNUM = 14
      NKYSID = 15
      NKY016 = 16
      NKY017 = 17
      NKY018 = 18
      NKY019 = 19
      NKY020 = 20
      NKY021 = 21
      NKY022 = 22
      NKY023 = 23
      NKY024 = 24
      NKY025 = 25
      NKY026 = 26
      NKY027 = 27
      NKY028 = 28
      NKY029 = 29
      NKY030 = 30
      NKY031 = 31
      NKY032 = 32
      NKY033 = 33
      NKY034 = 34
      NKY035 = 35
      NKY036 = 36
      NKY037 = 37
      NKY038 = 38
      NKY039 = 39
      NKY040 = 40
      NKY041 = 41
      NKY042 = 42
      NKY043 = 43
      NKY044 = 44
      NKY045 = 45
      NKY046 = 46
C
      RETURN
      END
      SUBROUTINE ENDRUN
C
C**** SUBROUTINE ENDRUN - ERROR EXIT ROUTINE
C
C        JAN HASELER     ECMWF     10/7/84
C
C     PURPOSE
C     -------
C
C        ERROR EXIT ROUTINE
C
C     METHOD
C     ------
C
C        EXECUTION IS TERMINATED BY A CALL TO ABORT.
C
C-----------------------------------------------------------------------
C
C*       1.       TERMINATE EXECUTION
C                 -------------------
C
 100  CONTINUE
      CALL ABORT
      STOP
      END
