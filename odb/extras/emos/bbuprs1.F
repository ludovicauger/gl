      SUBROUTINE BBUPRS1(KNT,KSEC1)
C
C**** *BUPRS1*
C
C
C     PURPOSE.
C     --------
C           PRINT SECTION 1 OF BUFR MESSAGE.
C
C
C**   INTERFACE.
C     ----------
C
C           *CALL* *BUPRS1(KNT,KSEC1)*
C
C        INPUT :
C               *KNT*   -  UNIT NUMBER FOR IO
C               *KSEC1*   -  ARRAY CONTAINING SECTION 1 INFORMATION
C                            KSEC1( 1)-- LENGTH OF SECTION 1 (BYTES)
C                            KSEC1( 2)-- BUFR EDITION NUMBER
C                            KSEC1( 3)-- ORIGINATING CENTRE
C                            KSEC1( 4)-- UPDATE SEQUENCE NUMBER
C                            KSEC1( 5)-- FLAG (PRESENCE OF SECTION 2)
C                            KSEC1( 6)-- BUFR MESSAGE TYPE
C                            KSEC1( 7)-- BUFR MESSAGE SUBTYPE
C                            KSEC1( 8)-- VERSION NUMBER OF LOCAL TABLE USED
C                            KSEC1( 9)-- YEAR
C                            KSEC1(10)-- MONTH
C                            KSEC1(11)-- DAY
C                            KSEC1(12)-- HOUR
C                            KSEC1(13)-- MINUTE
C                            KSEC1(14)-- BUFR MASTER TABLE
C                            KSEC1(15)-- VERSION NUMBER OF MASTER TABLE USED
C                            KSEC1(16) - KSEC1(JSEC1) -- LOCAL ADP CENTRE
C                                        INFORMATION(BYTE BY BYTE)
C
C                            FOR BUFR EDITION >= 3
C
C                            KSEC1(16) - ORIGINATING SUB-CENTRE
C                            KSEC1(18) - KSEC1(JSEC1) -- LOCAL ADP CENTRE
C                                        INFORMATION(BYTE BY BYTE)
C                            
C
C     METHOD.
C     -------
C
C            NONE
C
C     EXTERNALS.
C     ----------
C
C            NONE.
C
C     REFERENCE.
C     ----------
C
C          NONE.
C
C     AUTHOR.
C     -------
C
C          M. DRAGOSAVAC    *ECMWF*       04/02/91.
C
C     MODIFICATIONS.
C     --------------
C
C          NONE.
C
      IMPLICIT LOGICAL(L,O,G), CHARACTER*8(C,H,Y)
C
C
      PARAMETER(JSUP =   9,JSEC0=   3,JSEC1= 40,JSEC2= 64 ,JSEC3=    4,
     1          JSEC4=   2,JELEM=80000,JSUBS=400,JCVAL=150 ,JBUFL=64000,
#ifdef JBPW_64
     2          JBPW =  64,JTAB =3000,JCTAB=120,JCTST=1800,JCTEXT= 200,
#else
     2          JBPW =  32,JTAB =3000,JCTAB=120,JCTST=1800,JCTEXT= 200,
#endif
     3          JWORK=360000,JKEY=46)
C
      DIMENSION KSEC1(JSEC1)
C
C     ------------------------------------------------------------------
C
C*          1.   PRINT SECTION 1.
C                ----------------
 100  CONTINUE
C
      WRITE(KNT,'(1H1)')
C
      WRITE(KNT,'(1H ,A)')    '        BUFR SECTION 1    '
      WRITE(KNT,'(1H )')
      WRITE(KNT,'(1H ,A,I5)') 'LENGTH OF SECTION 1 (BYTES)    ',
     1       KSEC1( 1)
      WRITE(KNT,'(1H ,A,I5)') 'BUFR EDITION NUMBER            ', 
     1       KSEC1( 2)
      IF(KSEC1(2).GE.3) THEN
      WRITE(KNT,'(1H ,A,I5)') 'ORIGINATING SUB-CENTRE         ', 
     1       KSEC1(16)
      END IF
      WRITE(KNT,'(1H ,A,I5)') 'ORIGINATING CENTRE             ', 
     1       KSEC1( 3)
      WRITE(KNT,'(1H ,A,I5)') 'UPDATE SEQUENCE NUMBER         ',
     1       KSEC1( 4)
      WRITE(KNT,'(1H ,A,I5)') 'FLAG (PRESENCE OF SECTION 2)   ', 
     1       KSEC1( 5)
      WRITE(KNT,'(1H ,A,I5)') 'BUFR MESSAGE TYPE              ', 
     1       KSEC1( 6)
      WRITE(KNT,'(1H ,A,I5)') 'BUFR MESSAGE SUBTYPE           ', 
     1       KSEC1( 7)
      WRITE(KNT,'(1H ,A,I5)') 'VERSION NUMBER OF LOCAL TABLE  ', 
     1       KSEC1( 8)
      WRITE(KNT,'(1H ,A,I5)') 'YEAR                           ', 
     1       KSEC1( 9)
      WRITE(KNT,'(1H ,A,I5)') 'MONTH                          ', 
     1       KSEC1(10)
      WRITE(KNT,'(1H ,A,I5)') 'DAY                            ', 
     1       KSEC1(11)
      WRITE(KNT,'(1H ,A,I5)') 'HOUR                           ', 
     1       KSEC1(12)
      WRITE(KNT,'(1H ,A,I5)') 'MINUTE                         ',
     1       KSEC1(13)
      WRITE(KNT,'(1H ,A,I5)') 'VERSION NUMBER OF MASTER TABLE ', 
     1       KSEC1(15)
      WRITE(KNT,'(1H ,A,I5)') 'BUFR MASTER TABLE              ', 
     1       KSEC1(14)
C
      RETURN
      END
