      SUBROUTINE POSNAM3(KOUT,KULNAM,CDNAML)
      implicit none  
C
C**** *POSNAM* - position namelist file for reading
C
C     Purpose.
C     --------
C     To position namelist file at correct place for reading
C     namelist CDNAML. Replaces use of Cray specific ability
C     to skip to the correct namelist.
C
C**   Interface.
C     ----------
C        *CALL* *POSNAM*(..)
C
C        Explicit arguments :     KOUT   - output file un. no. (input)
C        --------------------     KULNAM - file unit number    (input)
C                                 CDNAML - namelist name       (input)
C
C        Implicit arguments :     None
C        --------------------
C
C     Method.
C     -------
C        See documentation
C
C     Externals.   None
C     ----------
C
C     Reference.
C     ----------
C        ECMWF Research Department documentation of the IFS
C
C     Author.
C     -------
C        Mats Hamrud *ECMWF*
C
C     Modifications.
C     --------------
C        Original : 93-06-22
C     --------------------------------------------------------------
      integer KOUT, KULNAM
      CHARACTER*(*) CDNAML
! === END OF INTERFACE BLOCK ===
      integer ILEN, IND1, INDEX
      integer IER
      CHARACTER*120 CLINE
      CHARACTER*1 CLTEST
C
C*       1.    POSITION FILE
C              -------------
      REWIND(KULNAM)
      ILEN=LEN(CDNAML)
 102  CONTINUE
      CLINE=' '
      READ(KULNAM,'(A)',END=99,ERR=99,IOSTAT=IER) CLINE
      IND1=INDEX(CLINE,'&'//CDNAML)
      IF(IND1.EQ.0) GO TO 102
      CLTEST=CLINE(IND1+ILEN+1:IND1+ILEN+1)
      IF((LGE(CLTEST,'0').AND.LLE(CLTEST,'9')).OR.
     S   (LGE(CLTEST,'A').AND.LLE(CLTEST,'Z'))) GO TO 102
      BACKSPACE(KULNAM)
C
C     ------------------------------------------------------------------
C
      RETURN
 99   continue
      write(KOUT,
     1 '('' Error in POSNAM3; Unable to locate the namelist '',A)')
     2                                                   CDNAML
      call endrun
      END SUBROUTINE POSNAM3




