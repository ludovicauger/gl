      SUBROUTINE PPBUFFER(CDLFN,KGRIB,KWORD)

!**** *PPBUFFER*  - Buffer post processing data

!     Purpose.
!     --------
!     Add contents into post processing file buffer and flush if
!     insufficient space

!        Explicit arguments :     CDLFN - pp file name
!        --------------------     KGRIB - data to buffer
!                                 KWORD - length of data

!     Method.
!     -------
!        See documentation

!     Externals.  PBWRITE - 
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        George Mozdzynski *ECMWF*

!     Modifications.
!     --------------
!       Original : 97-10-14 

!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : MYPROC 
      USE YOMIO    , ONLY : NPPBUFLEN,NPPFILES ,LPPTSF   ,NPPBUF   ,
     &            NPPBUFL  ,NPPBUFH  ,NPPBUFS  ,NPPBUF2  ,NPPBUFA  ,
     &            NPPBUFWRI,RPPBUFWRT,RPPBUFWAT,CPPLFN   ,NPPOUTTYPE
      USE YOMCT0   , ONLY : CNMEXP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMSC   , ONLY : NINTLEN
      USE YOMMPI   , ONLY : MINTET

      IMPLICIT LOGICAL(L)
      
      CHARACTER*(*) CDLFN
      CHARACTER*24 CLFN
      INTEGER KGRIB(*)
      INTEGER KWORD
      INTEGER IDUM(1)


      INTERFACE
#include "user_clock.h"
      END INTERFACE

!     ------------------------------------------------------------------




!     Truncate filename if required

      IF( LPPTSF )THEN
        CLFN=CDLFN
      ELSE
        IND=INDEX(CDLFN,CNMEXP(1:4))
        IF( IND.EQ.0 )THEN
          WRITE(NULOUT,'("PPOPEN: INVALID FILENAME - ",A)') CDLFN
          CALL ABOR1('PPOPEN: INVALID FILENAME')
        ENDIF
        CLFN=CDLFN(1:IND+3)
      ENDIF

!     CHECK THAT FILE IS ALREADY OPEN

      LLOPEN=.FALSE.
      DO J=1,NPPFILES
        IF( NPPBUFS(J).GE.1 .AND. CLFN.EQ.CPPLFN(J) )THEN
          IBUF=J
          LLOPEN=.TRUE.
          EXIT
        ENDIF
      ENDDO
      IF( .NOT.LLOPEN )THEN
        WRITE(NULOUT,'("PPBUFFER: FILE NOT OPEN - ",A)') CDLFN
        CALL ABOR1('PPBUFFER: FILE NOT OPEN')
      ENDIF

!     CHECK IF BUFFER IS LARGE ENOUGH FOR DATA

      IF( KWORD.GT.NPPBUFLEN )THEN
        WRITE(NULOUT,'("PPBUFFER: KWORD.GT.NPPBUFLEN, KWORD=",I8,
     &    " NPPBUFLEN=",I8)')KWORD,NPPBUFLEN
        CALL ABOR1('PPBUFFER: KWORD.GT.NPPBUFLEN')
      ENDIF

!     WRITE OUT BUFFER IF INSUFFICIENT ROOM FOR NEW DATA

      IF( KWORD+NPPBUFL(IBUF).GT.NPPBUFLEN )THEN

        IU=NPPBUFH(IBUF)
        I2=NPPBUF2(IBUF)
        Z0=0.
        Z1=0.
        Z2=0.
        Z3=0.
        IF( NPPOUTTYPE(IBUF).EQ.1 )THEN
          IF( MYPROC.EQ.1 )THEN
            CALL USER_CLOCK(PELAPSED_TIME=Z0)
            ILEN=NPPBUFL(IBUF)*NINTLEN
            CALL PBWRITE(IU,NPPBUF(1,I2,IBUF),ILEN,IERR)
            IF( IERR.LT.0 )THEN
              WRITE(NULOUT,'("PPBUFFER: ERROR ON PBWRITE, IERR=",I6,
     &          " FILE=",A)')IERR,CPPLFN(IBUF)
              CALL ABOR1('PPBUFFER: ERROR ON PBWRITE')
            ENDIF
            CALL USER_CLOCK(PELAPSED_TIME=Z1)
          ENDIF
        ELSEIF( NPPOUTTYPE(IBUF).EQ.4 .OR. NPPOUTTYPE(IBUF).EQ.6 )THEN
          WRITE(NULOUT,'("PPBUFFER: INSUFFICIENT BUFFER SPACE FOR ",
     &      "ORDERED MPI-IO WRITE, NOUTTYPE=",I1," INCREASE ",
     &      "NPPBUFLEN")') NPPOUTTYPE(IBUF)
          CALL ABOR1('PPBUFFER: INSUFFICIENT BUFFER SPACE FOR NOUTTYPE')
        ELSEIF( NPPOUTTYPE(IBUF).EQ.3 )THEN

!         PERFORM MPI_FILE_WRITE_SHARED

          CALL USER_CLOCK(PELAPSED_TIME=Z0)
          IOP=1
          ILEN=NPPBUFL(IBUF)
          CALL MPE_WRITE(IU,IOP,NPPBUF(1,I2,IBUF),ILEN,0,MINTET,IERR)
          IF( IERR.NE.0 )THEN
            WRITE(NULOUT,'("PPBUFFER: PROBLEM ON MPE_WRITE ",
     &        "FILE=",A," IOP=",I1," IERR=",I6)')CLFN,IOP,IERR
            CALL ABOR1('PPBUFFER: PROBLEM ON MPE_WRITE')
          ENDIF
          CALL USER_CLOCK(PELAPSED_TIME=Z1)
        ELSEIF( NPPOUTTYPE(IBUF).EQ.5 )THEN

!         PERFORM MPI_FILE_IWRITE_SHARED

          CALL USER_CLOCK(PELAPSED_TIME=Z0)
          IOP=3
          ILEN=NPPBUFL(IBUF)
          CALL MPE_WRITE(IU,IOP,NPPBUF(1,I2,IBUF),ILEN,IREQ,MINTET,IERR)
          IF( IERR.NE.0 )THEN
            WRITE(NULOUT,'("PPBUFFER: PROBLEM ON MPE_WRITE ",
     &        "FILE=",A," IOP=",I1," IERR=",I6)')CLFN,IOP,IERR
            CALL ABOR1('PPBUFFER: PROBLEM ON MPE_WRITE')
          ENDIF
          CALL USER_CLOCK(PELAPSED_TIME=Z1)
          NPPBUFA(1,I2,IBUF)=IREQ
          NPPBUFA(2,I2,IBUF)=1

!         SWITCH BUFFER AND WAIT FOR ANY OUTSTANDING I/O TO COMPLETE
!         BY PERFORMING MPI_WAIT

          NPPBUF2(IBUF)=2-NPPBUF2(IBUF)+1
          I2=NPPBUF2(IBUF)
          IF( NPPBUFA(2,I2,IBUF).EQ.1 )THEN
            CALL USER_CLOCK(PELAPSED_TIME=Z2)
            IOP=5
            IREQ=NPPBUFA(1,I2,IBUF)
            CALL MPE_WRITE(IU,IOP,IDUM,0,IREQ,0,IERR)
            IF( IERR.NE.0 )THEN
              WRITE(NULOUT,'("PPBUFFER: PROBLEM ON MPE_WRITE ",
     &          "FILE=",A," IOP=",I1," IERR=",I6)')CLFN,IOP,IERR
              CALL ABOR1('PPBUFFER: PROBLEM ON MPE_WRITE')
            ENDIF
            NPPBUFA(1,I2,IBUF)=0
            NPPBUFA(2,I2,IBUF)=0
            CALL USER_CLOCK(PELAPSED_TIME=Z3)
          ENDIF
        ELSE
          CALL ABOR1('PPBUFFER: NPPOUTTYPE INVALID')
        ENDIF

!       UPDATE STATISTICS

        NPPBUFWRI(IBUF)=NPPBUFWRI(IBUF)+1
        RPPBUFWRT(IBUF)=RPPBUFWRT(IBUF)+Z1-Z0
        RPPBUFWAT(IBUF)=RPPBUFWAT(IBUF)+Z3-Z2

!       BUFFER NOW EMPTY

        NPPBUFL(IBUF)=0

      ENDIF

!     MOVE DATA INTO BUFFER AND UPDATE LENGTH

      NPPBUF(NPPBUFL(IBUF)+1:NPPBUFL(IBUF)+KWORD,NPPBUF2(IBUF),IBUF)=
     &  KGRIB(1:KWORD)
      NPPBUFL(IBUF)=NPPBUFL(IBUF)+KWORD

      RETURN
      END SUBROUTINE PPBUFFER
