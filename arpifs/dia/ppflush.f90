      SUBROUTINE PPFLUSH

!**** *PPFLUSH*  - Flush post processing data

!     Purpose.
!     --------
!     Flush contents of post processing file buffers at the end
!     of a post processing timestep

!        Explicit arguments :     
!        --------------------    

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
!       Original : 97-10-15 

!     ------------------------------------------------------------------

      USE YOMMP    , ONLY : MYPROC
      USE YOMIO    , ONLY : NPPFILES ,NPPBUF   ,NPPBUFL  ,NPPBUFH  ,
     &            NPPBUFS  ,NPPBUF2  ,NPPBUFA  ,NPPBUFWRI,RPPBUFWRT,
     &            RPPBUFWAT,CPPLFN   ,NPPOUTTYPE
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMSC   , ONLY : NINTLEN
      USE YOMMPI   , ONLY : MINTET

      IMPLICIT LOGICAL(L)
      
      CHARACTER*24 CLFN
      INTEGER IDUM(1)

      INTERFACE
#include "user_clock.h"
      END INTERFACE

!     ------------------------------------------------------------------




!     LOOP OVER OPEN FILES

      DO J=1,NPPFILES
        IF( NPPBUFS(J).EQ.1 )THEN
          IBUF=J
          CLFN=CPPLFN(IBUF)
          IU=NPPBUFH(IBUF)
          I2=NPPBUF2(IBUF)


!     THERE IS DATA TO WRITE OUT, SO DO IT AND UPDATE STATS

          Z0=0.
          Z1=0.
          Z2=0.
          Z3=0.
          IF( NPPOUTTYPE(IBUF).EQ.1 )THEN
            IF( NPPBUFL(IBUF).GT.0 )THEN
              CALL USER_CLOCK(PELAPSED_TIME=Z0)
              IF( MYPROC.EQ.1 )THEN
                ILEN=NPPBUFL(IBUF)*NINTLEN
                CALL PBWRITE(IU,NPPBUF(1,I2,IBUF),ILEN,IERR)
                IF( IERR.LT.0 )THEN
                  WRITE(NULOUT,'("PPFLUSH: ERROR ON PBWRITE, IERR=",I6,
     &              " FILE=",A)')IERR,CPPLFN(IBUF)
                  CALL ABOR1('PPFLUSH: ERROR ON PBWRITE')
                ENDIF
              ENDIF
              CALL USER_CLOCK(PELAPSED_TIME=Z1)
              NPPBUFWRI(IBUF)=NPPBUFWRI(IBUF)+1
            ENDIF
          ELSEIF( NPPOUTTYPE(IBUF).EQ.3 )THEN
            IF( NPPBUFL(IBUF).GT.0 )THEN

!             PERFORM MPI_FILE_WRITE_SHARED

              CALL USER_CLOCK(PELAPSED_TIME=Z0)
              IOP=1
              ILEN=NPPBUFL(IBUF)
              CALL MPE_WRITE(IU,IOP,NPPBUF(1,I2,IBUF),ILEN,0,
     &          MINTET,IERR)
              IF( IERR.NE.0 )THEN
                WRITE(NULOUT,'("PPFLUSH: PROBLEM ON MPE_WRITE ",
     &            "FILE=",A," IOP=",I1," IERR=",I6)')CLFN,IOP,IERR
                CALL ABOR1('FLUSH: PROBLEM ON MPE_WRITE')
              ENDIF
              CALL USER_CLOCK(PELAPSED_TIME=Z1)
              NPPBUFWRI(IBUF)=NPPBUFWRI(IBUF)+1
            ENDIF
          ELSEIF( NPPOUTTYPE(IBUF).EQ.4 )THEN

!             PERFORM MPI_FILE_WRITE_ORDERED

            CALL USER_CLOCK(PELAPSED_TIME=Z0)
            IOP=2
            ILEN=NPPBUFL(IBUF)
            CALL MPE_WRITE(IU,IOP,NPPBUF(1,I2,IBUF),ILEN,0,
     &       MINTET,IERR)
            IF( IERR.NE.0 )THEN
              WRITE(NULOUT,'("PPFLUSH: PROBLEM ON MPE_WRITE ",
     &         "FILE=",A," IOP=",I1," IERR=",I6)')CLFN,IOP,IERR
              CALL ABOR1('FLUSH: PROBLEM ON MPE_WRITE')
            ENDIF
            CALL USER_CLOCK(PELAPSED_TIME=Z1)
            NPPBUFWRI(IBUF)=NPPBUFWRI(IBUF)+1
          ELSEIF( NPPOUTTYPE(IBUF).EQ.5 )THEN
            IF( NPPBUFL(IBUF).GT.0 )THEN

!             PERFORM MPI_FILE_IWRITE_SHARED

              CALL USER_CLOCK(PELAPSED_TIME=Z0)
              IOP=3
              ILEN=NPPBUFL(IBUF)
              CALL MPE_WRITE(IU,IOP,NPPBUF(1,I2,IBUF),ILEN,IREQ,
     &          MINTET,IERR)
              IF( IERR.NE.0 )THEN
                WRITE(NULOUT,'("PPFLUSH: PROBLEM ON MPE_WRITE ",
     &            "FILE=",A," IOP=",I1," IERR=",I6)')CLFN,IOP,IERR
                CALL ABOR1('PPFLUSH: PROBLEM ON MPE_WRITE')
              ENDIF
              CALL USER_CLOCK(PELAPSED_TIME=Z1)
              NPPBUFA(1,I2,IBUF)=IREQ
              NPPBUFA(2,I2,IBUF)=1
              NPPBUFWRI(IBUF)=NPPBUFWRI(IBUF)+1

!             SWITCH BUFFER AND WAIT FOR ANY OUTSTANDING I/O TO COMPLETE
!             BY PERFORMING MPI_WAIT

              NPPBUF2(IBUF)=2-NPPBUF2(IBUF)+1
              I2=NPPBUF2(IBUF)
              IF( NPPBUFA(2,I2,IBUF).EQ.1 )THEN
                CALL USER_CLOCK(PELAPSED_TIME=Z2)
                IOP=5
                IREQ=NPPBUFA(1,I2,IBUF)
                CALL MPE_WRITE(IU,IOP,IDUM,0,IREQ,0,IERR)
                IF( IERR.NE.0 )THEN
                  WRITE(NULOUT,'("PPFLUSH: PROBLEM ON MPE_WRITE ",
     &              "FILE=",A," IOP=",I1," IERR=",I6)')CLFN,IOP,IERR
                  CALL ABOR1('PPFLUSH: PROBLEM ON MPE_WRITE')
                ENDIF
                NPPBUFA(1,I2,IBUF)=0
                NPPBUFA(2,I2,IBUF)=0
                CALL USER_CLOCK(PELAPSED_TIME=Z3)
              ENDIF
            ENDIF
          ELSEIF( NPPOUTTYPE(IBUF).EQ.6 )THEN

!             PERFORM MPI_FILE_WRITE_ORDERED_BEGIN

            CALL USER_CLOCK(PELAPSED_TIME=Z0)
            IOP=4
            ILEN=NPPBUFL(IBUF)
            CALL MPE_WRITE(IU,IOP,NPPBUF(1,I2,IBUF),ILEN,IREQ,
     &       MINTET,IERR)
            IF( IERR.NE.0 )THEN
              WRITE(NULOUT,'("PPFLUSH: PROBLEM ON MPE_WRITE ",
     &         "FILE=",A," IOP=",I1," IERR=",I6)')CLFN,IOP,IERR
              CALL ABOR1('PPFLUSH: PROBLEM ON MPE_WRITE')
            ENDIF
            CALL USER_CLOCK(PELAPSED_TIME=Z1)
            NPPBUFA(1,I2,IBUF)=IREQ
            NPPBUFA(2,I2,IBUF)=1
            NPPBUFWRI(IBUF)=NPPBUFWRI(IBUF)+1

!             SWITCH BUFFER AND WAIT FOR ANY OUTSTANDING I/O TO COMPLETE
!             BY PERFORMING MPI_FILE_WRITE_ORDERED_END

            NPPBUF2(IBUF)=2-NPPBUF2(IBUF)+1
            I2=NPPBUF2(IBUF)
            IF( NPPBUFA(2,I2,IBUF).EQ.1 )THEN
              CALL USER_CLOCK(PELAPSED_TIME=Z2)
              IOP=6
              IREQ=NPPBUFA(1,I2,IBUF)
              CALL MPE_WRITE(IU,IOP,IDUM,0,IREQ,0,IERR)
              IF( IERR.NE.0 )THEN
                WRITE(NULOUT,'("PPFLUSH: PROBLEM ON MPE_WRITE ",
     &           "FILE=",A," IOP=",I1," IERR=",I6)')CLFN,IOP,IERR
                CALL ABOR1('PPFLUSH: PROBLEM ON MPE_WRITE')
              ENDIF
              NPPBUFA(1,I2,IBUF)=0
              NPPBUFA(2,I2,IBUF)=0
              CALL USER_CLOCK(PELAPSED_TIME=Z3)
            ENDIF
          ELSE
            CALL ABOR1('PPFLUSH: NPPOUTTYPE INVALID')
          ENDIF

          RPPBUFWRT(IBUF)=RPPBUFWRT(IBUF)+Z1-Z0
          RPPBUFWAT(IBUF)=RPPBUFWAT(IBUF)+Z3-Z2

!         BUFFER NOW EMPTY

          NPPBUFL(IBUF)=0
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE PPFLUSH
