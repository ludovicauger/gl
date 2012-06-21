      SUBROUTINE PPCLOSE

!**** *PPCLOSE*  - Close post processing data files

!     Purpose.
!     --------
!     Close post processing data files at end of a post processing
!     timestep or at end of model integration

!        Explicit arguments :     
!        --------------------    

!     Method.
!     -------
!        See documentation

!     Externals.         PB_CLOSE -
!     ----------         MPE_WRITE -
!                        MPE_CLOSE -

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
      USE YOMIO    , ONLY : NPPFILES ,NPPBUFL  ,NPPBUFH  ,NPPBUFS  ,
     &            NPPBUF2  ,NPPBUFA  ,RPPBUFWAT,CPPLFN   ,NPPOUTTYPE
      USE YOMLUN   , ONLY : NULOUT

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
          IF( NPPOUTTYPE(IBUF).EQ.1 )THEN
            IF( MYPROC.EQ.1 )THEN
              CALL PBCLOSE(IU,IERR)
              IF( IERR.LT.0 )THEN
                WRITE(NULOUT,'("PPCLOSE: ERROR ON PBCLOSE, IERR=",I6,
     &            " FILE=",A)')IERR,CLFN
                CALL ABOR1('PPCLOSE: ERROR ON PBCLOSE')
              ENDIF
            ENDIF
          ELSEIF( NPPOUTTYPE(IBUF).EQ.3 .OR. NPPOUTTYPE(IBUF).EQ.4 )THEN
            CALL MPE_CLOSE(IU,IERR)
            IF( IERR.NE.0 )THEN
              WRITE(NULOUT,'("PPCLOSE: PROBLEM ON MPE_CLOSE OF FILE - ",
     &          A," IERR=",I6)')CLFN,IERR
              CALL ABOR1('PPCLOSE: PROBLEM ON MPE_CLOSE')
            ENDIF
          ELSEIF( NPPOUTTYPE(IBUF).EQ.5 .OR. NPPOUTTYPE(IBUF).EQ.6 )THEN

!           CHECK FOR ANY OUTSTANDING OUTPUT BY PERFORMING
!           MPI_WAIT (IOP=5) OR MPI_FILE_WRITE_ORDERED_END (IOP=6)

            CALL USER_CLOCK(PELAPSED_TIME=Z0)
            IOP=NPPOUTTYPE(IBUF)
            DO JA=1,2
              IF( NPPBUFA(2,JA,IBUF).EQ.1 )THEN
                IREQ=NPPBUFA(1,JA,IBUF)
                CALL MPE_WRITE(IU,IOP,IDUM,0,IREQ,0,IERR)
                IF( IERR.NE.0 )THEN
                  WRITE(NULOUT,'("PPCLOSE: PROBLEM ON MPE_WRITE ",
     &              "FILE=",A," IOP=",I1," IERR=",I6)')CLFN,IOP,IERR
                  CALL ABOR1('PPCLOSE: PROBLEM ON MPE_WRITE')
                ENDIF
                NPPBUFA(1,JA,IBUF)=0
                NPPBUFA(2,JA,IBUF)=0
              ENDIF
            ENDDO
            CALL USER_CLOCK(PELAPSED_TIME=Z1)

!           UPDATE STATISTICS

            RPPBUFWAT(IBUF)=RPPBUFWAT(IBUF)+Z1-Z0

!           NOW CLOSE FILE

            CALL MPE_CLOSE(IU,IERR)
            IF( IERR.NE.0 )THEN
              WRITE(NULOUT,'("PPCLOSE: PROBLEM ON MPE_CLOSE OF FILE - ",
     &          A," IERR=",I6)')CLFN,IERR
              CALL ABOR1('PPCLOSE: PROBLEM ON MPE_CLOSE')
            ENDIF
          ELSE
            CALL ABOR1('PPCLOSE: NPPOUTTYPE INVALID')
          ENDIF

!         CLEAR ENTRY FOR CLOSED FILE

          CPPLFN(IBUF)=""
          NPPOUTTYPE(IBUF)=0
          NPPBUFL(IBUF)=0
          NPPBUFH(IBUF)=0
          NPPBUFS(IBUF)=0
          NPPBUF2(IBUF)=0
          NPPBUFA(:,:,IBUF)=0
        ENDIF
      ENDDO

      RETURN
      END SUBROUTINE PPCLOSE
