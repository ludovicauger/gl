      SUBROUTINE IOWRITEI(KFILETYP,KUNIT,CDUNIT,KBUFER,KBUFLIN,
     &                    KBUFLOUT,KUNITS)

!**** SUBROUTINE IOWRITEI - IO WRITE (INTEGER)

!        D. VASILJEVIC     ECMWF    14/02/1992

!**   PURPOSE
!     -------

!        IO WRITE HAT ROUTINE

!**   INTERFACE
!     ---------

!        CALL IOWRITEI(KFILETYP,KUNIT,CDUNIT,KBUFER,KBUFLIN,
!                      KBUFLOUT,KUNITS)
!     WHERE:
!           KFILETYP = FILE TYPE
!           KUNIT    = UNIT NO.
!           CDUNIT   = UNIT NAME
!           KBUFER   = ADDRESS OF READ
!           KBUFLIN  = RECORD LENGTH (ON INPUT)
!           KBUFLOUT = RECORD LENGTH (ON OUTPUT)
!           KUNITS   = UNIT STATUS

!        IOWRITEI IS CALLED BY IOREQI

!**   METHOD
!     ------

!        AN APPROPIRIATE IO WRITE ACTION IS TAKEN.

!**   EXTERNALS
!     ---------


!        ENDRUN - ABORT
!        WRITES - WRITE A SEQUENTIAL FILE
!        CHECKIO- CHECK FOR I/O COMPLITION
!        PBWRITE- READ NON-BUFR FILE

!**   MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMRUN   , ONLY : LMPP
      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NFILETYP,
     &                      lnewcmaio, lnewbufrio,
     &                      lsyncwrite, nsynclim
      USE YOMNUMC  , ONLY : NOBYTES  ,NCMBYTES

#include "implic.h"
      CHARACTER*(*)
     & CDUNIT

!-----------------------------------------------------------------------

      INTEGER
     & KBUFER(KBUFLIN)
!*
!-----------------------------------------------------------------------


!        0.       LOCAL PRESET
!                 ------------

      IBUFLIN = KBUFLIN

!*
!-----------------------------------------------------------------------


!        1.       WRITE OUT ORDINARY FILE
!                 -----------------------

      IF(KFILETYP.EQ.NFILETYP( 2))            THEN
!        CALL WRITES (KUNIT,KBUFER,IBUFLIN)
!        CALL CHECKIO(KUNIT,KUNITS)
        WRITE(KUNIT) (KBUFER(JW),JW=1,IBUFLIN)
        KUNITS = -1
!*
!-----------------------------------------------------------------------

!        2.       WRITE OUT BUFR FILE
!                 -------------------
!                 BUFFER OUT (FULL RECORD WRITE MODE) RETURN CODES:
!                  1. -1 = WRITE OK
!                  2.  2 = UNRECOVERED ERROR OCCURED  
!                 PBWRITE RETURN CODES:
!                  1.>=0 = NO. OF BYTES WRITTEN
!                  2. -1 = ERROR IN WRITING TO THE FILE

      ELSEIF(KFILETYP.EQ.NFILETYP( 3))       THEN

!*          2.1   WRITE OUT USING BUFFER OUT
!                 BUFFER OUT (FULL RECORD WRITE MODE) RETURN CODES:
!                  1. -1 = WRITE OK
!                  2.  2 = UNRECOVERED ERROR OCCURED  

        IF(LBUFERIO)                       THEN
          CALL WRITES (KUNIT,KBUFER,IBUFLIN)
          CALL CHECKIO(KUNIT,KUNITS)

!*          2.2   WRITE OUT USING PBWRITE (UNIT STATUS CODES ARE
!                 CONVERTED TO LOOK LIKE BUFFER OUT ONES)
!                 PBWRITE RETURN CODES:
!                  1.>=0 = NO. OF BYTES WRITTEN
!                  2. -1 = ERROR IN WRITING TO THE FILE

        ELSE
          IBUFLIN  = IBUFLIN * NOBYTES
          IRET    = 0  

          if (lmpp.and.lsyncwrite.and.
     &        IBUFLIN > nsynclim) call mpe_lock  (0, iretlock)
          CALL PBWRITE(KUNIT,KBUFER,IBUFLIN,IRET)
          if (lmpp.and.lsyncwrite.and.
     &        IBUFLIN > nsynclim) call mpe_unlock(0, iretlock)

          IF(IRET.LT.0)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOWRITEI'')')  
            WRITE(NOUT,'('' COULD NOT WRITE BUFR FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  : '',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
            WRITE(NOUT,'('' LENGTH     : '',I10)') IBUFLIN
            CALL ENDRUN
          ELSE
            KBUFLOUT = IRET 
            IF(IBUFLIN.NE.KBUFLOUT)                 THEN
              WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOWRITEI'')')  
              WRITE(NOUT,'('' FEWER ELEMENTS WRITTEN'')')
              WRITE(NOUT,'('' IBUFLIN    : '',I10)') IBUFLIN
              WRITE(NOUT,'('' KBUFLOUT   : '',I10)') KBUFLOUT
              WRITE(NOUT,'('' FILE UNIT  : '',I10)') KUNIT
              WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
              CALL ENDRUN
            ENDIF
          ENDIF
          KBUFLOUT = KBUFLOUT / NOBYTES
          KUNITS  = -1
        ENDIF
!*
!-----------------------------------------------------------------------

!        3.       WRITE OUT CMA FILE
!                 ------------------
!                 BUFFER OUT (FULL RECORD WRITE MODE) RETURN CODES:
!                  1. -1 = WRITE OK
!                  2.  2 = UNRECOVERED ERROR OCCURED  
!                 PBWRITE RETURN CODES:
!                  1.>=0 = NO. OF BYTES WRITTEN
!                  2. -1 = ERROR IN WRITING TO THE FILE

      ELSEIF(KFILETYP.EQ.NFILETYP( 4))       THEN

!*          3.0   IEEE STRUCTURE CONVERSION

#ifdef YCRAY
        IEGLEN = IBUFLIN
        IF(LIEEEOUT)      THEN
          CALL CRAY2IEG(8,IEGLEN,KBUFER,0,KBUFER,1)  
        ENDIF  
#endif

!*          3.1   WRITE OUT USING BUFFER OUT
!                 BUFFER OUT (FULL RECORD WRITE MODE) RETURN CODES:
!                  1. -1 = WRITE OK
!                  2.  2 = UNRECOVERED ERROR OCCURED  

        IF(LBUFERIO)                       THEN
          CALL WRITES (KUNIT,KBUFER,IBUFLIN)
          CALL CHECKIO(KUNIT,KUNITS)

!*          3.2   WRITE OUT USING PBWRITE (UNIT STATUS CODES ARE
!                 CONVERTED TO LOOK LIKE BUFFER OUT ONES)
!                 PBWRITE RETURN CODES:
!                  1.>=0 = NO. OF BYTES WRITTEN
!                  2. -1 = ERROR IN WRITING TO THE FILE

        ELSE
          IRET    = 0

          if (lmpp.and.lsyncwrite .and. 
     &        IBUFLIN > nsynclim) call mpe_lock  (0, iretlock)
          if (lnewcmaio) then
             IBUFLIN  = IBUFLIN
             CALL cma_writei(KUNIT,KBUFER,IBUFLIN,IRET)
          else
!            IBUFLIN  = IBUFLIN * NOBYTES
             IBUFLIN  = IBUFLIN * NCMBYTES
             CALL PBWRITE(KUNIT,KBUFER,IBUFLIN,IRET)
          endif
          if (lmpp.and.lsyncwrite .and. 
     &        IBUFLIN > nsynclim) call mpe_unlock(0, iretlock)

          IF(IRET.LT.0)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOWRITEI'')')  
            WRITE(NOUT,'('' COULD NOT WRITE CMA FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  : '',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
            WRITE(NOUT,'('' LENGTH     : '',I10)') IBUFLIN
            CALL ENDRUN
          ELSE
            KBUFLOUT = IRET 
            IF(IBUFLIN.NE.KBUFLOUT)                 THEN
              WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOWRITEI'')')  
              WRITE(NOUT,'('' FEWER ELEMENTS WRITTEN'')')
              WRITE(NOUT,'('' IBUFLIN    : '',I10)') IBUFLIN
              WRITE(NOUT,'('' KBUFLOUT   : '',I10)') KBUFLOUT
              WRITE(NOUT,'('' FILE UNIT  : '',I10)') KUNIT
              WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
              CALL ENDRUN
            ENDIF
          ENDIF
!           KBUFLOUT = KBUFLOUT / NOBYTES
          if (lnewcmaio) then
             KBUFLOUT = KBUFLOUT
          else
             KBUFLOUT = KBUFLOUT / NCMBYTES
          endif
          KUNITS  = -1
        ENDIF

!*          3.3   IEEE STRUCTURE RECONVERSION

#ifdef YCRAY
        IF(LIEEEOUT)      THEN
          CALL IEG2CRAY(8,IEGLEN,KBUFER,0,KBUFER,1)  
        ENDIF  
#endif
!*
!-----------------------------------------------------------------------

!        4.       FORMATED FORTRAN FILE
!                 ---------------------

      ELSEIF(KFILETYP.EQ.NFILETYP( 6))       THEN
        WRITE(KUNIT,*) (KBUFER(JW),JW=1,KBUFLIN)
!*
!-----------------------------------------------------------------------

!        5.       UNKNOWN FILE TYPE
!                 -----------------

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOWRITEI'')')  
        WRITE(NOUT,'('' NOT KNOWN FILE TYPE;'',I10)') KFILETYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        6.       RETURN
!                 ------

      RETURN
      END SUBROUTINE IOWRITEI
