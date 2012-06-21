      SUBROUTINE IOREAD(KFILETYP,CDNAME,KUNIT,CDUNIT,PBUFER,KBUFLIN,
     &                  KBUFLOUT,KUNITS)

!**** SUBROUTINE IOREAD - HAT ROUTINE FOR IO READ

!        D. VASILJEVIC     ECMWF    14/02/1992

!**   PURPOSE
!     -------

!        IO HAT ROUTINE

!**   INTERFACE
!     ---------

!        CALL IOREAD(KFILETYP,CDNAME,KUNIT,CDUNIT,PBUFER,KBUFLIN,
!                    KBUFLOUT,KUNITS)
!     WHERE:
!           KFILETYP = FILE TYPE
!           CDNAME   = IF NAMELIST TYPE ITS NAME
!           KUNIT    = UNIT NO.
!           CDUNIT   = UNIT NAME
!           PBUFER   = ADDRESS OF READ
!           KBUFLIN  = RECORD LENGTH (ON INPUT)
!           KBUFLOUT = RECORD LENGTH (ON OUTPUT)
!           KUNITS   = UNIT STATUS

!        IOREAD IS CALLED BY IOREQ

!**   METHOD
!     ------

!        AN APPROPIRIATE IO READ ACTION IS TAKEN.

!**   EXTERNALS
!     ---------


!        ENDRUN   - ABORT
!        READS    - READ A SEQUENTIAL FILE
!        CHECKIO  - CHECK FOR I/O COMPLETION
!        PBBUFR   - READ BUFR FILE
!        PBREAD   - READ NON-BUFR FILE
!        IOREADNL - READ NAMELIST
!        GRECLEN  - GET REC. LENGTH
!        IEEE2CRY - IEEE TO CRAY

!**   MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE COMRUN   , ONLY : LMPP
      USE YOMNUMC  , ONLY : NOBYTES  ,NCMBYTES
      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NFILETYP,
     &                      lnewcmaio, lnewbufrio,
     &                      lsyncread, nsynclim

#include "implic.h"
      CHARACTER*(*)
     & CDNAME,CDUNIT

!-----------------------------------------------------------------------

      REAL
     & PBUFER(KBUFLIN)

!-----------------------------------------------------------------------

!*

!        0.       PRESET
!                 ------

      IBUFLIN = KBUFLIN  

!-----------------------------------------------------------------------

!*

!        1.       READ IN NAMELIST FILE
!                 ---------------------

      IF(KFILETYP.EQ.NFILETYP( 1))            THEN

!*          1.1   GET A NAMELIST

        CALL IOREADNL(CDNAME,KUNIT,CDUNIT)
!*
!-----------------------------------------------------------------------

!        2.       READ IN ORDINARY FILE
!                 ---------------------

      ELSEIF(KFILETYP.EQ.NFILETYP( 2).OR.
     &        KFILETYP.EQ.NFILETYP( 6)    )       THEN

!*          2.1   READ IN UNFORMATED FILE

        IF(KFILETYP.EQ.      NFILETYP( 2))          THEN
          READ(KUNIT,END=2101) (PBUFER(JR),JR=1,IBUFLIN)
          KUNITS = -1
          GO TO 7
 2101     CONTINUE
          KUNITS =  0

!*          2.2   READ IN FORMATED FILE

        ELSEIF(KFILETYP.EQ.NFILETYP( 6))           THEN
          READ(KUNIT,*,END=2201) PBUFER
          KUNITS = -1
          GO TO 7
 2201     CONTINUE
          KUNITS =  0
        ENDIF
!*
!-----------------------------------------------------------------------

!        3.       READ IN BUFR FILE
!                 -----------------

      ELSEIF(KFILETYP.EQ.NFILETYP( 3))       THEN

!*          3.1   READ IN USING BUFFER IN
!                 BUFFER IN (FULL RECORD READ MODE) RETURN CODES:
!                  1. -1 = READ OK
!                  2.  0 = EOF
!                  3.  1 = PARTIALLY RECOVERED ERROR OCCURRED
!                  4.  2 = UNRECOVERED ERROR OCCURRED 

        IF(LBUFERIO)                     THEN
          CALL READS  (KUNIT,PBUFER,IBUFLIN)
          CALL CHECKIO(KUNIT,KUNITS)
          IF(KUNITS.EQ.-1)                      THEN
            CALL GRECLEN(KUNIT,KBUFLOUT)
!	           KBUFLOUT = LENGTH(KUNIT)
          ENDIF  

!*          3.2   READ IN USING PB...

        ELSE
          IBUFLIN  = IBUFLIN * NOBYTES
          IRET    = 0  

!*          3.2.1 UNIT STATUS CODES ARE CONVERTED TO
!                 LOOK LIKE BUFFER IN ONES
!                 PBBUFR RETURN CODES:
!                  1.  0 = READ OK
!                  2. -1 = EOF
!                  3. -2 = FILE HANDLING ERROR
!                  4. -3 = ARRAY TOO SMALL

          if (lmpp.and.lsyncread.and.
     &        IBUFLIN > nsynclim) call mpe_lock  (0, iretlock)
          CALL PBBUFR(KUNIT,PBUFER,IBUFLIN,KBUFLOUT,IRET)
          if (lmpp.and.lsyncread.and.
     &        IBUFLIN > nsynclim) call mpe_unlock(0, iretlock)
          IF(IRET.LT.-1)                        THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOREAD'')')  
            WRITE(NOUT,'('' COULD NOT READ BUFR FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  : '',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
            CALL ENDRUN
          ELSEIF(IRET.EQ.-1)                 THEN
            KUNITS  = IRET + 1
          ELSE
!               KBUFLOUT = KBUFLOUT / NOBYTES
!               KBUFLOUT = KBUFLOUT + 1
            KBUFLOUT = (KBUFLOUT + NOBYTES - 1)/ NOBYTES
            KUNITS  = IRET - 1
          ENDIF
        ENDIF
!*
!-----------------------------------------------------------------------

!        4.       READ IN CMA FILE
!                 ----------------

      ELSEIF(KFILETYP.EQ.NFILETYP( 4))       THEN

!*          4.1   READ IN USING BUFFER IN
!                 BUFFER IN (FULL RECORD READ MODE) RETURN CODES:
!                  1. -1 = READ OK
!                  2.  0 = EOF
!                  3.  1 = PARTIALLY RECOVERED ERROR OCCURRED
!                  4.  2 = UNRECOVERED ERROR OCCURRED 

        IF(LBUFERIO)                     THEN
          CALL READS  (KUNIT,PBUFER,IBUFLIN)
          CALL CHECKIO(KUNIT,KUNITS)
          IF(KUNITS.EQ.-1)                      THEN
            CALL GRECLEN(KUNIT,KBUFLOUT)
!              KBUFLOUT = LENGTH(KUNIT)
          ENDIF  

!*          4.2   READ IN USING PB...

        ELSE

!*          4.2.1 UNIT STATUS CODES ARE CONVERTED TO
!                 LOOK LIKE BUFFER IN ONES
!                 PBREAD RETURN CODES:
!                  1.  0 = READ OK
!                  2. -1 = EOF
!                  3. -2 = FILE HANDLING ERROR

          IRET    = 0  

          if (lmpp.and.lsyncread .and.
     &        IBUFLIN > nsynclim) call mpe_lock  (0, iretlock)
          if (lnewcmaio) then
             IBUFLIN  = IBUFLIN
             CALL cma_read(KUNIT,PBUFER,IBUFLIN,IRET)
          else
!            IBUFLIN  = IBUFLIN * NOBYTES
             IBUFLIN  = IBUFLIN * NCMBYTES
             CALL PBREAD(KUNIT,PBUFER,IBUFLIN,IRET)
          endif
          if (lmpp.and.lsyncread .and.
     &        IBUFLIN > nsynclim) call mpe_unlock(0, iretlock)

          IF(IRET.LT.-1)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOREAD'')')  
            WRITE(NOUT,'('' COULD NOT READ CMA FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  : '',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
            CALL ENDRUN
          ELSEIF(IRET.EQ.-1)                 THEN
            KUNITS  = IRET + 1
          ELSE
            KUNITS  = -1
          ENDIF
!           KBUFLOUT = IRET / NOBYTES
          if (lnewcmaio) then
             KBUFLOUT = IRET
          else
             KBUFLOUT = IRET / NCMBYTES
          endif
        ENDIF

!*          4.3   IEEE STRUCTURE RECONVERSION

#ifdef YCRAY
        IEGLEN   = KBUFLOUT
        IF(LIEEEIN)     THEN
          CALL IEG2CRAY(8,IEGLEN,PBUFER,0,PBUFER,1)
        ENDIF
#endif
!*
!-----------------------------------------------------------------------

!        5.       READ IN A FILE (NON CMA/BUFR/ORDINARY)
!                 --------------------------------------

      ELSEIF(KFILETYP.EQ.NFILETYP( 5))       THEN

!*          5.1   READ IN USING BUFFER IN
!                 BUFFER IN (FULL RECORD READ MODE) RETURN CODES:
!                  1. -1 = READ OK
!                  2.  0 = EOF
!                  3.  1 = PARTIALLY RECOVERED ERROR OCCURRED
!                  4.  2 = UNRECOVERED ERROR OCCURRED 

        IF(LBUFERIO)                     THEN
          CALL READS  (KUNIT,PBUFER,IBUFLIN)
          CALL CHECKIO(KUNIT,KUNITS)
          IF(KUNITS.EQ.-1)                      THEN
            CALL GRECLEN(KUNIT,KBUFLOUT)
!              KBUFLOUT = LENGTH(KUNIT)
          ENDIF  

!*          5.2   READ IN USING PB...

        ELSE
          IBUFLIN  = IBUFLIN * NOBYTES
          IRET    = 0  

!*          5.2.1 UNIT STATUS CODES ARE CONVERTED TO
!                 LOOK LIKE BUFFER IN ONES
!                 PBREAD RETURN CODES:
!                  1.  0 = READ OK
!                  2. -1 = EOF
!                  3. -2 = FILE HANDLING ERROR

          CALL PBREAD(KUNIT,PBUFER,IBUFLIN,IRET)
          IF(IRET.LT.-1)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOREAD'')')  
            WRITE(NOUT,'('' COULD NOT READ NON-BUFR/CMA FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  : '',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
            CALL ENDRUN
          ELSEIF(IRET.EQ.-1)                 THEN
            KUNITS  = IRET + 1
          ELSE
            KUNITS  = -1
          ENDIF
          KBUFLOUT = IRET / NOBYTES
        ENDIF
!*
!-----------------------------------------------------------------------

!        6.       UNKNOWN FILE TYPE
!                 -----------------

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOREAD'')')  
        WRITE(NOUT,'('' NOT KNOWN FILE TYPE:'',I10)') KFILETYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        7.       RETURN
!                 ------

 7    CONTINUE
      RETURN
      END SUBROUTINE IOREAD
