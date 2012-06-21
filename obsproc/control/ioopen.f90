      SUBROUTINE IOOPEN(KIORQTYP,KFILETYP,KUNIT,CDUNIT)

!**** SUBROUTINE IOOPEN - OPEN I/O DEVICE

!        D. VASILJEVIC     ECMWF    14/02/1992

!**   PURPOSE
!     -------

!        IO OPEN HAT ROUTINE

!**   INTERFACE
!     ---------

!        CALL IOOPEN(KIORQTYP,KFILETYP,KUNIT,CDUNIT)
!     WHERE:
!           KIORQTYP = READ/WRITE/OPEN/CLOSE/REWIND
!           KFILETYP = FILE TYPE (NAMELIST/ORDINARY/BUFR/CMA)
!           KUNIT    = UNIT NO.
!           CDUNIT   = UNIT NAME

!        IOOPEN IS CALLED BY

!**   METHOD
!     ------

!        APPROPIRIATE IO OPEN ACTION IS TAKEN.

!**   EXTERNALS
!     ---------


!        ENDRUN - ABORT
!        PBOPEN - OPEN FILE

!**   MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NIORQTYP ,NFILETYP,
     &                      lnewcmaio, lnewbufrio, lsyncread
      USE distio   , ONLY : dist_open
      USE COMRUN   , ONLY : LMPP

#include "implic.h"
      CHARACTER*(*)
     & CDUNIT

!-----------------------------------------------------------------------

      CHARACTER*9
     & CLFORM

!-----------------------------------------------------------------------

      CHARACTER*11
     & CLUNFO
!*
!-----------------------------------------------------------------------


!        1.       OPEN I/O REQUEST PREPARATION
!                 ----------------------------

      CLFORM  = 'FORMATTED'
      CLUNFO  = 'UNFORMATTED'
!*
!-----------------------------------------------------------------------

!        2.       OPEN NAMELIST FILE
!                 ------------------

      IF(KFILETYP.EQ.NFILETYP( 1))            THEN

!*          2.1   OPEN MODE (USE OPEN; THERE ARE NO RETURN CODES)


!*          2.1.1 OLD FILE

        IF(KIORQTYP.EQ.NIORQTYP( 3))            THEN
          CLMODE = 'OLD'

!*          2.1.2 NEW FILE

        ELSEIF(KIORQTYP.EQ.NIORQTYP( 4))       THEN
          CLMODE = 'NEW'

!*          2.1.3 UNKNOWN MODE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOOPEN'')')  
          WRITE(NOUT,'('' COULD NOT OPEN NAMELIST FILE;'',
     &     '' OPENNING CODE NOT KNOWN'')')
          WRITE(NOUT,'('' OPENNING CODE:'',I10)') KIORQTYP
          WRITE(NOUT,'('' FILE UNIT    :'',I10)') KUNIT
          WRITE(NOUT,'('' FILE NAME    :'',A)')   CDUNIT
          CALL ENDRUN
        ENDIF

!*          2.2   OPEN (namelist file)

        if (LMPP) then
!--     Distributed memory open for NAMELIST-files
!       that are intented to be opened collectively by all PEs,
!       but physical files will be "local disk" resident ($MRFSDIR)
           call DIST_OPEN(KUNIT,FILE=CDUNIT,STATUS=CLMODE,FORM=CLFORM)
        else
           OPEN(KUNIT,FILE=CDUNIT,STATUS=CLMODE,FORM=CLFORM)
        endif

!*
!-----------------------------------------------------------------------

!        3.       OPEN ORDINARY FILE
!                 ------------------

      ELSEIF(KFILETYP.EQ.NFILETYP( 2))       THEN 

!*          3.1   OPEN MODE (USE OPEN; THERE ARE NO RETURN CODES)


!*          3.1.1 OLD FILE

        IF(KIORQTYP.EQ.NIORQTYP( 3).OR.
     &   KIORQTYP.EQ.NIORQTYP( 5)    )            THEN
          CLMODE = 'OLD'

!*          3.1.2 NEW FILE

        ELSEIF(KIORQTYP.EQ.NIORQTYP( 4).OR.
     &   KIORQTYP.EQ.NIORQTYP( 6)    )       THEN
          CLMODE = 'NEW'

!*          3.1.3 UNKNOWN MODE

        ELSE  
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOOPEN'')')  
          WRITE(NOUT,'('' COULD NOT OPEN ORDINARY FILE;'',
     &     '' OPENNING CODE NOT KNOWN'')')
          WRITE(NOUT,'('' OPENNING CODE:'',I10)') KIORQTYP
          WRITE(NOUT,'('' FILE UNIT    :'',I10)') KUNIT
          WRITE(NOUT,'('' FILE NAME    :'',A)')   CDUNIT
          CALL ENDRUN
        ENDIF

!*          3.2   OPEN

        IF(KIORQTYP.EQ.     NIORQTYP( 3).OR.
     &   KIORQTYP.EQ.     NIORQTYP( 4)    ) THEN
          OPEN(KUNIT,FILE=CDUNIT,STATUS=CLMODE,FORM=CLUNFO)
        ELSEIF(KIORQTYP.EQ.NIORQTYP( 5).OR.
     &   KIORQTYP.EQ.NIORQTYP( 6)    ) THEN
          OPEN(KUNIT,FILE=CDUNIT,STATUS=CLMODE,FORM=CLFORM)
        ELSE
          WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOOPEN'')')  
          WRITE(NOUT,'('' COULD NOT OPEN ORDINARY FILE;'',
     &     '' FORMATED/UNFORMATTED CODE NOT KNOWN'')')
          WRITE(NOUT,'('' OPENNING CODE:'',I10)') KIORQTYP
          WRITE(NOUT,'('' FILE UNIT    :'',I10)') KUNIT
          WRITE(NOUT,'('' FILE NAME    :'',A)')   CDUNIT
          CALL ENDRUN
        ENDIF
!*
!-----------------------------------------------------------------------

!        4.       OPEN BUFR FILE
!                 --------------

      ELSEIF(KFILETYP.EQ.NFILETYP( 3))       THEN 

!*          4.1   BUFFER IN/OUT OPEN MODE (USE OPEN;
!                 THERE ARE NO RETURN CODES)

        IF(LBUFERIO)                            THEN

!*          4.1.1 OLD MODE (USE OPEN; THERE ARE NO RETURN CODES)

          IF(KIORQTYP.EQ.NIORQTYP( 3))            THEN
            CLMODE = 'OLD'

!*          4.1.2 NEW MODE (USE OPEN; THERE ARE NO RETURN CODES)

          ELSEIF(KIORQTYP.EQ.NIORQTYP( 4))       THEN
            CLMODE = 'NEW'

!*          4.1.3 UNKNOWN MODE

          ELSE  
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOOPEN'')')  
            WRITE(NOUT,'('' COULD NOT OPEN BUFR FILE;'',
     &       '' OPENNING CODE NOT KNOWN'')')
            WRITE(NOUT,'('' OPENNING CODE:'',I10)') KIORQTYP
            WRITE(NOUT,'('' FILE UNIT    :'',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME    :'',A)')   CDUNIT
            CALL ENDRUN
          ENDIF

!*          4.1.4 OPEN

          OPEN(KUNIT,FILE=CDUNIT,STATUS=CLMODE,FORM=CLUNFO)

!*          4.2   PBOPEN OPEN MODE:
!                 RETURN CODES:
!                  1.  0 = OK
!                  2. -1 = COULD NOT OPEN FILE
!                  3. -2 = INVALID FILE NAME
!                  4. -3 = INVALID OPEN MODE SPEC.

        ELSE

!*          4.2.1 READ MODE

          IF(KIORQTYP.EQ.NIORQTYP( 1))               THEN
            CLMODE = 'r'

!*          4.2.2 WRITE MODE

          ELSEIF(KIORQTYP.EQ.NIORQTYP( 2))          THEN
            CLMODE = 'w'

!*          4.2.3 UNKNOWN MODE

          ELSE
            WRITE(NOUT,'('' COULD NOT OPEN BUFR FILE;'',
     &       '' OPENNING CODE NOT KNOWN'')')
            WRITE(NOUT,'('' OPENNING CODE:'',I10)') KIORQTYP
            WRITE(NOUT,'('' FILE UNIT    :'',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME    :'',A)')   CDUNIT
            CALL ENDRUN
          ENDIF

!*          4.2.4 OPEN

          IRET   = 0
          CALL PBOPEN(KUNIT,CDUNIT,CLMODE,IRET)
          IF(IRET.NE.0)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOOPEN'')')  
            WRITE(NOUT,'('' COULD NOT OPEN BUFR FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  :'',I10)')  KUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
            CALL ENDRUN
          ENDIF
        ENDIF
!*
!-----------------------------------------------------------------------

!        5.       OPEN CMA FILE
!                 -------------

      ELSEIF(KFILETYP.EQ.NFILETYP( 4))       THEN 

!*          5.1   BUFFER IN/OUT OPEN MODE (USE OPEN;
!                 THERE ARE NO RETURN CODES)

        IF(LBUFERIO)                            THEN

!*          5.1.1 OLD MODE (USE OPEN; THERE ARE NO RETURN CODES)

          IF(KIORQTYP.EQ.NIORQTYP( 3))            THEN
            CLMODE = 'OLD'

!*          5.1.2 NEW MODE (USE OPEN; THERE ARE NO RETURN CODES)

          ELSEIF(KIORQTYP.EQ.NIORQTYP( 4))       THEN
            CLMODE = 'NEW'

!*          5.1.3 UNKNOWN MODE

          ELSE  
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOOPEN'')')  
            WRITE(NOUT,'('' COULD NOT OPEN CMA FILE;'',
     &       '' OPENNING CODE NOT KNOWN'')')
            WRITE(NOUT,'('' OPENNING CODE:'',I10)') KIORQTYP
            WRITE(NOUT,'('' FILE UNIT    :'',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME    :'',A)')   CDUNIT
            CALL ENDRUN
          ENDIF

!*          5.1.4 OPEN

          OPEN(KUNIT,FILE=CDUNIT,STATUS=CLMODE,FORM=CLUNFO)

!*          5.2   PBOPEN OPEN MODE:
!                 RETURN CODES:
!                  1.  0 = OK
!                  2. -1 = COULD NOT OPEN FILE
!                  3. -2 = INVALID FILE NAME
!                  4. -3 = INVALID OPEN MODE SPEC.

        ELSE

!*          5.2.1 READ MODE

          IF(KIORQTYP.EQ.NIORQTYP( 1))               THEN
            CLMODE = 'r'

!*          5.2.2 WRITE MODE

          ELSEIF(KIORQTYP.EQ.NIORQTYP( 2))          THEN
            CLMODE = 'w'

!*          5.2.3 UNKNOWN MODE

          ELSE
            WRITE(NOUT,'('' COULD NOT OPEN BUFR FILE;'',
     &       '' OPENNING CODE NOT KNOWN'')')
            WRITE(NOUT,'('' OPENNING CODE:'',I10)') KIORQTYP
            WRITE(NOUT,'('' FILE UNIT    :'',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME    :'',A)')   CDUNIT
            CALL ENDRUN
          ENDIF

!*          5.2.4 OPEN

          IRET   = 0
          if (lnewcmaio) then
            call cma_stat(NOUT, 1, ioldstat) ! Enables I/O-statistics upon close
            if (lmpp.and.
     &          CLMODE=='r'.and.lsyncread) call mpe_lock  (0, iretlock)
            CALL cma_attach(KUNIT, CDUNIT, CLMODE, IRET)
            if (lmpp.and.
     &          CLMODE=='r'.and.lsyncread) call mpe_unlock(0, iretlock)
            IF(IRET.LT.1)                      THEN
                WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOOPEN'')')  
                WRITE(NOUT,'('' COULD NOT ATTACH TO CMA FILE'')')
                WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
                WRITE(NOUT,'('' FILE UNIT  :'',I10)')  KUNIT
                WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
                CALL ENDRUN
             ENDIF
          else
             CALL PBOPEN(KUNIT,CDUNIT,CLMODE,IRET)
             IF(IRET.NE.0)                      THEN
                WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOOPEN'')')  
                WRITE(NOUT,'('' COULD NOT OPEN CMA FILE'')')
                WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
                WRITE(NOUT,'('' FILE UNIT  :'',I10)')  KUNIT
                WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
                CALL ENDRUN
             ENDIF
          endif
        ENDIF
!*
!-----------------------------------------------------------------------

!        6.       UNKNOWN FILE TYPE
!                 -----------------

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOOPEN'')')  
        WRITE(NOUT,'('' FILE TYPE NOT KNOWN:'',I10)') KFILETYP
        CALL ENDRUN
      ENDIF
!*
!-----------------------------------------------------------------------

!        7.       FILE OPENED
!                 -----------

      WRITE(NOUT,'('' FILE OPENED:'')')
      WRITE(NOUT,'(''    OPENNING MODE:'',A)')   CLMODE
      WRITE(NOUT,'(''    FILE UNIT    :'',I10)') KUNIT
      WRITE(NOUT,'(''    FILE NAME    :'',A)')   CDUNIT
!*
!-----------------------------------------------------------------------

!        8.       RETURN
!                 ------

      RETURN
      END SUBROUTINE IOOPEN
