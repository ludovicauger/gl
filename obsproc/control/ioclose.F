      SUBROUTINE IOCLOSE(KFILETYP,KUNIT,CDUNIT)

!**** SUBROUTINE IOCLOSE - HAT ROUTINE FOR IO CLOSE

!        D. VASILJEVIC     ECMWF    14/02/1992

!**   PURPOSE
!     -------

!        IO HAT ROUTINE

!**   INTERFACE
!     ---------

!        CALL IOCLOSE(KFILETYP,KUNIT,CDUNIT)
!     WHERE:
!           KFILETYP = FILE TYPE
!           KUNIT    = UNIT NO.
!           CDUNIT   = UNIT NAME

!        IOCLOSE IS CALLED BY

!**   METHOD
!     ------

!        AN APPROPIRIATE IO CLOSE ACTION IS TAKEN.

!**   EXTERNALS
!     ---------


!        ENDRUN - ABORT
!        PBLOSE - CLOSE FILE

!**   MODIFICATIONS
!     -------------


!-----------------------------------------------------------------------


      USE YOMIOD   , ONLY : LBUFERIO ,NOUT     ,NFILETYP,
     &                      lnewcmaio, lnewbufrio,
     &                      lsyncwrite
      USE distio   , ONLY : dist_close
      USE COMRUN   , ONLY : LMPP

#include "implic.h"
      CHARACTER*(*)
     & CDUNIT
!*
!-----------------------------------------------------------------------

!        1.       CLOSE FILE
!                 ----------


!*          1.1   NAMELIST FILE; THERE ARE NO RETURN CODES

      IF(KFILETYP.EQ.NFILETYP( 1))            THEN

         if (LMPP) then
!--      Distributed memory close for NAMELIST-files
!        that have been collectively opened (ultimately all PEs 
!        simulatenously, but everyone assigned to a local NAMELIST)
            call DIST_CLOSE(KUNIT,STATUS='KEEP')
         else
            CLOSE(KUNIT,STATUS='KEEP')
         endif

!*          1.2   ORDINARY FILE; THERE ARE NO RETURN CODES

      ELSEIF(KFILETYP.EQ.NFILETYP( 2))       THEN 
        CLOSE(KUNIT,STATUS='KEEP')

!*          1.3   BUFR FILE

      ELSEIF(KFILETYP.EQ.NFILETYP( 3))       THEN 

!*          1.3.1 BUFFER IN/OUT CASE; THERE ARE NO RETURN CODES:

        IF(LBUFERIO)                  THEN
          CLOSE(KUNIT,STATUS='KEEP')

!*          1.3.2 USING PBCLOSE CASE; RETURN CODES:
!                  1.  0 = OK
!                  2. -1 = ERROR IN HANDLING THE FILE

        ELSE
          IRET   = 0
          CALL PBCLOSE(KUNIT,IRET)
          IF(IRET.NE.0)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOCLOSE'')')  
            WRITE(NOUT,'('' COULD NOT CLOSE THE BUFR FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  : '',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
            CALL ENDRUN
          ENDIF
        ENDIF

!*          1.4   CMA FILE

      ELSEIF(KFILETYP.EQ.NFILETYP( 4))       THEN 

!*          1.4.1 BUFFER IN/OUT CASE; THERE ARE NO RETURN CODES:

        IF(LBUFERIO)                  THEN
          CLOSE(KUNIT,STATUS='KEEP')

!*          1.4.2 USING PBCLOSE CASE; RETURN CODES:
!                  1.  0 = OK
!                  2. -1 = ERROR IN HANDLING THE FILE

        ELSE
          IRET   = 0

!-- To synchronize flush ... just in case the file was opened for WRITE

          if (lmpp.and.lsyncwrite) call mpe_lock  (0, iretlock)
          if (lnewcmaio) then
             CALL cma_close(KUNIT,IRET)
          else
             CALL PBCLOSE(KUNIT,IRET)
          endif
          if (lmpp.and.lsyncwrite) call mpe_unlock(0, iretlock)

          IF(IRET.NE.0)                      THEN
            WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOCLOSE'')')  
            WRITE(NOUT,'('' COULD NOT CLOSE THE CMA FILE'')')
            WRITE(NOUT,'('' RETURN CODE: '',I10)') IRET
            WRITE(NOUT,'('' FILE UNIT  : '',I10)') KUNIT
            WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
            CALL ENDRUN
          ENDIF
        ENDIF

!*          1.5   UNKNOWN FILE TYPE

      ELSE
        WRITE(NOUT,'(''0ERROR IN SUBROUTINE IOCLOSE'')')  
        WRITE(NOUT,'('' FILE TYPE NOT KNOWN:'',I10)') KFILETYP
        CALL ENDRUN
      ENDIF

!*          1.6   FILE CLOSED

      WRITE(NOUT,'('' FILE CLOSED FOR:'')')
      WRITE(NOUT,'('' FILE UNIT  : '',I10)') KUNIT
      WRITE(NOUT,'('' FILE NAME  : '',A)')   CDUNIT
!*
!-----------------------------------------------------------------------

!        2.       RETURN
!                 ------

      RETURN
      END SUBROUTINE IOCLOSE
