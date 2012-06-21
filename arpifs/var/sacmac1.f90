      SUBROUTINE SACMAC1

!**** *SACMAC1*  - Save CMA files in configuration NCONF=1.

!     Purpose.
!     --------
!           Save CMA files in configuration NCONF=1

!**   Interface.
!     ----------
!        *CALL* *SACMAC1 (from CNT1)

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.   WRITEOBA  - Write out CMA file
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Jean-Noel Thepaut  *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-11-26
!        M.Hamrud : 95-09-25 New CMA format
!     ------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBFNUM
      USE YOMCT0   , ONLY : LOBS     ,LOBSIO
      USE YOMLUN   , ONLY : NULOUT   ,NCMAFL
      USE YOMCUN   , ONLY : CMAFILES
      USE YOMECTAB , ONLY : NTSLPT

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------

!*     1.  SAVE CMA FILES.
!          ---------------

      IF(LOBS)           THEN
        IF(.NOT.LOBSIO)    THEN
          DO JCMNUM=1,NOBFNUM
            WRITE(NULOUT,'('' ** WRITE-OUT OBS. (CMA) '')')
            WRITE(NULOUT,'(''    FILE UNIT NO.: '',I4)')
     &            NCMAFL  (JCMNUM)
            WRITE(NULOUT,'(''    FILE NAME    : '',A)')
     &            CMAFILES(JCMNUM)
            IADDRC=NTSLPT(JCMNUM)+1
            CALL WRITEOBA(NCMAFL(JCMNUM),CMAFILES(JCMNUM),
     &                    JCMNUM,IADDRC)
          ENDDO
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*     2.  EVALUATE COST-FUNCTION.
!          -----------------------

      CALL EVCOST(ZF)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SACMAC1
