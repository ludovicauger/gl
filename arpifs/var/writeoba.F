      SUBROUTINE WRITEOBA(KUNIT,CDUNIT,KFNUM,KADDR)

!**** SUBROUTINE WRITEOBA - WRITE-OUT OF OBS. (CMA) ARRAY

!        D. VASILJEVIC   ECMWF     20/01/1992

!     PURPOSE
!     -------

!        WRIT-OUT OF CMA ARRAY

!**   INTERFACE
!     ---------

!        CALL WRITEOBA(KUNIT,CDUNIT,KFNUM,KADDR)
!        WHERE KUNIT  = OBS. (CMA) ARRAY FILE NUMBER
!              CDUNIT = UNIT NAME
!              KFNUM  = TIME SLOT NO.??
!              KADDR  = AN ADDRESS STARTING) OF OBS. (CMA) ARRAY

!        WRITEOBA IS CALLED FROM SUBROUTINE CVA1 ETC.

!     METHOD
!     ------


!     EXTERNALS
!     ---------


!**   MODIFICATIONS
!     -------------

!        M. HAMRUD       16/09/95 : NEW CMA FORMAT
!        H. JARVINEN     20/09/95 : NEW CMA-FILE FORMAT

!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      USE YOMOBA   , ONLY : ROBSAR   ,ROBDD1   ,ROBDD2   ,MOBDD1   ,
     &            MOBDD2   ,COBDD1   ,COBDD2
      USE YOMCMDDR , ONLY : NCD1AL

      IMPLICIT LOGICAL(L)

      CHARACTER*(*) CDUNIT
      INTEGER INFO(4)

!     ------------------------------------------------------------------


!*       1.       INITIAL DEFINITIONS

!*          1.0   OPEN OBS. FILE

      CALL CMA_OPEN(KUNIT,CDUNIT,'W',INFO,4,IRET)
      IF(IRET.NE.0) THEN
        WRITE(NULERR,'(3A,I8)') ' WRITEOBA:PROBLEM OPENING CMAFILE ',
     &   CDUNIT,' IRET=',IRET 
        CALL ABOR1('WRITEOBA: ABOR1 CALLED')
      ENDIF

!*          1.1   WRITE DDRS

      CALL WRCMADDR(KUNIT,CDUNIT,
     &              MOBDD1(1,KFNUM),ROBDD1(1,KFNUM),COBDD1(KFNUM),
     &              MOBDD2(1,KFNUM),ROBDD2(1,KFNUM),COBDD2(KFNUM))


!*          1.2   WRITE OBS. (CMA) ARRAY FILE

      IWHAT   = -1
      ILENBUF = MOBDD1(NCD1AL,KFNUM)
      CALL CMA_WRITE(KUNIT,ROBSAR(KADDR),ILENBUF,IWHAT,IRET)
      IF(IRET.LT.0) THEN
        WRITE(NULERR,'(3A,I8)') ' WRITEOBA:PROBLEM WRITEING CMAFILE ',
     &   CDUNIT,' IRET=',IRET
        CALL ABOR1('WRITEOBA: ABOR1 CALLED')
      ELSE
        ILENWRITE=IRET
        WRITE(NULOUT,'(A,I8,A)')' WRITEOBA : ',ILENWRITE,
     &   ' DP WORDS WRITTEN '
      ENDIF

!*          2.0   CLOSE OBS. FILE

      CALL CMA_CLOSE(KUNIT,IRET)
      IF(IRET.NE.0) THEN
        WRITE(NULERR,'(3A,I8)') ' WRITEOBA:PROBLEM CLOSING CMAFILE ',
     &   CDUNIT,' IRET=',IRET 
        CALL ABOR1('WRITEOBA: ABOR1 CALLED')
      ENDIF

!*          2.1   UPDATE ADDRESSES

      KADDR          =   KADDR + ILENWRITE
!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE WRITEOBA


