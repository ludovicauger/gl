      SUBROUTINE SUOBA

!**** SUBROUTINE SUOBA - READ OBS. (CMA) ARRAY FILE(S) AND CREATE OBS.
!                        CMA ARRAY

!          D. VASILJEVIC     ECMWF          24/1/1990

!*    METHOD
!     ------
!        THE OBS. (CMA) ARRAY FILE IS READ AND GLOBAL OBS. (CMA) ARRAY
!     IS CREATED.

!*    EXTERNALS
!     ---------
!        SUOBA IS CALLED BY SUBROUTINE SUOBS

!**   EXTERNALS
!     ---------
!        READOBA  - READ AND PROCESS OBS. (CMA) ARRAY RECORDS
!        WRITEOBA - WRITE-OUT CMA

!**   MODIFICATIONS
!     -------------
!        D. VASILJEVIC 23/05/91 : INTRODUCTION OF PROPER TIME SLOTS
!        H. JARVINEN   95/09/20 : NEW CMA- FILE FORMAT
!        M. HAMRUD     95/09/20 : NEW CMA- FILE FORMAT
!        Patrick Moll  96/08/28 - new cleaning of obs
!     ------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBFNUM
      USE YOMCT0   , ONLY : LOBSIO   ,LMESSP   ,LSCREEN  ,LCANARI
      USE YOMECTAB , ONLY : NTSLPT
      USE YOMLUN   , ONLY : NULOUT   ,NCMAFL
      USE YOMCUN   , ONLY : CMAFILES ,NCMA_IO
      USE YOMSCC   , ONLY : LSRERUN
      USE YOMCMA   , ONLY : LECFIO

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------
!        1.       CREATE OBS. (CMA) ARRAY
!                 -----------------------

      WRITE(NULOUT,'('' *** OBSERVATION SET-UP'')')
      WRITE(NULOUT,'(''     ------------------'')')

!*          1.1   READ OBS. (CMA) ARRAY FILE

      IADDRP= 1
      IADDRC= IADDRP
      DO JCMNUM=1,NOBFNUM
        IF(NCMA_IO == 1) THEN
          WRITE(NULOUT,'('' ** READ INPUT OBS. (CMA) '')')
          WRITE(NULOUT,'(''    FILE NAME    : '',A)')  CMAFILES(JCMNUM)
          IF(.NOT.LMESSP) THEN
            NTSLPT(JCMNUM) = IADDRC - 1
          ENDIF
          CALL READOBA(NCMAFL(JCMNUM),CMAFILES(JCMNUM),JCMNUM,IADDRC)
        ENDIF

!*          1.1.7 IF OBS. I/O SCHEME WRITE FILE OUT

!      IF(LOBSIO)             THEN
!         WRITE(NULOUT,'('' ** WRITE-OUT PREPARED OBS. FOR FURTHER PRO'',
!     1                  ''CESSING '')')
!         WRITE(NULOUT,'(''    FILE UNIT NO.: '',I4)')
!     1         NCMAFL  (INEWFU)
!         WRITE(NULOUT,'(''    FILE NAME    : '',A)')
!     1         CMAFILES(INEWFU)
!         IADDRW = IADDRP
!         CALL WRITEOBA(NCMAFL(INEWFU),CMAFILES(INEWFU),
!     2                 JCMNUM,IADDRW)
!      ENDIF

!*          1.1.8 SAVE ADDRESS

        IADDRP=IADDRC

!*          1.1.9 RESET ADDRESSES

        IF(LOBSIO)          THEN
          IADDRP= 1
          IADDRC= IADDRP
        ENDIF

!*          1.2   CLOSE THE LOOP

      ENDDO

!*          1.3   RE-INITIALIZE FLAGS AND EVENTS IN CASE OF RE-RUN

      IF(LSCREEN .AND. LSRERUN) THEN
        CALL REINI
      END IF

!       CREATE GLOBAL OBSERVATION TABLES

      IF (LMESSP) THEN
        IF (LCANARI.AND.LECFIO) THEN
          CALL CANOVO
          CALL MKGLOBSTAB
        ELSEIF (.NOT.LCANARI) THEN
          CALL MKGLOBSTAB
        ENDIF
      ENDIF

!     ------------------------------------------------------------------
      RETURN
      END SUBROUTINE SUOBA
