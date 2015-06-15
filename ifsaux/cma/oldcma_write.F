#ifdef T3D
#ifdef CRAY
#undef CRAY
!!!!/* Since T3D is an IEEE-machine */
#endif
#endif
      SUBROUTINE OLDCMA_WRITE(KUNIT, PBUF, KBUFSIZE, KWHAT, KRET)
      USE PARKIND1, ONLY : JPIM, JPRB
      USE YOMHOOK , ONLY : LHOOK, DR_HOOK

      IMPLICIT NONE

!
!***  SUBROUTINE oldCMA_WRITE(kunit, pbuf, kbufsize, kwhat, kret)
!
!     Sami Saarinen, ECMWF, 19/8/95
!     Sami Saarinen, ECMWF, 12/11/97 : gradually becomes obsolete
!
!***  Purpose:
!
!     To write data to the Comprehensive Memory Array (CMA) file
!
!***  Externals:
!
!     PBWRITE    - Writes specified number of bytes to the CMA-file
!
!     Applicable to Cray PVP-versions only:
!
!     CRAY2IEG   - Converts Cray/PVP 64-bit f.p. to 64-bit IEEE-f.p.
!     CLEARFI    - Clears the floating point interrupts
!     SETFI      - Resets the floating point interrupts
!
!***  Notes:
!
!     Coded in Fortran-90
!
!*** Input variables
      INTEGER(KIND=JPIM), INTENT(IN) :: KUNIT ! PBIO file pointer
      INTEGER(KIND=JPIM), INTENT(IN) :: KWHAT ! Type of write:
                                   ! 0 = Write/update DDRs at the beginning
                                   !-1 = Write all the reports in pbuf
      INTEGER(KIND=JPIM), INTENT(IN) :: KBUFSIZE ! Length of the output pbuf-array
      REAL(KIND=JPRB), INTENT(IN) :: PBUF(KBUFSIZE)  ! Output array
!***  Output variables
      INTEGER(KIND=JPIM), INTENT(OUT):: KRET  ! Return code:
                                   !   >= 0 , # of dp-words written
                                   ! -1 = Error in writing data
                                   ! -3 = Real size not equal to 8 (bytes)
!-----------------------------------------------------------------------
! === END OF INTERFACE BLOCK ===

      INTEGER(KIND=JPIM) :: IBUFSIZE, IBUFWRITTEN, IRET_PBIO
      INTEGER(KIND=JPIM) :: NOBYTES
      REAL(KIND=JPRB) :: ZITEM
#ifdef CRAY
#ifndef CMA_STACK_SIZE
#define CMA_STACK_SIZE 32 * 512
#endif
      INTEGER(KIND=JPIM), PARAMETER :: JP_BUFSIZE = CMA_STACK_SIZE
      REAL(KIND=8) :: ZTMP(JP_BUFSIZE)
#endif

!-----------------------------------------------------------------------
!
!     1. Reposition the file at the beginning if writing DDRs
!        ----------------------------------------------------
!

      REAL(KIND=JPRB) :: ZHOOK_HANDLE
      IF (LHOOK) CALL DR_HOOK('OLDCMA_WRITE',0,ZHOOK_HANDLE)
      IF (KWHAT ==  0) CALL OLDCMA_REWIND(KUNIT, IRET_PBIO)

!-----------------------------------------------------------------------
!
!     2. Write data into the file
!        ------------------------
!

      INQUIRE(IOLENGTH=NOBYTES) ZITEM
      IF (NOBYTES /= 8) THEN
         KRET = -3
         IF (LHOOK) CALL DR_HOOK('OLDCMA_WRITE',1,ZHOOK_HANDLE)
         RETURN
      ENDIF

      IBUFWRITTEN = 0

      DO WHILE (IBUFWRITTEN < KBUFSIZE)
#ifdef CRAY
!
!     2.1 Exclusive for Cray PVP versions only:
!         Data is written in max chunks of CMA_STACK_SIZE -words
!         (a /lib/cpp definable parameter)
!
#define ZBUF ZTMP
         IBUFSIZE = MIN(JP_BUFSIZE, KBUFSIZE - IBUFWRITTEN)
#ifndef NO_IEEE
         CALL CLEARFI()
         CALL CRAY2IEG(8, IBUFSIZE, ZTMP, 0, PBUF(IBUFWRITTEN+1), 1)
         CALL SETFI()
#else
         ZTMP(1:IBUFSIZE) = PBUF(IBUFWRITTEN+1:IBUFWRITTEN+IBUFSIZE)
#endif
#else
!
!     2.2 All other machines write data in a "one-shot"
!
#define ZBUF PBUF
         IBUFSIZE = KBUFSIZE
#endif
         CALL PBWRITE(KUNIT, ZBUF, NOBYTES * IBUFSIZE, IRET_PBIO)

         IF ( IRET_PBIO <  0 .OR.                                       &
     &        IRET_PBIO /= NOBYTES * IBUFSIZE ) THEN
            KRET = -1
            IF (LHOOK) CALL DR_HOOK('OLDCMA_WRITE',1,ZHOOK_HANDLE)
            RETURN
         ENDIF

         IBUFWRITTEN = IBUFWRITTEN + IBUFSIZE
      ENDDO

      KRET = IBUFWRITTEN

      IF (LHOOK) CALL DR_HOOK('OLDCMA_WRITE',1,ZHOOK_HANDLE)

#undef ZBUF

      END SUBROUTINE OLDCMA_WRITE
