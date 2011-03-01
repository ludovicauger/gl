      SUBROUTINE OSCAT_READ_BUFR(IU_BUFR,LEND)
C
C**** *OSCAT_READ_BUFR*
C
C     AUTHOR.
C     -------
C          H. HERSBACH      *ECMWF*       05/05/10
C
C     MODIFICATIONS.
C     --------------
C
      USE BUFR_DIMS
      USE OSCAT_BUFR
      IMPLICIT NONE
C
      INTEGER       :: IU_BUFR,KSUB
      LOGICAL       :: LEND
      INTEGER       :: FIND_BUFRINDEX
      INTEGER       :: IRET,IADD,IVAL

C     ------------------------------------------------------------------
C
      LEND  =.FALSE.
      IF (ISUB==0) THEN
        CALL RDBUFR(IU_BUFR,IRET)

        IF (IRET==1) THEN ! end of BUFR file
           BVALS(1:NVALS)=RVIND
           LEND=.TRUE.
           WRITE(*,*)"Number of BUFR Messages: ",IMESSAGE
           RETURN
        ENDIF
        IMESSAGE=IMESSAGE+1

C   -   Get position of descriptors inside the BUFR subset
        DO IVAL=1,NVALS
           IBPOS(IVAL)= FIND_BUFRINDEX(IDESC(IVAL))
        ENDDO

      ENDIF
      ISUB=ISUB+1

C   - Read data
      IADD=(ISUB-1)*NVDIM1
      DO IVAL=1,NVALS
         BVALS(IVAL)=VALUES(IADD+IBPOS(IVAL))
      ENDDO

      ISUB=MOD(ISUB,NSEC3(3))

      END
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      SUBROUTINE RDBUFR(KUNIT,KERR)

      USE BUFR_DIMS

      IMPLICIT NONE

      INTEGER KUNIT, KERR
      INTEGER ISTATUS,NVDIM2,KTDEXL,KBUFH
C
C-----------------------------------------------------------------
C
      ISTATUS=0
      CALL PBBUFR(KUNIT,KBUFF,JBUFL*8,KBUFL,ISTATUS)

C     TREAT READING ERRORS
C
      KERR=0
      IF(ISTATUS==-2) STOP 'FILE HANDLING PROBLEM'
      IF(ISTATUS==-3) STOP 'ARRAY TOO SMALL FOR PRODUCT'
      IF(ISTATUS==-1) KERR=1        ! END OF FILE

      IF (KERR.NE.0) RETURN

C     DECODE DATA
C
      KBUFH=KBUFL/4+1
      CALL BUS012(KBUFH,KBUFF,NSUP,NSEC0,NSEC1,NSEC2,ISTATUS)
      IF(ISTATUS.NE.0)   KERR=3    ! DECODING ERROR

      NVDIM2=NSUP(6)
      NVDIM1=MIN(JPELEM,JPVALS/NVDIM2)

      ISTATUS=0
      CALL BUFREX(KBUFH,KBUFF,NSUP,NSEC0,NSEC1,NSEC2,NSEC3,NSEC4,
     &     NVDIM1,CNAMES,CUNITS,JPVALS,VALUES,CVALS,ISTATUS)

      IF (ISTATUS.NE.0)  KERR=3    ! DECODING ERROR

      CALL BUSEL(KTDLEN,KTDLST,KTDEXL,KTDEXP,ISTATUS)
C
      END

cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc

      FUNCTION FIND_BUFRINDEX(IDESCR)

      USE BUFR_DIMS, ONLY : NSUP,KTDEXP
      IMPLICIT NONE

      INTEGER :: FIND_BUFRINDEX,IDESCR,I

      FIND_BUFRINDEX=0
      DO I=1,NSUP(5)
         IF(KTDEXP(I) == IDESCR) FIND_BUFRINDEX=I
      ENDDO

      END
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
