      MODULE OSCAT_FLAG

      IMPLICIT NONE

      INTEGER, PARAMETER :: NBFLAG = 25
      INTEGER            :: ISFLAG(0:NBFLAG,3)=0
      CHARACTER*60       :: AAFLAG(0:NBFLAG)

      DATA AAFLAG/
     + "-   Regardless of any flag- - - - - - - - - - - - - - - - >",
     + "01: Ascending orbit                                        ", 
     + "02: Descending orbit- - - - - - - - - - - - - - - - - - - >",
     + "03: Outer antenna beam                                     ",
     + "04: Inner antenna beam- - - - - - - - - - - - - - - - - - >",
     + "05: Sigma-0 cell forward of spacecraft                     ",
     + "06: Sigma-0 cell aft of spacecraft- - - - - - - - - - - - >",
     + "07: Land                                                   ",
     + "08: Sea - - - - - - - - - - - - - - - - - - - - - - - - - >",
     + "09: Sigma-0 is poor                                        ",
     + "10: Sigma-0 is OK - - - - - - - - - - - - - - - - - - - - >",
     + "11: Kp is poor                                             ",
     + "12: Kp is OK- - - - - - - - - - - - - - - - - - - - - - - >",
     + "13: Invalid footprint                                      ",
     + "14: Valid footprint - - - - - - - - - - - - - - - - - - - >",
     + "15: Footprint contains saturated slice                     ",
     + "16: Footprint does not contain saturated slice- - - - - - >",
     + "17: No ice                                                 ",
     + "18: Ice as per climatology and ocean as per sigma-0 data- >",
     + "19: Ice as per climatology and sigma-0 data                ",
     + "20: No sigma-0 data and ice flag reproduced from clim. data",
     + "21: Bit No. 21 (reserved)                                  ",
     + "22: Bit No. 22 (reserved) - - - - - - - - - - - - - - - - >",
     + "23: Bit No. 23 (reserved)                                  ",
     + "24: Bit No. 24 (reserved) - - - - - - - - - - - - - - - - >",
     + "25: Bit No. 25 (reserved)                                  "/

      END MODULE OSCAT_FLAG

C -------------------------------------------------------------------

      SUBROUTINE DECODE_OSCAT_FLAG(IFLAG,LOK,
     +                             LASC,LDESC,
     +                             LOUTER,LINNER,
     +                             LFORE,LAFT)

      USE OSCAT_FLAG
      IMPLICIT NONE

      LOGICAL :: LASC,LDESC,LOUTER,LINNER,LFORE,LAFT,LOK
      INTEGER :: IFLAG,I

C   - Antenna identification
      LASC  =BTEST(IFLAG,0)
      LDESC =BTEST(IFLAG,1)
      LOUTER=BTEST(IFLAG,2)
      LINNER=BTEST(IFLAG,3)
      LFORE =BTEST(IFLAG,4)
      LAFT  =BTEST(IFLAG,5)

C   - Some QC
      LOK=.TRUE.
      IF(LASC   .EQV. LDESC )  LOK=.FALSE. ! Inconsistency
      IF(LOUTER .EQV. LINNER)  LOK=.FALSE. ! Inconsistency
      IF(LFORE  .EQV. LAFT  )  LOK=.FALSE. ! Inconsistency
      IF(     BTEST(IFLAG, 7-1)) LOK=.FALSE. ! Land
      IF(.NOT.BTEST(IFLAG, 8-1)) LOK=.FALSE. ! Not sea
      IF(     BTEST(IFLAG, 9-1)) LOK=.FALSE. ! Sigma-0 is poor
      IF(.NOT.BTEST(IFLAG,10-1)) LOK=.FALSE. ! Sigma-0 is not OK
      IF(     BTEST(IFLAG,11-1)) LOK=.FALSE. ! Kp      is poor
      IF(.NOT.BTEST(IFLAG,12-1)) LOK=.FALSE. ! Kp      is not OK
      IF(     BTEST(IFLAG,13-1)) LOK=.FALSE. ! Invalid footprint
      IF(.NOT.BTEST(IFLAG,14-1)) LOK=.FALSE. ! Not valid footprint
      IF(     BTEST(IFLAG,15-1)) LOK=.FALSE. ! Footprint contains saturated slice
      IF(.NOT.BTEST(IFLAG,16-1)) LOK=.FALSE. ! Footprint does contain saturated slice

C   - Update general statistics

                   ISFLAG(0,1)=ISFLAG(0,1)+1
      IF(     LOK) ISFLAG(0,2)=ISFLAG(0,2)+1
      IF(.NOT.LOK) ISFLAG(0,3)=ISFLAG(0,3)+1

      DO I=1,NBFLAG
         IF (BTEST(IFLAG,I-1)) THEN
                         ISFLAG(I,1)=ISFLAG(I,1)+1
            IF(     LOK) ISFLAG(I,2)=ISFLAG(I,2)+1
            IF(.NOT.LOK) ISFLAG(I,3)=ISFLAG(I,3)+1
         ENDIF
      ENDDO

      END

C -------------------------------------------------------------------

      SUBROUTINE WRITE_OSCAT_FLAG_STAT

      USE OSCAT_FLAG
      IMPLICIT NONE

      INTEGER :: I

      WRITE(*,'(86A1)')("-",I=1,86)
      WRITE(*,'(A60,A2,3A8)')"Oceansat-2 quality flag statistics",
     +                       ": ","ALL","QC OK","NOT OK"
      DO I=0,NBFLAG
         WRITE(*,'(A60,A2,3I8)')AAFLAG(I),": ",ISFLAG(I,1:3)
      ENDDO
      WRITE(*,'(86A1)')("-",I=1,86)

      END
